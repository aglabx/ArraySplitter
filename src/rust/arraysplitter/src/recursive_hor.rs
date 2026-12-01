//! Recursive HOR (Higher Order Repeat) decomposition
//!
//! Decomposes HOR monomers into their constituent base-level monomers.
//! Uses autocorrelation to detect periodicity within each HOR and recursively
//! splits until reaching base monomers (no detectable periodicity).

use crate::autocorrelation::{find_period, find_period_refined, random_expectation, autocorrelation, PackedAcgt};
use crate::anchor_by_period::find_anchor_by_period_with_fallback;
use crate::multiplet_split::split_multiplets;
use crate::constellation;
use crate::config::{AutocorrParams, PeriodFinder};
use crate::phase_template::PhasedLeaf;
use triple_accel::levenshtein_exp;

/// Pick the period finder that matches the user's `--period-finder` choice at
/// recursive-descent depths. `ModeDependent` (default) uses `find_period_refined`
/// during recursion, matching the historical behaviour; `Raw` swaps in
/// `find_period`; `Refined` keeps the refined variant.
fn recursion_period(
    seq: &[u8],
    min_d: usize,
    max_d: usize,
    params: &AutocorrParams,
) -> Option<(usize, f64, f64)> {
    match params.period_finder {
        PeriodFinder::Raw => find_period(seq, min_d, max_d, params.excess_floor),
        PeriodFinder::ModeDependent | PeriodFinder::Refined => {
            find_period_refined(seq, min_d, max_d, params.excess_floor)
        }
    }
}

/// A base-level monomer after recursive decomposition
#[derive(Debug, Clone)]
pub struct BaseMonomer {
    /// The DNA sequence of this monomer
    pub sequence: String,
    /// Index of the parent HOR from primary decomposition (top-level / level-1 HOR)
    pub hor_idx: usize,
    /// Global index within the entire array (0, 1, 2, ...)
    pub global_idx: usize,
    /// Index within the parent HOR (0, 1, 2, ...)
    pub sub_idx: usize,
    /// Recursion depth at which this leaf was emitted (1 = direct child of top HOR, 2 = grandchild, etc.)
    pub level: usize,
    /// Detected period at this level (0 if this is a base monomer)
    pub period: usize,
    /// Autocorrelation value at the detected period
    pub autocorr: f64,
    /// Source of this monomer: "recursive_anchor", "recursive_split", "base", "flank"
    pub source: String,
    /// Edit distance to template (consensus of submonomers within same parent)
    pub ed_tmpl: Option<usize>,
    /// Edit distance to previous submonomer
    pub ed_prev: Option<usize>,
    /// Edit distance to next submonomer
    pub ed_next: Option<usize>,
    /// Normalized edit distance (ed_tmpl / length)
    pub ed_per_bp: f64,
    /// Coefficient of variation for length within this parent group
    pub cv: f64,
    /// idx_within_level of the deepest HOR (in hors.tsv) enclosing this leaf.
    /// At level=1 this equals `hor_idx` (the top-level HOR row).
    /// At level>=2 this is the idx_within_level of the nearest `sub_hor` row.
    pub deepest_hor_idx: usize,
    /// Level of the deepest enclosing HOR (1 = top-level, 2+ = sub-HOR depth).
    pub deepest_hor_level: usize,
}

/// An intermediate HOR detected during recursive decomposition (a non-leaf
/// internal node of the decomposition tree). Top-level HORs (level=1) are
/// already emitted as `monomer` rows in hors.tsv by the primary writer, so
/// this struct only carries level>=2 sub-HORs.
#[derive(Debug, Clone)]
pub struct IntermediateHor {
    /// Depth in the decomposition tree (>= 2; level=1 lives in the primary writer).
    pub level: usize,
    /// Index within this level for the containing array (0-based, fresh per array+level).
    pub idx_within_level: usize,
    /// Index of the parent HOR at level (level - 1). For level=2 this is hor_idx (top-level).
    pub parent_idx: usize,
    /// Period detected for this HOR (its sub-monomers repeat with this length).
    pub period: usize,
    /// Autocorrelation value at the detected period.
    pub autocorr: f64,
    /// Number of sub-monomers this HOR was split into.
    pub n_children: usize,
    /// Length of the HOR sequence in bp.
    pub length: usize,
    /// Source of decomposition: "recursive_anchor" / "recursive_split" / etc.
    pub source: String,
    /// The HOR sequence itself.
    pub sequence: String,
}

/// Result of recursive HOR decomposition
#[derive(Debug, Clone)]
pub struct RecursiveResult {
    /// All base-level monomers from the recursive decomposition (leaves of the tree)
    pub base_monomers: Vec<BaseMonomer>,
    /// All intermediate HOR nodes from the recursive decomposition (level>=2 internal nodes).
    /// Top-level (level=1) HORs are not in this vec — they are written by the primary writer.
    pub intermediate_hors: Vec<IntermediateHor>,
    /// Maximum recursion depth reached
    pub max_depth: usize,
    /// Total expected count of base monomers (sum across all HORs)
    pub n_expected: usize,
    /// Median period of base monomers
    pub median_period: usize,
    /// Mean autocorrelation of base monomers
    pub mean_autocorr: f64,
    /// Consensus sequence of base monomers
    pub consensus_seq: String,
    /// IUPAC ambiguity codes
    pub iupac_str: String,
    /// Quality string (digit 0-9 per position)
    pub quality_str: String,
    /// Period size classes: "period:count,period:count,..." sorted by count descending
    pub period_classes: String,
}

/// Default minimum submonomer length (bp)
pub const DEFAULT_MIN_SUBMONOMER_LEN: usize = 5;

/// Default autocorrelation threshold for further decomposition
pub const DEFAULT_AUTOCORR_THRESHOLD: f64 = 0.5;

/// Maximum length for edit distance computation to avoid quadratic blowup
const MAX_ED_LEN: usize = 10000;

/// Calculate edit distance between two sequences using SIMD (triple_accel::levenshtein_exp).
/// Returns None if either string exceeds MAX_ED_LEN to avoid quadratic blowup.
fn edit_distance(s1: &str, s2: &str) -> Option<usize> {
    if s1.len() > MAX_ED_LEN || s2.len() > MAX_ED_LEN {
        return None;
    }
    if s1.is_empty() { return Some(s2.len()); }
    if s2.is_empty() { return Some(s1.len()); }
    Some(levenshtein_exp(s1.as_bytes(), s2.as_bytes()) as usize)
}

/// Compute consensus sequence from a list of sequences (simple majority vote)
/// Used internally for template building
fn compute_consensus(sequences: &[&str]) -> String {
    if sequences.is_empty() {
        return String::new();
    }
    if sequences.len() == 1 && sequences[0].bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        return sequences[0].to_string();
    }

    // Use median length as consensus length
    let mut lengths: Vec<usize> = sequences.iter().map(|s| s.len()).collect();
    lengths.sort_unstable();
    let consensus_len = lengths[lengths.len() / 2];

    // Accumulate column counts sequentially per sequence for L1 cache locality.
    let mut col_counts = vec![[0u32; 4]; consensus_len];
    for seq in sequences {
        let bytes = seq.as_bytes();
        let lim = bytes.len().min(consensus_len);
        for pos in 0..lim {
            match bytes[pos] {
                b'A' | b'a' => col_counts[pos][0] += 1,
                b'C' | b'c' => col_counts[pos][1] += 1,
                b'G' | b'g' => col_counts[pos][2] += 1,
                b'T' | b't' => col_counts[pos][3] += 1,
                _ => {}
            }
        }
    }

    let mut consensus = String::with_capacity(consensus_len);
    for counts in &col_counts {
        let (best_idx, _) = counts.iter().enumerate().max_by_key(|(_, &c)| c).unwrap();
        let base = match best_idx {
            0 => 'A', 1 => 'C', 2 => 'G', 3 => 'T', _ => 'N',
        };
        consensus.push(base);
    }

    consensus
}

/// Compute full consensus with IUPAC codes and quality digits
/// Returns (consensus, iupac, quality)
pub fn compute_consensus_full(sequences: &[&str]) -> (String, String, String) {
    if sequences.is_empty() {
        return (String::new(), String::new(), String::new());
    }

    // Use median length as consensus length
    let mut lengths: Vec<usize> = sequences.iter().map(|s| s.len()).collect();
    lengths.sort_unstable();
    let consensus_len = lengths[lengths.len() / 2];

    let mut col_counts = vec![[0u32; 4]; consensus_len];
    for seq in sequences {
        let bytes = seq.as_bytes();
        let lim = bytes.len().min(consensus_len);
        for pos in 0..lim {
            match bytes[pos] {
                b'A' | b'a' => col_counts[pos][0] += 1,
                b'C' | b'c' => col_counts[pos][1] += 1,
                b'G' | b'g' => col_counts[pos][2] += 1,
                b'T' | b't' => col_counts[pos][3] += 1,
                _ => {}
            }
        }
    }

    let mut consensus = String::with_capacity(consensus_len);
    let mut iupac = String::with_capacity(consensus_len);
    let mut quality = String::with_capacity(consensus_len);

    for counts in &col_counts {
        let total = counts[0] + counts[1] + counts[2] + counts[3];
        if total == 0 {
            consensus.push('N');
            iupac.push('N');
            quality.push('0');
            continue;
        }

        // Find most common base
        let (best_idx, &best_count) = counts.iter().enumerate()
            .max_by_key(|(_, &c)| c)
            .unwrap();

        let support = best_count as f64 / total as f64;

        // Consensus: uppercase
        let base = match best_idx {
            0 => 'A', 1 => 'C', 2 => 'G', 3 => 'T', _ => 'N',
        };
        consensus.push(base);

        // Quality: digit 0-9
        let digit = (support * 10.0).min(9.99) as u8;
        quality.push((b'0' + digit) as char);

        // IUPAC: bases with frequency >= 20%
        let threshold = ((total as f64 * 0.2) as u32).max(1);
        let p0 = counts[0] >= threshold;
        let p1 = counts[1] >= threshold;
        let p2 = counts[2] >= threshold;
        let p3 = counts[3] >= threshold;

        let iupac_char = match (p0, p1, p2, p3) {
            (true, false, false, false) => 'A',
            (false, true, false, false) => 'C',
            (false, false, true, false) => 'G',
            (false, false, false, true) => 'T',
            (true, false, true, false) => 'R',
            (false, true, false, true) => 'Y',
            (false, true, true, false) => 'S',
            (true, false, false, true) => 'W',
            (false, false, true, true) => 'K',
            (true, true, false, false) => 'M',
            (false, true, true, true) => 'B',
            (true, false, true, true) => 'D',
            (true, true, false, true) => 'H',
            (true, true, true, false) => 'V',
            _ => 'N',
        };
        iupac.push(iupac_char);
    }

    (consensus, iupac, quality)
}

/// Compute edit distance metrics for base monomers
/// Groups monomers by parent HOR, computes template (consensus), and calculates
/// ed_tmpl, ed_prev, ed_next, ed_per_bp, and cv for each monomer
pub fn compute_submonomer_metrics(base_monomers: &mut Vec<BaseMonomer>) {
    compute_submonomer_metrics_with_adj(base_monomers, None);
}

fn compute_submonomer_metrics_with_adj(
    base_monomers: &mut Vec<BaseMonomer>,
    precomputed_adj_eds: Option<&[Option<usize>]>,
) {
    if base_monomers.is_empty() {
        return;
    }

    // Group monomers by hor_idx using FxHashMap; handle singleton groups in O(1)
    // without allocating consensus strings or running self-Levenshtein.
    let mut groups: rustc_hash::FxHashMap<usize, Vec<usize>> = rustc_hash::FxHashMap::default();
    for (i, mono) in base_monomers.iter().enumerate() {
        groups.entry(mono.hor_idx).or_default().push(i);
    }

    for (_hor_idx, indices) in &groups {
        if indices.is_empty() {
            continue;
        }
        if indices.len() == 1 {
            let idx = indices[0];
            let seq = &base_monomers[idx].sequence;
            let len = seq.len();
            if len > MAX_ED_LEN {
                base_monomers[idx].ed_tmpl = None;
                base_monomers[idx].ed_per_bp = 0.0;
            } else if seq.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
                base_monomers[idx].ed_tmpl = Some(0);
                base_monomers[idx].ed_per_bp = 0.0;
            } else {
                let tmpl = compute_consensus(&[seq.as_str()]);
                if let Some(ed) = edit_distance(&tmpl, seq) {
                    base_monomers[idx].ed_tmpl = Some(ed);
                    base_monomers[idx].ed_per_bp = if len > 0 { ed as f64 / len as f64 } else { 0.0 };
                } else {
                    base_monomers[idx].ed_tmpl = None;
                    base_monomers[idx].ed_per_bp = 0.0;
                }
            }
            base_monomers[idx].cv = 0.0;
            continue;
        }

        let sequences: Vec<&str> = indices.iter()
            .map(|&i| base_monomers[i].sequence.as_str())
            .collect();
        let template = compute_consensus(&sequences);

        let lengths: Vec<f64> = indices.iter()
            .map(|&i| base_monomers[i].sequence.len() as f64)
            .collect();
        let mean_len = lengths.iter().sum::<f64>() / lengths.len() as f64;
        let cv = if mean_len > 0.0 {
            let variance: f64 = lengths.iter()
                .map(|&x| (x - mean_len).powi(2))
                .sum::<f64>() / lengths.len() as f64;
            variance.sqrt() / mean_len
        } else {
            0.0
        };

        for &idx in indices {
            let len = base_monomers[idx].sequence.len();
            if let Some(ed) = edit_distance(&template, &base_monomers[idx].sequence) {
                base_monomers[idx].ed_tmpl = Some(ed);
                base_monomers[idx].ed_per_bp = if len > 0 { ed as f64 / len as f64 } else { 0.0 };
            } else {
                base_monomers[idx].ed_tmpl = None;
                base_monomers[idx].ed_per_bp = 0.0;
            }
            base_monomers[idx].cv = cv;
        }
    }

    let n = base_monomers.len();
    if let Some(adj) = precomputed_adj_eds {
        if adj.len() + 1 == n {
            for (i, &d) in adj.iter().enumerate() {
                base_monomers[i].ed_next = d;
                base_monomers[i + 1].ed_prev = d;
            }
            return;
        }
    }
    for i in 0..n.saturating_sub(1) {
        let d = edit_distance(&base_monomers[i].sequence, &base_monomers[i + 1].sequence);
        base_monomers[i].ed_next = d;
        base_monomers[i + 1].ed_prev = d;
    }
}

/// Decompose HOR monomers recursively into base-level monomers
///
/// # Arguments
/// * `hor_monomers` - List of (idx, sequence) pairs for HOR monomers from primary decomposition,
///   where `idx` is the 0-based index in the primary `decomposition` vector (matching `hors.tsv`).
/// * `min_submonomer_len` - Minimum length to attempt further decomposition (default: 5bp)
/// * `params` - Autocorrelation parameters
///
/// # Returns
/// A `RecursiveResult` containing all base-level monomers and max recursion depth
pub fn decompose_hors_to_base(
    hor_monomers: &[(usize, String)],
    min_submonomer_len: usize,
    params: &AutocorrParams,
) -> RecursiveResult {
    let mut all_base_monomers: Vec<BaseMonomer> = Vec::new();
    let mut intermediate_hors: Vec<IntermediateHor> = Vec::new();
    let mut next_idx_per_level: Vec<usize> = Vec::new();
    let mut max_depth: usize = 0;

    let mut whole_support_cache: Option<(Vec<u8>, f64, rustc_hash::FxHashMap<usize, bool>)> =
        if params.verify_nested_support {
            let total_len: usize = hor_monomers.iter().map(|(_, s)| s.len()).sum();
            let mut buf = Vec::with_capacity(total_len);
            for (_, s) in hor_monomers {
                buf.extend_from_slice(s.as_bytes());
            }
            let rand_exp = random_expectation(&buf);
            Some((buf, rand_exp, rustc_hash::FxHashMap::default()))
        } else {
            None
        };

    for &(hor_idx, ref hor_seq) in hor_monomers {
        // At level=1 the HOR is represented by an existing `monomer` row in
        // hors.tsv with idx=hor_idx, so leaves emitted here without further
        // decomposition still have a row to point to as their deepest HOR.
        let base_monomers = decompose_single_hor(
            hor_seq,
            hor_idx,
            (1, hor_idx),
            min_submonomer_len,
            params,
            &mut whole_support_cache,
            1,
            &mut max_depth,
            &mut intermediate_hors,
            &mut next_idx_per_level,
            None,
        );
        all_base_monomers.extend(base_monomers);
    }

    // Per-level Homogeneity / Heterogeneity Regime Router (recursive HOR leaves):
    // If standard fixed-lag nucleotide recursion (`autocorr > recursion_termination`) stopped
    // on leaves that are actually heterogeneous HORs over diverged base monomers (where
    // intra-leaf nucleotide autocorr <= 0.50 and top single-kmer coverage C_1 < 50%, but
    // intra-leaf windowed k-mer lag autocorrelation + phased constellation C_Sigma >= 45%
    // passes), decompose the leaves into phase-aligned base monomers.
    decompose_heterogeneous_leaves_with_constellation(
        &mut all_base_monomers,
        &mut intermediate_hors,
        &mut next_idx_per_level,
        &mut max_depth,
        min_submonomer_len,
        params,
    );

    finalize_result(all_base_monomers, intermediate_hors, max_depth)
}

/// Shared tail of every leaf builder: indices, edit-distance metrics, summary
/// statistics, consensus and period classes.
fn finalize_result(
    all_base_monomers: Vec<BaseMonomer>,
    intermediate_hors: Vec<IntermediateHor>,
    max_depth: usize,
) -> RecursiveResult {
    finalize_result_with_adj(all_base_monomers, intermediate_hors, max_depth, None, None)
}

fn finalize_result_with_adj(
    mut all_base_monomers: Vec<BaseMonomer>,
    intermediate_hors: Vec<IntermediateHor>,
    max_depth: usize,
    precomputed_adj_eds: Option<&[Option<usize>]>,
    precomputed_consensus: Option<(String, String, String)>,
) -> RecursiveResult {
    // Assign global indices
    for (i, mono) in all_base_monomers.iter_mut().enumerate() {
        mono.global_idx = i;
    }

    // Compute edit distance metrics
    compute_submonomer_metrics_with_adj(&mut all_base_monomers, precomputed_adj_eds);

    // Compute summary statistics
    let n_expected = all_base_monomers.len();

    // Median period
    let mut periods: Vec<usize> = all_base_monomers.iter()
        .filter(|m| m.period > 0)
        .map(|m| m.period)
        .collect();
    periods.sort();
    let median_period = if !periods.is_empty() {
        periods[periods.len() / 2]
    } else {
        // Use median length if no periods
        let mut lengths: Vec<usize> = all_base_monomers.iter().map(|m| m.sequence.len()).collect();
        lengths.sort();
        if !lengths.is_empty() { lengths[lengths.len() / 2] } else { 0 }
    };

    // Mean autocorrelation
    let autocorr_values: Vec<f64> = all_base_monomers.iter()
        .filter(|m| m.autocorr > 0.0)
        .map(|m| m.autocorr)
        .collect();
    let mean_autocorr = if !autocorr_values.is_empty() {
        autocorr_values.iter().sum::<f64>() / autocorr_values.len() as f64
    } else {
        0.0
    };

    // Compute consensus for base monomers
    let (consensus_seq, iupac_str, quality_str) = if let Some(c) = precomputed_consensus {
        c
    } else if all_base_monomers.len() >= 2 {
        let sequences: Vec<&str> = all_base_monomers.iter()
            .map(|m| m.sequence.as_str())
            .collect();
        compute_consensus_full(&sequences)
    } else {
        (String::new(), String::new(), String::new())
    };

    // Compute period classes: cluster base monomer periods into size classes
    // Monomers within 10% of each other are grouped into the same class
    let period_classes = compute_period_classes(&all_base_monomers);

    RecursiveResult {
        base_monomers: all_base_monomers,
        intermediate_hors,
        max_depth,
        n_expected,
        median_period,
        mean_autocorr,
        consensus_seq,
        iupac_str,
        quality_str,
        period_classes,
    }
}

/// Leaves cut at a family template (`--templates` / `--phase-sync`).
///
/// No recursive descent: the template defines the leaf unit. Each leaf is a
/// direct child of the top-level piece `parent` (hors.tsv idx), so
/// `deepest_hor_level` is 1 and `level` is 1.
pub fn recursive_result_from_leaves(leaves: &[PhasedLeaf], period: usize) -> RecursiveResult {
    recursive_result_from_leaves_with_adj(leaves, period, None, None)
}

/// As [`recursive_result_from_leaves`], reusing adjacent edit distances and
/// consensus already computed on identical top-level monomer pieces.
pub fn recursive_result_from_leaves_with_adj(
    leaves: &[PhasedLeaf],
    period: usize,
    precomputed_adj_eds: Option<&[Option<usize>]>,
    precomputed_consensus: Option<(String, String, String)>,
) -> RecursiveResult {
    let mut sub_idx_by_parent: rustc_hash::FxHashMap<usize, usize> = rustc_hash::FxHashMap::default();
    let base_monomers: Vec<BaseMonomer> = leaves
        .iter()
        .map(|leaf| {
            let sub = sub_idx_by_parent.entry(leaf.parent).or_insert(0);
            let sub_idx = *sub;
            *sub += 1;
            BaseMonomer {
                sequence: leaf.seq.clone(),
                hor_idx: leaf.parent,
                global_idx: 0,
                sub_idx,
                level: 1,
                period,
                autocorr: 0.0,
                source: leaf.source.clone(),
                ed_tmpl: None,
                ed_prev: None,
                ed_next: None,
                ed_per_bp: 0.0,
                cv: 0.0,
                deepest_hor_idx: leaf.parent,
                deepest_hor_level: 1,
            }
        })
        .collect();
    let mut result = finalize_result_with_adj(
        base_monomers,
        Vec::new(),
        if leaves.is_empty() { 0 } else { 1 },
        precomputed_adj_eds,
        precomputed_consensus,
    );
    // Each leaf keeps the template length as its period (the lattice it was
    // cut on), but the array's monomer period is what the leaves measure: a
    // 117-bp indel-variant template cutting 113-bp monomers reports 113.
    let mut lens: Vec<usize> = leaves.iter().map(|l| l.seq.len()).collect();
    lens.sort_unstable();
    if !lens.is_empty() {
        result.median_period = lens[lens.len() / 2];
    }
    result
}

/// Convenience wrapper for `decompose_hors_to_base` when monomers are sequentially indexed 0..N.
pub fn decompose_hors_to_base_seqs(
    hor_monomers: &[String],
    min_submonomer_len: usize,
    params: &AutocorrParams,
) -> RecursiveResult {
    let indexed: Vec<(usize, String)> = hor_monomers
        .iter()
        .enumerate()
        .map(|(i, s)| (i, s.clone()))
        .collect();
    decompose_hors_to_base(&indexed, min_submonomer_len, params)
}

/// Compute period size classes from base monomers.
/// Groups periods within 10% of each other into clusters.
/// Returns string like "171:85,2420:3" (period:count sorted by count desc).
fn compute_period_classes(base_monomers: &[BaseMonomer]) -> String {
    if base_monomers.is_empty() {
        return "-".to_string();
    }

    // Collect all periods (use sequence length as period proxy)
    let mut lengths: Vec<usize> = base_monomers.iter()
        .map(|m| m.sequence.len())
        .collect();
    lengths.sort();

    // Cluster: greedy merge of sorted lengths within 10% of cluster median
    let mut clusters: Vec<(usize, usize)> = Vec::new(); // (representative_period, count)
    let mut cluster_start = 0;
    while cluster_start < lengths.len() {
        let repr = lengths[cluster_start];
        let threshold = (repr as f64 * 0.1).max(5.0) as usize; // 10% or at least 5bp
        let mut cluster_end = cluster_start + 1;
        while cluster_end < lengths.len() && lengths[cluster_end] <= repr + threshold {
            cluster_end += 1;
        }
        // Representative = median of cluster
        let mid = cluster_start + (cluster_end - cluster_start) / 2;
        let count = cluster_end - cluster_start;
        clusters.push((lengths[mid], count));
        cluster_start = cluster_end;
    }

    // Sort by count descending
    clusters.sort_by(|a, b| b.1.cmp(&a.1));

    // Format as "period:count,period:count,..."
    clusters.iter()
        .map(|(p, c)| format!("{}:{}", p, c))
        .collect::<Vec<_>>()
        .join(",")
}

/// Decompose a single HOR monomer recursively into base-level leaves.
///
/// `parent_hor_row` is `(level, idx_within_level)` of the deepest row in
/// `hors.tsv` that encloses `hor_seq`. At the top-level call (current_level=1)
/// it is `(1, top_hor_idx)` — the existing `monomer` row in hors.tsv that
/// represents `hor_seq` itself, so leaves emitted without further
/// decomposition still have a row to point to.
///
/// On every recursion entry where periodicity is detected and decomposition
/// proceeds, an `IntermediateHor` is pushed (only at current_level >= 2 —
/// the level=1 HOR is already in hors.tsv from the primary writer).
fn has_whole_array_support(
    whole_cache: &mut Option<(Vec<u8>, f64, rustc_hash::FxHashMap<usize, bool>)>,
    period: usize,
    excess_floor: f64,
) -> bool {
    match whole_cache {
        None => true,
        Some((whole, rand_exp, memo)) => {
            if let Some(&cached) = memo.get(&period) {
                return cached;
            }
            let ok = whole.len() >= period + 25
                && (autocorrelation(whole, period) - *rand_exp) >= excess_floor;
            memo.insert(period, ok);
            ok
        }
    }
}

fn decompose_single_hor(
    hor_seq: &str,
    top_hor_idx: usize,
    parent_hor_row: (usize, usize),
    min_len: usize,
    params: &AutocorrParams,
    whole_array: &mut Option<(Vec<u8>, f64, rustc_hash::FxHashMap<usize, bool>)>,
    current_level: usize,
    max_depth: &mut usize,
    intermediate_hors: &mut Vec<IntermediateHor>,
    next_idx_per_level: &mut Vec<usize>,
    precomputed_period: Option<(usize, f64, f64)>,
) -> Vec<BaseMonomer> {
    let autocorr_threshold = params.recursion_termination;
    if current_level > *max_depth {
        *max_depth = current_level;
    }

    let make_leaf = |sequence: String,
                     sub_idx: usize,
                     period: usize,
                     autocorr: f64,
                     source: String,
                     deepest: (usize, usize)| -> BaseMonomer {
        BaseMonomer {
            sequence,
            hor_idx: top_hor_idx,
            global_idx: 0, // assigned later
            sub_idx,
            level: current_level,
            period,
            autocorr,
            source,
            ed_tmpl: None,
            ed_prev: None,
            ed_next: None,
            ed_per_bp: 0.0,
            cv: 0.0,
            deepest_hor_idx: deepest.1,
            deepest_hor_level: deepest.0,
        }
    };

    // Too short to decompose further — the monomer itself is a leaf.
    if hor_seq.len() < min_len * 2 {
        return vec![make_leaf(
            hor_seq.to_string(),
            0,
            hor_seq.len(),
            0.0,
            "base".to_string(),
            parent_hor_row,
        )];
    }

    let seq_bytes = hor_seq.as_bytes();
    let min_period = min_len;
    let max_period = hor_seq.len() / 2; // need at least 2 copies

    let period_result = match precomputed_period {
        Some(p) => Some(p),
        None => recursion_period(seq_bytes, min_period, max_period, params),
    };

    match period_result {
        Some((period, autocorr, _excess)) => {
            if autocorr <= autocorr_threshold
                || !has_whole_array_support(whole_array, period, params.excess_floor)
            {
                // Weak periodicity (or unsupported across the whole array) —
                // hor_seq is a leaf at this call.
                return vec![make_leaf(
                    hor_seq.to_string(),
                    0,
                    hor_seq.len(),
                    autocorr,
                    "base".to_string(),
                    parent_hor_row,
                )];
            }

            // Decompose further.
            let sub_monomers = decompose_hor_by_period(hor_seq, period, autocorr, params);
            let n_children = sub_monomers.len();

            // Reserve an `IntermediateHor` row for hor_seq at level >= 2.
            // Level=1 HORs are already in hors.tsv as `monomer` rows, so the
            // existing `parent_hor_row` (1, top_hor_idx) is reused.
            let this_hor_row: (usize, usize) = if current_level == 1 {
                parent_hor_row
            } else {
                while next_idx_per_level.len() <= current_level {
                    next_idx_per_level.push(0);
                }
                let idx = next_idx_per_level[current_level];
                next_idx_per_level[current_level] += 1;
                let source = sub_monomers
                    .first()
                    .map(|(_, s)| s.clone())
                    .unwrap_or_else(|| "recursive".to_string());
                intermediate_hors.push(IntermediateHor {
                    level: current_level,
                    idx_within_level: idx,
                    parent_idx: parent_hor_row.1,
                    period,
                    autocorr,
                    n_children,
                    length: hor_seq.len(),
                    source,
                    sequence: hor_seq.to_string(),
                });
                (current_level, idx)
            };

            let mut result: Vec<BaseMonomer> = Vec::new();
            for (sub_idx, (sub_seq, sub_source)) in sub_monomers.iter().enumerate() {
                if sub_seq.len() < min_len {
                    result.push(make_leaf(
                        sub_seq.clone(),
                        sub_idx,
                        period,
                        autocorr,
                        sub_source.clone(),
                        this_hor_row,
                    ));
                } else {
                    let sub_bytes = sub_seq.as_bytes();
                    let sub_min_period = min_len;
                    let sub_max_period = sub_seq.len() / 2;

                    let sub_period_res = if sub_max_period >= sub_min_period {
                        recursion_period(sub_bytes, sub_min_period, sub_max_period, params)
                    } else {
                        None
                    };

                    if let Some((sub_period, sub_autocorr, sub_excess)) = sub_period_res {
                        if sub_autocorr > autocorr_threshold
                            && has_whole_array_support(whole_array, sub_period, params.excess_floor)
                        {
                            let deeper = decompose_single_hor(
                                sub_seq,
                                top_hor_idx,
                                this_hor_row,
                                min_len,
                                params,
                                whole_array,
                                current_level + 1,
                                max_depth,
                                intermediate_hors,
                                next_idx_per_level,
                                Some((sub_period, sub_autocorr, sub_excess)),
                            );
                            // (Earlier code re-encoded sub_idx as `sub_idx * 1000
                            // + m.sub_idx` to give every leaf a unique value
                            // across recursion branches. With deepest_hor_idx
                            // and deepest_hor_level now carrying ancestry,
                            // sub_idx can stay as the leaf's position inside
                            // its immediate parent's sub-monomer list.)
                            result.extend(deeper);
                            continue;
                        }
                    }

                    let final_autocorr = sub_period_res
                        .map(|(_, ac, _)| ac)
                        .unwrap_or(0.0);

                    result.push(make_leaf(
                        sub_seq.clone(),
                        sub_idx,
                        period,
                        final_autocorr,
                        sub_source.clone(),
                        this_hor_row,
                    ));
                }
            }
            result
        }
        None => {
            // No periodicity at all — hor_seq is a leaf at this call.
            vec![make_leaf(
                hor_seq.to_string(),
                0,
                hor_seq.len(),
                compute_max_autocorr(seq_bytes, min_len),
                "base".to_string(),
                parent_hor_row,
            )]
        }
    }
}

/// Decompose a HOR sequence using already-detected period (no re-detection)
fn decompose_hor_by_period(hor_seq: &str, period: usize, _autocorr: f64, params: &AutocorrParams) -> Vec<(String, String)> {
    let seq_len = hor_seq.len();
    let seq_bytes = hor_seq.as_bytes();

    // For very short sequences or period too large, use even-split
    if seq_len < 50 || period >= seq_len / 2 {
        return even_split(hor_seq, period);
    }

    // Find anchor using the known period (no autocorr re-detection)
    match find_anchor_by_period_with_fallback(seq_bytes, period) {
        Some(anchor_result) if anchor_result.positions.len() >= 2 => {
            let boundaries = split_multiplets(seq_bytes, &anchor_result.positions, period, params.multiplet_factor);

            if boundaries.len() > 1 {
                boundaries.iter()
                    .map(|b| {
                        let seq = hor_seq[b.start..b.end].to_string();
                        let source = if b.source.contains("flank") {
                            "recursive_flank".to_string()
                        } else {
                            "recursive_anchor".to_string()
                        };
                        (seq, source)
                    })
                    .collect()
            } else {
                even_split(hor_seq, period)
            }
        }
        _ => even_split(hor_seq, period),
    }
}

/// Split sequence evenly by period
fn even_split(seq: &str, period: usize) -> Vec<(String, String)> {
    if period == 0 || period >= seq.len() {
        return vec![(seq.to_string(), "recursive_split".to_string())];
    }

    let mut result = Vec::new();
    let mut pos = 0;

    while pos < seq.len() {
        let end = (pos + period).min(seq.len());
        result.push((seq[pos..end].to_string(), "recursive_split".to_string()));
        pos = end;
    }

    result
}

/// Compute the maximum autocorrelation in a reasonable period range
fn compute_max_autocorr(seq: &[u8], min_period: usize) -> f64 {
    let max_period = seq.len() / 2;
    if max_period < min_period {
        return 0.0;
    }

    let random_exp = random_expectation(seq);
    let mut max_ac = 0.0f64;

    if let Some(packed) = PackedAcgt::try_new(seq) {
        for d in min_period..=max_period.min(500) {
            let ac = packed.count_matches_at_lag(d) as f64 / (seq.len() - d) as f64;
            let excess = ac - random_exp;
            if excess > max_ac {
                max_ac = excess;
            }
        }
    } else {
        for d in min_period..=max_period.min(500) {
            let ac = autocorrelation(seq, d);
            let excess = ac - random_exp;
            if excess > max_ac {
                max_ac = excess;
            }
        }
    }

    // Return actual autocorrelation, not excess
    max_ac + random_exp
}

/// Inspect leaves produced by standard nucleotide recursion; if they represent
/// heterogeneous HOR units (where intra-unit windowed k-mer lag density reveals
/// a fundamental monomer period `sub_p` and a circularly phased substring constellation
/// passes the self-verifying structural gate while single-anchor coverage is < 50%),
/// decompose those leaves into base monomers.
fn decompose_heterogeneous_leaves_with_constellation(
    all_base_monomers: &mut Vec<BaseMonomer>,
    intermediate_hors: &mut Vec<IntermediateHor>,
    next_idx_per_level: &mut Vec<usize>,
    max_depth: &mut usize,
    min_len: usize,
    _params: &AutocorrParams,
) {
    if all_base_monomers.is_empty() {
        return;
    }

    let mut lengths: Vec<usize> = all_base_monomers
        .iter()
        .map(|m| m.sequence.len())
        .collect();
    lengths.sort_unstable();
    let median_len = lengths[lengths.len() / 2];
    if median_len < 300 {
        return;
    }

    let leaf_slices: Vec<&[u8]> = all_base_monomers
        .iter()
        .filter(|m| m.sequence.len() >= 180)
        .map(|m| m.sequence.as_bytes())
        .collect();
    if leaf_slices.is_empty() {
        return;
    }

    // Select a single representative parent unit of median length (up to 20 kb) so that
    // single-copy internal duplications in homogeneous monomers are not multiplied by array
    // copy number, and unaligned indels across HOR copies do not scramble intra-unit k-mers.
    let rep_seq_str = all_base_monomers
        .iter()
        .min_by_key(|m| m.sequence.len().abs_diff(median_len))
        .map(|m| m.sequence.as_str())
        .unwrap_or("");
    let rep_slice = &rep_seq_str.as_bytes()[..rep_seq_str.len().min(20_000)];

    let min_d = min_len.max(50);
    let max_d = (rep_slice.len() / 3).min(600);
    let Some(kmer_cand) = constellation::find_consensus_subperiod_kmer(
        rep_slice,
        min_d,
        max_d,
    ) else {
        return;
    };
    let sub_p = kmer_cand.period;
    if sub_p < 50 || median_len < (sub_p * 5) / 2 {
        return;
    }

    let Some(constel) = constellation::PhasedConstellation::build(&leaf_slices, sub_p, true) else {
        return;
    };

    if constel.num_phased() < 5 {
        return;
    }
    let (passed, _cov, _frac_1x) = constel.verify_cuts_on_ensemble(&leaf_slices);
    if !passed {
        return;
    }

    let old_leaves = std::mem::take(all_base_monomers);
    let mut new_leaves: Vec<BaseMonomer> = Vec::with_capacity(old_leaves.len() * (median_len / sub_p).max(2));

    for leaf in old_leaves {
        if leaf.sequence.len() < (sub_p * 3) / 2 {
            new_leaves.push(leaf);
            continue;
        }
        let seq_bytes = leaf.sequence.as_bytes();
        let cuts = constel.cut_sequence_dp(seq_bytes, true);
        if cuts.len() < 2 {
            new_leaves.push(leaf);
            continue;
        }
        // A free-ended cut can start after 0; the piece before it is kept as a flank child so that the
        // children always tile the leaf (v1.9.0 dropped it).
        let (bounds, leading_flank) = leaf_piece_bounds(&cuts, leaf.sequence.len());
        if bounds.len() < 2 {
            new_leaves.push(leaf);
            continue;
        }

        let sub_ac = autocorrelation(seq_bytes, sub_p);
        let child_level = leaf.level.max(leaf.deepest_hor_level) + 1;
        if child_level > *max_depth {
            *max_depth = child_level;
        }

        let this_hor_row: (usize, usize) = if leaf.deepest_hor_level == 1 {
            (leaf.deepest_hor_level, leaf.deepest_hor_idx)
        } else {
            let sub_hor_level = leaf.deepest_hor_level + 1;
            while next_idx_per_level.len() <= sub_hor_level {
                next_idx_per_level.push(0);
            }
            let idx = next_idx_per_level[sub_hor_level];
            next_idx_per_level[sub_hor_level] += 1;
            intermediate_hors.push(IntermediateHor {
                level: sub_hor_level,
                idx_within_level: idx,
                parent_idx: leaf.deepest_hor_idx,
                period: sub_p,
                autocorr: sub_ac,
                n_children: bounds.len(),
                length: leaf.sequence.len(),
                source: "constellation_anchor".to_string(),
                sequence: leaf.sequence.clone(),
            });
            (sub_hor_level, idx)
        };

        for sub_idx in 0..bounds.len() {
            let start = bounds[sub_idx];
            let end = if sub_idx + 1 < bounds.len() {
                bounds[sub_idx + 1]
            } else {
                leaf.sequence.len()
            };
            if end <= start {
                continue;
            }
            let sub_seq = leaf.sequence[start..end].to_string();
            new_leaves.push(BaseMonomer {
                sequence: sub_seq,
                hor_idx: leaf.hor_idx,
                global_idx: 0,
                sub_idx,
                level: child_level,
                period: sub_p,
                autocorr: sub_ac,
                source: if leading_flank && sub_idx == 0 {
                    "recursive_flank".to_string()
                } else {
                    "recursive_anchor".to_string()
                },
                ed_tmpl: None,
                ed_prev: None,
                ed_next: None,
                ed_per_bp: 0.0,
                cv: 0.0,
                deepest_hor_idx: this_hor_row.1,
                deepest_hor_level: this_hor_row.0,
            });
        }
    }

    *all_base_monomers = new_leaves;
}

/// Piece start positions for a leaf cut at `cuts`: 0 is prepended when the first cut is after the leaf start,
/// cuts >= `seq_len` or duplicate cuts are discarded, and the flag says that the first piece is that leading flank.
fn leaf_piece_bounds(cuts: &[usize], seq_len: usize) -> (Vec<usize>, bool) {
    let mut clean: Vec<usize> = cuts.iter().copied().filter(|&c| c < seq_len).collect();
    clean.sort_unstable();
    clean.dedup();
    let leading = clean.first().map_or(false, |&c| c > 0);
    let mut bounds = Vec::with_capacity(clean.len() + 1);
    if leading {
        bounds.push(0);
    }
    bounds.extend_from_slice(&clean);
    (bounds, leading)
}

#[cfg(test)]
mod tests {
    #[test]
    fn template_leaves_report_the_median_leaf_length_as_mono_period() {
        // A 117-bp template (an indel variant) cutting 113-bp monomers: the
        // reported monomer period is the leaves' median length, not 117.
        let leaf = |start: usize, len: usize| crate::phase_template::PhasedLeaf {
            parent: 1,
            start,
            seq: "ACGT".repeat(len / 4 + 1)[..len].to_string(),
            source: "template".to_string(),
        };
        let leaves = vec![leaf(0, 113), leaf(113, 112), leaf(225, 113), leaf(338, 114)];
        let r = super::recursive_result_from_leaves(&leaves, 117);
        assert_eq!(r.median_period, 113);
        assert!(r.base_monomers.iter().all(|m| m.period == 117), "per-leaf period stays the template lattice");
    }

    #[test]
    fn leaf_piece_bounds_keeps_the_leading_piece() {
        let (b, lead) = super::leaf_piece_bounds(&[228, 341, 454], 567);
        assert_eq!(b, vec![0, 228, 341, 454]);
        assert!(lead);
        let (b, lead) = super::leaf_piece_bounds(&[0, 113, 113, 226, 339], 339);
        assert_eq!(b, vec![0, 113, 226]);
        assert!(!lead);
    }

    use super::*;

    #[test]
    fn test_base_monomer_no_periodicity() {
        // Short sequence without enough length for decomposition
        // The key is that it should just verify total length preservation
        let hor = "ACGTTAGCAGTCGATCAGTCAGTCGATCGATCGATCAGTCAGTCAGTCAGT";
        let result = decompose_hors_to_base_seqs(&[hor.to_string()], 5, &Default::default());

        // Total length should be preserved regardless of decomposition
        let total_len: usize = result.base_monomers.iter().map(|m| m.sequence.len()).sum();
        assert_eq!(total_len, hor.len(), "Total length should be preserved");

        // All monomers should have hor_idx = 0
        for mono in &result.base_monomers {
            assert_eq!(mono.hor_idx, 0);
        }
    }

    #[test]
    fn test_hor_with_periodicity() {
        // HOR with 10x copies of 8bp monomer
        let monomer = "ACGTTAGC";
        let hor: String = (0..10).map(|_| monomer).collect();

        let result = decompose_hors_to_base_seqs(&[hor.clone()], 5, &Default::default());

        // Should detect periodicity and decompose
        assert!(result.base_monomers.len() >= 3, "Expected at least 3 monomers, got {}", result.base_monomers.len());

        // Verify total length is preserved
        let total_len: usize = result.base_monomers.iter().map(|m| m.sequence.len()).sum();
        assert_eq!(total_len, hor.len());
    }

    #[test]
    fn test_short_sequence() {
        // Sequence too short for meaningful decomposition
        let hor = "ACGT";
        let result = decompose_hors_to_base_seqs(&[hor.to_string()], 5, &Default::default());

        // Should return as-is
        assert_eq!(result.base_monomers.len(), 1);
        assert_eq!(result.base_monomers[0].sequence, hor);
    }

    #[test]
    fn test_multiple_hors() {
        // Multiple HOR monomers with non-zero indices (simulating left flank at index 0)
        let hor1: String = (0..5).map(|_| "ACGT").collect();
        let hor2: String = (0..5).map(|_| "TTAGGG").collect();

        let result = decompose_hors_to_base(&[(1, hor1.clone()), (2, hor2.clone())], 5, &Default::default());

        // Should decompose both (total length preserved)
        let total_len: usize = result.base_monomers.iter().map(|m| m.sequence.len()).sum();
        assert_eq!(total_len, hor1.len() + hor2.len(), "Total length should be preserved");

        // Check hor_idx is preserved (1 and 2, matching decomposition indices)
        let hor1_monomers: Vec<_> = result.base_monomers.iter().filter(|m| m.hor_idx == 1).collect();
        let hor2_monomers: Vec<_> = result.base_monomers.iter().filter(|m| m.hor_idx == 2).collect();

        assert!(!hor1_monomers.is_empty());
        assert!(!hor2_monomers.is_empty());
        assert_eq!(result.base_monomers.iter().filter(|m| m.hor_idx == 0).count(), 0);
    }

    #[test]
    fn test_alpha_satellite_like() {
        // Simulate a 512bp HOR (3x ~171bp monomers)
        // Use a realistic alpha satellite monomer sequence
        let base_monomer = "AATGGTTTCAAAGTTATTTTTAAAATTGTAAAAAGACTTTCGATTTTTTTTATCTTTTTGACTGAAAATATTTCTTTTGTAAGATTTGAGATCTCAGTGTATAATCCTTTCATAAAAAATTAAAATTGGGATATTGAGGGAATAACATTCTTATG";
        let hor: String = (0..3).map(|_| base_monomer).collect();

        let result = decompose_hors_to_base_seqs(&[hor.clone()], 5, &Default::default());

        // Total length should be preserved
        let total_len: usize = result.base_monomers.iter().map(|m| m.sequence.len()).sum();
        assert_eq!(total_len, hor.len(), "Total length should be preserved");

        // Should produce at least one monomer
        assert!(!result.base_monomers.is_empty(), "Should produce at least one monomer");
    }

    #[test]
    fn test_threshold_behavior() {
        // Sequence with moderate periodicity
        let monomer = "ACGTTAGC";
        let hor: String = (0..20).map(|_| monomer).collect();

        // Low threshold - should decompose
        let low = AutocorrParams { recursion_termination: 0.3, ..Default::default() };
        let result_low = decompose_hors_to_base_seqs(&[hor.clone()], 5, &low);
        // High threshold - might not decompose (depends on autocorr)
        let high = AutocorrParams { recursion_termination: 0.99, ..Default::default() };
        let result_high = decompose_hors_to_base_seqs(&[hor.clone()], 5, &high);

        // With perfect repeats, autocorr should be high, so both should decompose
        assert!(result_low.base_monomers.len() >= result_high.base_monomers.len());

        // Both should preserve total length
        let total_low: usize = result_low.base_monomers.iter().map(|m| m.sequence.len()).sum();
        let total_high: usize = result_high.base_monomers.iter().map(|m| m.sequence.len()).sum();
        assert_eq!(total_low, hor.len());
        assert_eq!(total_high, hor.len());
    }

    #[test]
    fn test_intermediate_hors_emitted_for_multi_level_hor() {
        // Construct a two-level HOR explicitly. The sub-HOR contains five
        // *drifted* 8bp variants — close enough that period=8 autocorr is
        // above 0.5 (so level-2 recursion fires), but the outer 40bp boundary
        // is perfect (autocorr=1.0 at period=40, so level-1 picks 40 over 8).
        //   level-2 sub-HOR  = (5 × 8bp drift variants)         = 40bp
        //   level-1 top HOR  = (sub-HOR × 3, perfect copies)    = 120bp
        let inner_variants = [
            "ACGTAAAA",
            "ACGTAAAT",
            "ACGTAACA",
            "ACGTAAGA",
            "ACGTAATA",
        ];
        let sub_hor: String = inner_variants.iter().copied().collect();
        assert_eq!(sub_hor.len(), 40);
        let top_hor: String = (0..3).map(|_| sub_hor.as_str()).collect();
        assert_eq!(top_hor.len(), 120);

        let result = decompose_hors_to_base_seqs(&[top_hor.clone()], 5, &Default::default());

        // Length conservation (load-bearing invariant — covered by other tests
        // but cheap to re-check here in case the matryoshka path regresses).
        let total_len: usize = result.base_monomers.iter().map(|m| m.sequence.len()).sum();
        assert_eq!(total_len, top_hor.len());

        // Multi-level: at least one IntermediateHor row was emitted.
        assert!(
            !result.intermediate_hors.is_empty(),
            "expected level>=2 sub-HOR records, got 0",
        );

        // Every emitted IntermediateHor lives at level >= 2; level 1 is
        // represented by the top-level `monomer` row in hors.tsv and must
        // never appear in intermediate_hors.
        for ih in &result.intermediate_hors {
            assert!(
                ih.level >= 2,
                "IntermediateHor at level {} leaked into intermediate_hors",
                ih.level,
            );
            assert!(ih.n_children >= 1, "n_children = 0 for sub_hor record");
            assert!(!ih.sequence.is_empty(), "empty sequence on sub_hor record");
            assert_eq!(ih.length, ih.sequence.len(), "length/sequence mismatch");
        }

        // parent_idx pointers are consistent: for a level-2 IntermediateHor
        // they reference the top-level HOR (hor_idx = 0 in this single-HOR test).
        // For level-N (N>=3) they reference an idx that exists in
        // intermediate_hors at level (N-1).
        for ih in &result.intermediate_hors {
            if ih.level == 2 {
                assert_eq!(ih.parent_idx, 0, "level-2 parent must be top hor_idx=0");
            } else {
                let parent_exists = result.intermediate_hors.iter().any(|p| {
                    p.level == ih.level - 1 && p.idx_within_level == ih.parent_idx
                });
                assert!(
                    parent_exists,
                    "level-{} sub_hor.parent_idx={} has no matching level-{} row",
                    ih.level,
                    ih.parent_idx,
                    ih.level - 1,
                );
            }
        }

        // idx_within_level is dense and unique per level (matches the per-array
        // counter that the writer relies on for the parent_idx <-> idx join).
        let mut per_level: std::collections::HashMap<usize, Vec<usize>> = Default::default();
        for ih in &result.intermediate_hors {
            per_level.entry(ih.level).or_default().push(ih.idx_within_level);
        }
        for (level, mut idxs) in per_level {
            idxs.sort();
            for (i, &v) in idxs.iter().enumerate() {
                assert_eq!(
                    v, i,
                    "idx_within_level at level {} has a hole: {:?}",
                    level, idxs,
                );
            }
        }

        // Every BaseMonomer's deepest_hor points at a real row in hors.tsv:
        // either an IntermediateHor we just emitted, or the level-1 row
        // for top hor_idx=0.
        for mono in &result.base_monomers {
            if mono.deepest_hor_level == 1 {
                assert_eq!(
                    mono.deepest_hor_idx, mono.hor_idx,
                    "leaf at parent_level=1 must reference its own top hor_idx",
                );
            } else {
                let row_exists = result.intermediate_hors.iter().any(|ih| {
                    ih.level == mono.deepest_hor_level
                        && ih.idx_within_level == mono.deepest_hor_idx
                });
                assert!(
                    row_exists,
                    "leaf deepest_hor = ({}, {}) has no matching intermediate row",
                    mono.deepest_hor_level, mono.deepest_hor_idx,
                );
            }
        }
    }

    #[test]
    fn test_intermediate_hors_empty_for_flat_hor() {
        // A flat HOR (one period level, no nested structure) must produce
        // zero IntermediateHor records — leaves point straight at the
        // level-1 row in hors.tsv.
        let monomer = "ACGTTAGC";
        let hor: String = (0..10).map(|_| monomer).collect();

        let result = decompose_hors_to_base_seqs(&[hor.clone()], 5, &Default::default());

        assert!(
            result.intermediate_hors.is_empty(),
            "flat HOR produced {} sub_hor rows; expected 0",
            result.intermediate_hors.len(),
        );

        for mono in &result.base_monomers {
            assert_eq!(
                mono.deepest_hor_level, 1,
                "flat-HOR leaf has deepest_hor_level = {} (expected 1)",
                mono.deepest_hor_level,
            );
            assert_eq!(
                mono.deepest_hor_idx, mono.hor_idx,
                "flat-HOR leaf's deepest_hor_idx must match its own top hor_idx",
            );
        }
    }

    #[test]
    fn test_length_preservation() {
        // Key test: regardless of decomposition, total length must be preserved
        let sequences = vec![
            "ACGT".to_string(),
            "ACGTACGTACGT".to_string(),
            "TTAGGGTTAGGGTTAGGG".to_string(),
            "AATGGAATGGAATGGAATGGAATGG".to_string(),
        ];

        for seq in &sequences {
            let result = decompose_hors_to_base_seqs(&[seq.clone()], 5, &Default::default());
            let total_len: usize = result.base_monomers.iter().map(|m| m.sequence.len()).sum();
            assert_eq!(total_len, seq.len(), "Length not preserved for: {}", seq);
        }
    }

    #[test]
    fn test_level2_constellation_tiling_exact() {
        // Reproduces the HG002 3-level hierarchy where nucleotide recursion
        // splits level 1 -> level 2 homogeneous sub-HORs, and the phased
        // constellation then splits level 2 leaves into base monomers at
        // level 3. Every parent node at level 1, 2, and 3 must be tiled
        // byte-for-byte by its immediate children.
        let mut seed = 1009u64;
        let mut next_base = || -> u8 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[((seed >> 33) % 4) as usize]
        };
        let proto: Vec<u8> = (0..113).map(|_| next_base()).collect();
        // 4 diverged 113-bp monomers (~38% apart, sharing conserved islands so
        // nucleotide autocorr at 113 bp is <= 0.50 while constellation passes).
        let variants: Vec<String> = (0..4)
            .map(|v| {
                proto
                    .iter()
                    .enumerate()
                    .map(|(i, &b)| {
                        // Keep three 12-bp conserved islands; diverge the rest per variant.
                        if (8..20).contains(&i) || (48..60).contains(&i) || (88..100).contains(&i) {
                            b as char
                        } else if (i + v * 3) % 2 == 0 {
                            b"ACGT"[(v + i) % 4] as char
                        } else {
                            b as char
                        }
                    })
                    .collect()
            })
            .collect();
        let het_unit: String = variants.concat(); // 452 bp heterogeneous HOR
        let level2_hor: String = het_unit.repeat(3); // 1356 bp homogeneous 3x repeat of 452 bp
        let level1_hor: String = level2_hor.repeat(3); // 4068 bp homogeneous 3x repeat of 1356 bp
        let top_units = vec![level1_hor.clone(), level1_hor.clone()];

        let result = decompose_hors_to_base_seqs(&top_units, 50, &Default::default());

        // Check exact check_tiling.py tree invariant across all levels.
        let mut parents: std::collections::HashMap<(usize, usize), String> = Default::default();
        for (idx, seq) in top_units.iter().enumerate() {
            parents.insert((1, idx), seq.clone());
        }
        let mut children: std::collections::HashMap<(usize, usize), Vec<String>> = Default::default();
        for ih in &result.intermediate_hors {
            parents.insert((ih.level, ih.idx_within_level), ih.sequence.clone());
            assert!(ih.level >= 2);
            children.entry((ih.level - 1, ih.parent_idx)).or_default().push(ih.sequence.clone());
        }
        for mono in &result.base_monomers {
            children
                .entry((mono.deepest_hor_level, mono.deepest_hor_idx))
                .or_default()
                .push(mono.sequence.clone());
        }
        assert!(
            result.intermediate_hors.iter().any(|ih| ih.source == "constellation_anchor" && ih.level >= 3)
                || result.base_monomers.iter().all(|m| m.sequence.len() <= 130),
            "expected constellation to resolve ~113-bp monomers"
        );
        for ((lev, idx), kids) in &children {
            let parent_seq = parents
                .get(&(*lev, *idx))
                .unwrap_or_else(|| panic!("missing parent row ({}, {})", lev, idx));
            let joined: String = kids.concat();
            assert_eq!(
                &joined, parent_seq,
                "parent ({}, {}) length {} not tiled by children (sum {})",
                lev, idx, parent_seq.len(), joined.len()
            );
        }
    }

    #[test]
    fn test_verify_nested_support_blocks_single_copy_internal_duplication() {
        let mut seed = 4242u64;
        let mut rand_seq = |len: usize| -> String {
            (0..len)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[((seed >> 33) % 4) as usize] as char
                })
                .collect()
        };
        let plain = rand_seq(191);
        let dup_motif = rand_seq(28);
        let single_dup = format!("{}{}", dup_motif.repeat(6), &plain[168..]); // 191 bp, period 28 in ONLY one copy
        let mut units: Vec<String> = (0..29).map(|_| plain.clone()).collect();
        units.push(single_dup);

        let unverified = decompose_hors_to_base_seqs(&units, 20, &Default::default());
        let verified = decompose_hors_to_base_seqs(
            &units,
            20,
            &AutocorrParams { verify_nested_support: true, ..Default::default() },
        );
        assert!(unverified.base_monomers.len() > units.len());
        assert_eq!(
            verified.base_monomers.len(),
            units.len(),
            "single-copy internal tandem repeat must not split when whole-array support is required"
        );
    }
}
