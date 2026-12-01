//! ArraySplitter CLI - De novo decomposition of satellite DNA arrays into monomers
//!
//! Architecture: Reader -> Workers -> Writer (bounded channels, constant memory)

use clap::Parser;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::mpsc::{self, SyncSender, Receiver};
use std::sync::atomic::{AtomicUsize, AtomicU64, Ordering};
use std::sync::Arc;
use std::thread;
use std::time::Instant;
use sysinfo::{System, Pid, ProcessRefreshKind};
use chrono::Local;
use triple_accel::levenshtein_exp;

use arraysplitter_rs::{
    decompose_array, decompose_array_with_cuts, decompose_array_autocorr,
    apply_all_heuristics, parse_cuts, get_revcomp,
    decompose::is_canonical_orientation,
    recursive_hor::{RecursiveResult, decompose_hors_to_base, recursive_result_from_leaves_with_adj, DEFAULT_MIN_SUBMONOMER_LEN},
    config::{AutocorrParams, PeriodFinder},
    constellation::LevelRegime,
    phase_msa::{best_family, build_msa_templates, extend_msa_templates, find_descent, monomer_centers, place_identity, star_consensus, MsaCandidate, MIN_ARRAY_IDENTITY},
    periodic::{wrap_align_family, Segment},
    structure::{find_descent_structured, find_mixed, fit_array, Shape, MIXED_MAX_YIELD},
    phase_template::{
        build_templates, fill_gaps_with_own_cuts, layout_from_cuts, layout_from_template,
        layout_from_template_two_strands, TemplateCandidate, TemplateMatch, TemplateSet,
        DEFAULT_FAMILY_SCORE, DEFAULT_MIN_TEMPLATE_SCORE,
    },
};

/// Global maximum monomer length for ED calculation (set from CLI)
static MAX_ED_LEN: AtomicUsize = AtomicUsize::new(10000);

/// Format current local timestamp as "YYYY-MM-DD HH:MM:SS"
fn timestamp() -> String {
    Local::now().format("%Y-%m-%d %H:%M:%S").to_string()
}

/// Log an INFO message with timestamp
macro_rules! log_info {
    ($($arg:tt)*) => {
        eprintln!("{} - arraysplitter - INFO - {}", timestamp(), format!($($arg)*));
    };
}

/// Calculate edit distance between two sequences using SIMD (triple_accel::levenshtein_exp).
/// Returns None if either string is too long to avoid quadratic blowup.
fn edit_distance(s1: &str, s2: &str) -> Option<usize> {
    let max_ed_len = MAX_ED_LEN.load(Ordering::Relaxed);
    if s1.len() > max_ed_len || s2.len() > max_ed_len {
        return None;
    }
    if s1.is_empty() { return Some(s2.len()); }
    if s2.is_empty() { return Some(s1.len()); }
    Some(levenshtein_exp(s1.as_bytes(), s2.as_bytes()) as usize)
}

/// Compute consensus sequence and Phred-like quality string from monomers.
///
/// Quality encodes the fraction of monomers supporting the consensus base:
/// Q = -10 * log10(1 - support_fraction), capped at 93.
/// Encoded as ASCII char = Q + 33 (same as Illumina Phred+33).
///
/// Examples: 100% support → '~' (Q=93), 90% → '+' (Q=10), 50% → '$' (Q=3)
/// Compute consensus from aligned monomers.
/// Returns (consensus_with_case, iupac, quality_digits):
/// - consensus_with_case: majority-vote base; UPPERCASE if support ≥ 80%, lowercase if variable
/// - iupac: IUPAC ambiguity code (bases with frequency ≥ 20% included)
/// - quality_digits: digit 0-9 per position representing support fraction (9 = 100%, 5 = 50-59%)
fn compute_consensus(monomers: &[&str]) -> (String, String, String) {
    if monomers.is_empty() {
        return (String::new(), String::new(), String::new());
    }

    // Use median length as consensus length
    let mut lengths: Vec<usize> = monomers.iter().map(|m| m.len()).collect();
    lengths.sort_unstable();
    let consensus_len = lengths[lengths.len() / 2];

    let mut col_counts = vec![[0u32; 4]; consensus_len];
    for monomer in monomers {
        let bytes = monomer.as_bytes();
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

        let (best_idx, &best_count) = counts.iter().enumerate()
            .max_by_key(|(_, &c)| c)
            .unwrap();

        let support = best_count as f64 / total as f64;
        let base_upper = match best_idx {
            0 => 'A', 1 => 'C', 2 => 'G', 3 => 'T', _ => 'N',
        };
        consensus.push(base_upper);

        let digit = (support * 10.0).min(9.99) as u8;
        quality.push((b'0' + digit) as char);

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

/// De novo decomposition of satellite DNA arrays into monomers
#[derive(Parser, Debug)]
#[command(author, version, about, long_about = None)]
struct Args {
    /// Input FASTA file
    #[arg(short, long)]
    input: String,

    /// Output prefix
    #[arg(short, long)]
    output: String,

    /// Number of worker threads [default: number of CPUs]
    #[arg(short, long)]
    threads: Option<usize>,

    /// Predefined cut sequences (comma-separated)
    #[arg(short, long)]
    cuts: Option<String>,

    /// Depth for hint discovery [default: 100]
    #[arg(short, long, default_value = "100")]
    depth: usize,

    /// Verbose output
    #[arg(short, long)]
    verbose: bool,

    /// Show statistics and outliers after processing
    #[arg(short, long)]
    stats: bool,

    /// Number of outliers to show [default: 20]
    #[arg(long, default_value = "20")]
    top_outliers: usize,

    /// Maximum monomer length for ED calculation [default: 10000]
    #[arg(long, default_value = "10000")]
    max_ed_len: usize,

    /// Maximum candidate period for autocorrelation scan (bp). Default 5000
    /// preserves prior behaviour. Larger values (e.g. 32000, 100000) detect
    /// very long HOR-level structure at increased compute cost — period
    /// detection is O(L × max_period). Affects --method autocorr only.
    #[arg(long, default_value = "5000")]
    max_period: usize,

    /// Minimum autocorrelation excess (peak above random expectation) below
    /// which `find_period` / `find_period_refined` reject the candidate. Default
    /// 0.05. Sweep target for the Arm A sensitivity table. autocorr only.
    #[arg(long, default_value = "0.05")]
    excess_floor: f64,

    /// Recursive HOR descent stops when the detected sub-period's autocorrelation
    /// drops below this threshold (a sub-monomer becomes a base leaf). Default
    /// 0.5; raising suppresses recursion, lowering encourages it. autocorr only.
    #[arg(long, default_value = "0.5")]
    recursion_termination: f64,

    /// Ratio `len / period` at which an anchor-bounded segment is treated as
    /// a multiplet (n_periods ≥ 2) and gets split. Default 1.5 reproduces the
    /// historical round-half-up boundary. autocorr only.
    #[arg(long, default_value = "1.5")]
    multiplet_factor: f64,

    /// Which period detector to use at each level: `mode-dependent` (default)
    /// keeps the historical split — raw `find_period` at the top level,
    /// `find_period_refined` inside the recursive descent. `raw` forces
    /// `find_period` everywhere; `refined` forces `find_period_refined`. autocorr only.
    #[arg(long, default_value = "mode-dependent")]
    period_finder: String,

    /// Require recursive HOR sub-periods to also pass whole-array support
    /// (`>= 25` compared positions and whole-array excess `>= excess_floor`),
    /// preventing single-copy internal duplications from splitting the array.
    #[arg(long)]
    verify_nested_support: bool,

    /// Decomposition method: autocorr (new pipeline), classic (old), both (run both for comparison)
    #[arg(long, default_value = "autocorr")]
    method: String,

    /// FASTA of family templates (one monomer each, plain A/C/G/T). Position 0
    /// of a template is the family cut point: every array matching a template
    /// is oriented to its strand and cut at its position 0, so all arrays
    /// (reads) of a family share one phase. Arrays matching no template keep
    /// their own anchor and are marked `no_template_match` in summary.tsv.
    #[arg(long, conflicts_with_all = ["phase_sync", "no_phase_sync"])]
    templates: Option<String>,

    /// Default behaviour, kept so existing command lines still parse: build
    /// family templates from the input itself (a first pass over all arrays),
    /// write them to <output>.templates.fasta, then cut every array at its
    /// family template as with --templates. The first pass doubles the run time.
    #[arg(long, conflicts_with = "no_phase_sync")]
    phase_sync: bool,

    /// Turn family phase off: every array is cut at its own anchor k-mer and
    /// leaves come from the recursive descent (sub_hor rows), as in v1.9.x.
    #[arg(long)]
    no_phase_sync: bool,

    /// Minimum fraction of an array's 11-mers found in a template for the
    /// array to be assigned to that family. Used with --templates / --phase-sync.
    #[arg(long, default_value_t = DEFAULT_MIN_TEMPLATE_SCORE)]
    template_min_score: f64,

    /// Which expert finds family phase: `router` (default) sends arrays with
    /// a short leaf period to their own anchor, long homogeneous arrays to the
    /// k-mer expert (11-mer votes on a template; falls back to msa when no
    /// template matches) and long heterogeneous arrays (cut by the v1.9
    /// constellation) to the msa expert (star-MSA consensus templates, every
    /// monomer placed by gapped alignment). `kmer` / `msa` force one expert.
    #[arg(long, default_value = "router")]
    phase_model: String,

    /// Arrays whose own leaf period is shorter than this (bp) are not phased:
    /// they keep their own anchor (phase_source = short_period).
    #[arg(long, default_value_t = 50)]
    phase_min_period: usize,

    /// Router threshold: long arrays whose homogeneity (fraction of their
    /// 11-mers found in their own medoid monomer) is below this, or that the
    /// v1.9 router cut with the constellation, go to the msa expert.
    /// Default 0.15 (calibrated: cat 113-bp heterogeneous fields have median
    /// 0.04; zebra finch and A. thaliana CEN178 arrays median 0.61).
    #[arg(long, default_value_t = 0.15)]
    router_homogeneity: f64,

    /// Experimental: monomer types per heterogeneous array kept as phased
    /// variants of its family (mixture alignment). Default 0 (off): on cat113
    /// it added 2 pat fields but cost 0.6 points on A. thaliana reads and up
    /// to 10x time, because the variants come from other arrays.
    #[arg(long, default_value_t = 0)]
    family_variants: usize,

    /// Use the v1.11 experts: one strand, family template only, descent only
    /// to a whole multiple of the template. By default the structure model
    /// checks the plain tandem assumptions and routes around them: monomers
    /// on both strands (inversions), the array's own consensus learned from
    /// its turns (heterogeneous and subfamily arrays), inserts and composite
    /// units (spacer), and short-period arrays that also hold a long repeat
    /// (`mixed`). summary.tsv column `structure` lists what was found.
    #[arg(long)]
    no_structure: bool,
}

/// How family templates are matched and how cuts are placed.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum PhaseModel {
    /// Route each array to an expert: short period -> own anchor; long and
    /// homogeneous -> kmer (falls back to msa); long and heterogeneous -> msa.
    Router,
    /// Force the k-mer expert for every long array.
    Kmer,
    /// Force the MSA expert for every long array.
    Msa,
}

/// Family templates in use for this run (`--templates` / `--phase-sync`).
struct PhaseConfig {
    templates: TemplateSet,
    min_score: f64,
    model: PhaseModel,
    /// Arrays whose own leaf period is shorter are cut at their own anchor.
    min_period: usize,
    /// Router: arrays with homogeneity below this go to the msa expert.
    route_homogeneity: f64,
    /// Structure model (default) or the v1.11 experts (`--no-structure`).
    structure: bool,
}

/// k-mer expert arrays whose other-strand template 11-mers reach this share
/// of all template hits (and [`INVERSION_MIN_HITS`]) hold an inverted block:
/// they are cut by the two-strand structure model instead.
const INVERSION_MIN_SHARE: f64 = 0.05;
const INVERSION_MIN_HITS: usize = 20;

/// Input record for workers
struct InputRecord {
    /// 0-based position in the input file (keys the pass-1 cache).
    index: usize,
    id: String,
    sequence: String,
}

/// Pre-computed per-monomer info
struct MonomerOutput {
    sequence: String,
    piece_type: String,  // "monomer" or "flank"
    source: String,
    ed_tmpl: Option<usize>,
    ed_prev: Option<usize>,
    ed_next: Option<usize>,
}

/// Output record from workers (all computation done)
struct OutputRecord {
    header: String,
    monomers: Vec<MonomerOutput>,
    cut_sequence: String,
    was_reversed: bool,
    period: usize,
    array_len: usize,
    autocorr_period: Option<usize>,
    autocorr_value: Option<f64>,
    autocorr_excess: Option<f64>,
    method: String,
    // Pre-computed statistics:
    n_monomers: usize,
    ed_per_bp: Option<f64>,
    cv: f64,
    mean_ed_tmpl: Option<f64>,
    mean_ed_prev: Option<f64>,
    mean_ed_next: Option<f64>,
    // Pre-computed consensus:
    consensus_seq: String,
    iupac_str: String,
    quality_str: String,
    // Recursive HOR decomposition:
    recursive_result: RecursiveResult,
    // Family phase (templates):
    family_id: String,
    /// own_anchor | template | template_hor | template_no_cut | no_template_match | no_template_of_period
    phase_source: String,
    template_score: Option<f64>,
    /// Expert the router used: - | no_period | short_period | kmer | kmer_to_msa | msa
    phase_expert: String,
    /// Router input: fraction of the array's 11-mers in its own medoid monomer.
    homogeneity: Option<f64>,
    /// Structure found by the structure model (`structure` column): comma
    /// list of inversion, inserts:N, self_trained, composite, mixed, or
    /// tandem; `-` when the array was not cut by it.
    structure: String,
}

/// Own-anchor decomposition: (pieces, cut_sequence, period, autocorr_period,
/// autocorr_value, piece sources, top-level regime of the autocorr router).
type OwnTuple = (Vec<String>, String, usize, Option<usize>, Option<f64>, Vec<String>, Option<LevelRegime>);

/// The array's own decomposition (no templates) on the strand it is given.
fn own_decompose(
    working_array: &str,
    predefined_cuts: &Option<Vec<String>>,
    depth: usize,
    verbose: bool,
    method: &str,
    max_period: usize,
    autocorr_params: &AutocorrParams,
) -> OwnTuple {
    match method {
        "autocorr" => {
            let result = decompose_array_autocorr(&working_array, verbose, max_period, autocorr_params);
            // No heuristics for autocorr method (it handles its own splitting)
            (
                result.monomers,
                result.cut_sequence,
                result.period,
                result.autocorr_period,
                result.autocorr_value,
                result.monomer_sources,
                result.regime,
            )
        }
        _ => {
            // Classic method
            let effective_depth = if working_array.len() > 100_000 {
                depth.min(30)
            } else if working_array.len() > 50_000 {
                depth.min(50)
            } else {
                depth
            };

            let result = if let Some(cuts) = predefined_cuts {
                decompose_array_with_cuts(&working_array, cuts, verbose)
            } else {
                decompose_array(&working_array, effective_depth, None, verbose)
            };

            let decomposition = apply_all_heuristics(
                &result.monomers,
                &result.cut_sequence,
                &result.alternative_anchors,
                verbose,
            );
            (
                decomposition,
                result.cut_sequence,
                result.period,
                None,
                None,
                Vec::new(),
                None,
            )
        }
    }
}

/// Piece-source labels seen so far; `OwnDecomp` stores an index per piece.
static SOURCE_LABELS: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

/// Own decomposition kept from the `--phase-sync` first pass so the second
/// pass does not recompute it: piece ends, source codes and the scalars.
struct OwnDecomp {
    /// Strand it was computed on, relative to the input (true = reverse complement).
    reversed: bool,
    array_len: usize,
    ends: Vec<u32>,
    sources: Vec<u16>,
    cut_sequence: String,
    period: usize,
    autocorr_period: Option<usize>,
    autocorr_value: Option<f64>,
    /// Median leaf length of the own decomposition (set after pass 1's
    /// recursive descent; 0 = no leaves).
    leaf_period: usize,
    /// Phase unit of the array for family building: star-MSA consensus of
    /// the own leaves (msa expert) or their medoid (kmer expert), canonical strand.
    consensus: Option<String>,
    /// Top-level regime of the autocorr router.
    regime: Option<LevelRegime>,
    /// Some own leaf was cut by the heterogeneous constellation (v1.9).
    leaf_heterogeneous: bool,
    /// [`homogeneity`] of the array (None when it has no medoid leaf).
    homogeneity: Option<f64>,
    /// Cached [`own_leaf_cuts`] on `self.reversed` strand from pass 1.
    leaf_cuts: Option<Vec<u32>>,
}

impl OwnDecomp {
    /// `None` when the pieces do not tile `working` (then pass 2 recomputes).
    fn capture(own: &OwnTuple, working: &str, reversed: bool) -> Option<Self> {
        let (pieces, cut, period, ac_p, ac_v, sources, regime) = own;
        if pieces.iter().map(|p| p.len()).sum::<usize>() != working.len() || pieces.concat() != working {
            return None;
        }
        let mut ends = Vec::with_capacity(pieces.len());
        let mut acc = 0usize;
        for p in pieces {
            acc += p.len();
            ends.push(acc as u32);
        }
        let codes = {
            let mut table = SOURCE_LABELS.lock().unwrap();
            sources
                .iter()
                .map(|s| match table.iter().position(|t| t == s) {
                    Some(i) => i as u16,
                    None => {
                        table.push(s.clone());
                        (table.len() - 1) as u16
                    }
                })
                .collect()
        };
        Some(Self {
            reversed,
            array_len: working.len(),
            ends,
            sources: codes,
            cut_sequence: cut.clone(),
            period: *period,
            autocorr_period: *ac_p,
            autocorr_value: *ac_v,
            leaf_period: 0,
            consensus: None,
            regime: *regime,
            leaf_heterogeneous: false,
            homogeneity: None,
            leaf_cuts: None,
        })
    }

    /// Pieces on `working` (the same array, on strand `reversed`). Pieces
    /// computed on the other strand are mapped through the reverse complement.
    fn restore(&self, working: &str, reversed: bool) -> OwnTuple {
        assert_eq!(
            working.len(),
            self.array_len,
            "input changed between the two passes (array length {} in pass 1, {} now)",
            self.array_len,
            working.len()
        );
        let table = SOURCE_LABELS.lock().unwrap();
        let mut bounds: Vec<(usize, usize)> = Vec::with_capacity(self.ends.len());
        let mut start = 0usize;
        for &e in &self.ends {
            bounds.push((start, e as usize));
            start = e as usize;
        }
        let mut sources: Vec<String> = self.sources.iter().map(|&c| table[c as usize].clone()).collect();
        if reversed != self.reversed {
            let n = working.len();
            bounds = bounds.into_iter().rev().map(|(s, e)| (n - e, n - s)).collect();
            sources.reverse();
        }
        let pieces = bounds.iter().map(|&(s, e)| working[s..e].to_string()).collect();
        (pieces, self.cut_sequence.clone(), self.period, self.autocorr_period, self.autocorr_value, sources, self.regime)
    }
}

/// Monomer / flank label of every top-level piece.
fn classify_pieces(decomposition: &[String], monomer_sources: &[String], period: usize, method: &str) -> Vec<&'static str> {
    // Determine flank threshold
    let flank_threshold = if period > 0 {
        (period as f64 * 0.7) as usize
    } else if !decomposition.is_empty() {
        let avg: f64 = decomposition.iter().map(|m| m.len()).sum::<usize>() as f64
            / decomposition.len() as f64;
        (avg * 0.7) as usize
    } else {
        0
    };
    decomposition.iter().enumerate().map(|(i, monomer)| {
        let source = if i < monomer_sources.len() { monomer_sources[i].as_str() } else { "" };
        if source.contains("flank") {
            "flank"
        } else if source.starts_with("template") {
            "monomer"
        } else if source == "no_period" || source == "no_anchor" {
            "monomer"
        } else if method == "autocorr" {
            if monomer.len() < flank_threshold && (i == 0 || i == decomposition.len() - 1) {
                "flank"
            } else {
                "monomer"
            }
        } else {
            // Classic method
            if monomer.len() < flank_threshold && (i == 0 || i == decomposition.len() - 1) {
                "flank"
            } else {
                "monomer"
            }
        }
    }).collect()
}

/// Start positions (in the pieces' coordinates) of every leaf of the own
/// decomposition: recursive descent of the monomer pieces, as v1.9.x does.
/// Leaves tile their piece, so starts are cumulative lengths inside it.
fn own_leaf_cuts(pieces: &[String], sources: &[String], period: usize, method: &str, params: &AutocorrParams) -> Vec<usize> {
    own_leaves(pieces, sources, period, method, params).0
}

/// Own leaf boundaries (see [`own_leaf_cuts`]), leaf sequences and leaf sources.
fn own_leaves(pieces: &[String], sources: &[String], period: usize, method: &str, params: &AutocorrParams) -> (Vec<usize>, Vec<String>, Vec<String>) {
    let types = classify_pieces(pieces, sources, period, method);
    let mut starts = Vec::with_capacity(pieces.len());
    let mut acc = 0usize;
    for p in pieces {
        starts.push(acc);
        acc += p.len();
    }
    let hor: Vec<(usize, String)> = pieces.iter().enumerate()
        .filter(|(i, _)| types[*i] == "monomer")
        .map(|(i, m)| (i, m.clone()))
        .collect();
    let mut cuts: Vec<usize> = starts.clone();
    cuts.push(acc);
    let mut seqs = Vec::new();
    let mut leaf_sources = Vec::new();
    if !hor.is_empty() {
        let rec = decompose_hors_to_base(&hor, DEFAULT_MIN_SUBMONOMER_LEN, params);
        let mut cursor: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
        for leaf in &rec.base_monomers {
            let c = cursor.entry(leaf.hor_idx).or_insert(starts[leaf.hor_idx]);
            cuts.push(*c);
            *c += leaf.sequence.len();
        }
        leaf_sources = rec.base_monomers.iter().map(|m| m.source.clone()).collect();
        seqs = rec.base_monomers.into_iter().map(|m| m.sequence).collect();
    }
    cuts.sort_unstable();
    cuts.dedup();
    (cuts, seqs, leaf_sources)
}

/// Split leaves at spacer stretches of the periodic alignment: a piece inside
/// a spacer becomes its own leaf with source `spacer` (non-template sequence,
/// e.g. the insert of a composite HOR unit); the rest keep their source.
fn split_spacers(leaves: Vec<arraysplitter_rs::PhasedLeaf>, spacers: &[(usize, usize)], working: &str) -> Vec<arraysplitter_rs::PhasedLeaf> {
    if spacers.is_empty() {
        return leaves;
    }
    let mut out = Vec::with_capacity(leaves.len() + spacers.len() * 2);
    for leaf in leaves {
        let (s, e) = (leaf.start, leaf.start + leaf.seq.len());
        let mut bounds = vec![s, e];
        for &(a, b) in spacers {
            for x in [a, b] {
                if x > s && x < e {
                    bounds.push(x);
                }
            }
        }
        bounds.sort_unstable();
        bounds.dedup();
        for w in bounds.windows(2) {
            let in_spacer = spacers.iter().any(|&(a, b)| w[0] >= a && w[1] <= b);
            out.push(arraysplitter_rs::PhasedLeaf {
                parent: leaf.parent,
                start: w[0],
                seq: working[w[0]..w[1]].to_string(),
                source: if in_spacer { "spacer".to_string() } else { leaf.source.clone() },
            });
        }
    }
    out
}

/// Split every leaf with source `which` at the cuts strictly inside it; the
/// pieces get source `to` (a spacer of a mixed array, cut by its own short
/// period). `cuts` must be sorted.
fn split_at_own_cuts(leaves: Vec<arraysplitter_rs::PhasedLeaf>, which: &str, to: &str, cuts: &[usize], working: &str) -> Vec<arraysplitter_rs::PhasedLeaf> {
    let mut out = Vec::with_capacity(leaves.len());
    for leaf in leaves {
        let (s, e) = (leaf.start, leaf.start + leaf.seq.len());
        if leaf.source != which {
            out.push(leaf);
            continue;
        }
        let lo = cuts.partition_point(|&c| c <= s);
        let hi = cuts.partition_point(|&c| c < e);
        if lo >= hi {
            out.push(leaf);
            continue;
        }
        let mut bounds = vec![s];
        bounds.extend_from_slice(&cuts[lo..hi]);
        bounds.push(e);
        for w in bounds.windows(2) {
            out.push(arraysplitter_rs::PhasedLeaf { parent: leaf.parent, start: w[0], seq: working[w[0]..w[1]].to_string(), source: to.to_string() });
        }
    }
    out
}

/// A mixed array's end flanks that its own short period cuts become pieces
/// of their own (`template_own_segment`) with leaves `own_in_spacer`: the
/// short repeat at a read end (telomeric, say) keeps its monomers.
fn own_segments_at_flanks(lay: &mut arraysplitter_rs::PhasedLayout, cuts: &[usize], working: &str) {
    let mut start = 0usize;
    let mut added = Vec::new();
    for (pi, piece) in lay.pieces.iter().enumerate() {
        let (a, b) = (start, start + piece.len());
        start = b;
        let src = &mut lay.sources[pi];
        if src != "template_left_flank" && src != "template_right_flank" {
            continue;
        }
        let lo = cuts.partition_point(|&c| c <= a);
        let hi = cuts.partition_point(|&c| c < b);
        if lo >= hi {
            continue;
        }
        *src = "template_own_segment".to_string();
        let mut bounds = vec![a];
        bounds.extend_from_slice(&cuts[lo..hi]);
        bounds.push(b);
        for w in bounds.windows(2) {
            added.push(arraysplitter_rs::PhasedLeaf { parent: pi, start: w[0], seq: working[w[0]..w[1]].to_string(), source: "own_in_spacer".to_string() });
        }
    }
    if !added.is_empty() {
        lay.leaves.extend(added);
        lay.leaves.sort_by_key(|l| l.start);
    }
}

/// Median leaf length of the array's own decomposition (recursive descent of
/// its monomer pieces), the same value process_array reports as mono_period.
/// 0 when there are no leaves. Used to restrict templates to the array's own
/// monomer period.
fn own_leaf_period(own: &OwnTuple, method: &str, params: &AutocorrParams) -> usize {
    let (pieces, _, period, _, _, sources, _) = own;
    let types = classify_pieces(pieces, sources, *period, method);
    let hor: Vec<(usize, String)> = pieces.iter().enumerate()
        .filter(|(i, _)| types[*i] == "monomer")
        .map(|(i, m)| (i, m.clone()))
        .collect();
    if hor.is_empty() {
        return 0;
    }
    decompose_hors_to_base(&hor, DEFAULT_MIN_SUBMONOMER_LEN, params).median_period
}

/// Process a single array
fn process_array(
    id: &str,
    array: &str,
    predefined_cuts: &Option<Vec<String>>,
    depth: usize,
    verbose: bool,
    method: &str,
    max_period: usize,
    autocorr_params: &AutocorrParams,
    phase: Option<&PhaseConfig>,
    cached: Option<&OwnDecomp>,
    candidate_only: bool,
) -> OutputRecord {
    let array_len = array.len();

    // Normalize to uppercase for consistent processing
    let array_upper = array.to_uppercase();

    // The own decomposition is computed (or restored from the pass-1 cache)
    // on the canonical strand first: the template is chosen among templates
    // that fit its leaf period, and its pieces are then mapped to the
    // template strand. Cached and --templates runs therefore agree.
    let canonical_reversed = !is_canonical_orientation(&array_upper);
    let canonical = if canonical_reversed { get_revcomp(&array_upper) } else { array_upper.clone() };
    let own_canon: OwnTuple = match cached {
        Some(c) => c.restore(&canonical, canonical_reversed),
        None => own_decompose(&canonical, predefined_cuts, depth, verbose, method, max_period, autocorr_params),
    };

    // Family and strand: only templates within 0.8-1.25x of the array's own
    // leaf period are eligible. A 532-bp trimer template shares more 11-mers
    // with HOR reads than the 178-bp monomer template, but cutting 178-bp
    // monomers on its lattice turns HOR units into leaves.
    let mut unmatched: Option<(&'static str, f64)> = None;
    let mut expert: &'static str = "-";
    let mut homogeneity_out: Option<f64> = None;
    let mut expert_model = PhaseModel::Kmer;
    let mut structure_out = "-".to_string();
    // Structure model: median length of its complete turns (the monomer
    // period; spacer and partial pieces are not monomers).
    let mut turn_period: Option<usize> = None;
    let matched = match phase {
        None => None,
        Some(p) => {
            let leaf_period = cached
                .map(|c| c.leaf_period)
                .unwrap_or_else(|| own_leaf_period(&own_canon, method, autocorr_params));
            let fits = |t: &arraysplitter_rs::PhaseTemplate| {
                leaf_period > 0 && t.len() * 5 >= leaf_period * 4 && t.len() * 4 <= leaf_period * 5
            };
            let try_kmer = || -> Result<TemplateMatch, (&'static str, f64)> {
                match p.templates.assign_where(&array_upper, fits) {
                    Some(m) if m.score >= p.min_score => Ok(m),
                    m_fit => {
                        let any = p.templates.assign(&array_upper);
                        Err(match any {
                            Some(a) if a.score >= p.min_score => ("no_template_of_period", a.score),
                            _ => ("no_template_match", m_fit.or(any).map_or(0.0, |m| m.score)),
                        })
                    }
                }
            };
            // The array's consensus (canonical strand) is aligned to the
            // families; identity, not shared k-mers, decides.
            let try_msa = || -> Result<TemplateMatch, (&'static str, f64)> {
                let consensus = cached.and_then(|c| c.consensus.clone()).or_else(|| {
                    let (_, leaves, _) = own_leaves(&own_canon.0, &own_canon.5, own_canon.2, method, autocorr_params);
                    star_consensus(&leaves.iter().map(|s| s.as_str()).collect::<Vec<_>>())
                });
                let cons = consensus.ok_or(("no_template_match", 0.0))?;
                match best_family(&cons, &p.templates, true) {
                    Some((i, id, rev, _)) if id >= MIN_ARRAY_IDENTITY => {
                        Ok(TemplateMatch { template_idx: i, reverse: rev != canonical_reversed, score: id })
                    }
                    fit_best => {
                        let any = best_family(&cons, &p.templates, false);
                        Err(match any {
                            Some(a) if a.1 >= MIN_ARRAY_IDENTITY => ("no_template_of_period", a.1),
                            _ => ("no_template_match", fit_best.or(any).map_or(0.0, |m| m.1)),
                        })
                    }
                }
            };
            let no_period = own_canon.2 >= array_len || leaf_period == 0;
            if no_period {
                expert = "no_period";
                unmatched = Some(("no_template_match", 0.0));
                None
            } else if leaf_period < p.min_period {
                match if p.structure { find_mixed(&canonical, p.min_period, &p.templates) } else { None } {
                    Some((i, rev, y)) => {
                        // A long repeat inside a short-period array: the
                        // family cuts its monomers, the own short period the
                        // rest. Nearly all in turns: the short period was
                        // spurious and the array is the long repeat.
                        expert = if y > MIXED_MAX_YIELD { "short_to_long" } else { "mixed" };
                        expert_model = PhaseModel::Msa;
                        let t = &p.templates.templates[i];
                        Some((p, TemplateMatch { template_idx: i, reverse: rev != canonical_reversed, score: t.len() as f64 / leaf_period as f64 }))
                    }
                    None => {
                        expert = "short_period";
                        unmatched = Some(("short_period", 0.0));
                        None
                    }
                }
            } else {
                let (leaf_het, homog) = match cached {
                    Some(c) => (c.leaf_heterogeneous, c.homogeneity),
                    None => {
                        let (_, seqs, srcs) = own_leaves(&own_canon.0, &own_canon.5, own_canon.2, method, autocorr_params);
                        let refs: Vec<&str> = seqs.iter().map(|s| s.as_str()).collect();
                        let h = medoid_leaf(&refs).map(|(m, _)| homogeneity(&canonical, &m));
                        (srcs.iter().any(|s| s == "constellation_anchor"), h)
                    }
                };
                homogeneity_out = homog;
                let heterogeneous = own_canon.6 == Some(LevelRegime::HeterogeneousConstellation)
                    || leaf_het
                    || homog.map_or(false, |h| h < p.route_homogeneity);
                let first = match p.model {
                    PhaseModel::Kmer => PhaseModel::Kmer,
                    PhaseModel::Msa => PhaseModel::Msa,
                    PhaseModel::Router => if heterogeneous { PhaseModel::Msa } else { PhaseModel::Kmer },
                };
                // Descent first: a shorter family that explains the array cuts
                // it at a finer level (a HOR whose own decomposition stopped at
                // the HOR, cut into the family's monomers).
                let descent = if p.model != PhaseModel::Router {
                    None
                } else if p.structure {
                    find_descent_structured(&canonical, leaf_period, &p.templates).map(|d| (d.template_idx, d.reverse, d.turn_yield))
                } else {
                    find_descent(&canonical, leaf_period, &p.templates)
                };
                let outcome = match (descent, first) {
                    (Some((i, rev, id)), _) => {
                        expert = "descent";
                        Ok((TemplateMatch { template_idx: i, reverse: rev != canonical_reversed, score: id }, PhaseModel::Msa))
                    }
                    (None, PhaseModel::Msa) => {
                        expert = "msa";
                        try_msa().map(|m| (m, PhaseModel::Msa))
                    }
                    (None, _) => match try_kmer() {
                        Ok(m) => {
                            // An inverted block: the k-mer lattice is one strand.
                            let t = &p.templates.templates[m.template_idx];
                            let (this, other) = t.strand_hits(array_upper.as_bytes());
                            let (on, off) = if m.reverse { (other, this) } else { (this, other) };
                            if p.structure && off >= INVERSION_MIN_HITS && off as f64 >= INVERSION_MIN_SHARE * (on + off) as f64 {
                                expert = "kmer_inverted";
                                Ok((m, PhaseModel::Msa))
                            } else {
                                expert = "kmer";
                                Ok((m, PhaseModel::Kmer))
                            }
                        }
                        Err(e) if p.model == PhaseModel::Router => {
                            // Homogeneous by the v1.9 router, but no template
                            // shares enough 11-mers: let the msa expert try.
                            expert = "kmer_to_msa";
                            try_msa().map(|m| (m, PhaseModel::Msa)).map_err(|e2| if e2.1 >= e.1 { e2 } else { e })
                        }
                        Err(e) => {
                            expert = "kmer";
                            Err(e)
                        }
                    },
                };
                match outcome {
                    Ok((m, model)) => {
                        expert_model = model;
                        Some((p, m))
                    }
                    Err(e) => {
                        unmatched = Some(e);
                        None
                    }
                }
            }
        }
    };
    let (working_array, was_reversed) = match matched {
        Some((_, m)) => {
            if m.reverse { (get_revcomp(&array_upper), true) } else { (array_upper, false) }
        }
        None => (canonical.clone(), canonical_reversed),
    };

    let mut template_leaves: Option<Vec<arraysplitter_rs::PhasedLeaf>> = None;
    let own = if was_reversed == canonical_reversed {
        own_canon
    } else {
        match OwnDecomp::capture(&own_canon, &canonical, canonical_reversed) {
            Some(c) => c.restore(&working_array, was_reversed),
            // Pieces that do not tile cannot be mapped: cut this strand itself.
            None => own_decompose(&working_array, predefined_cuts, depth, verbose, method, max_period, autocorr_params),
        }
    };
    let (mut decomposition, mut cut_sequence, mut period, autocorr_period, autocorr_value, mut monomer_sources, _) = own;

    // --- Family template: re-cut at template position 0 ---
    let (family_id, phase_source, template_score) = match (phase, matched) {
        (None, _) => ("-".to_string(), "own_anchor".to_string(), None),
        (Some(_), None) => {
            let (status, score) = unmatched.unwrap_or(("no_template_match", 0.0));
            ("-".to_string(), status.to_string(), Some(score))
        }
        (Some(_), Some((p, m))) => {
            let template = &p.templates.templates[m.template_idx];
            let mut layout = match expert_model {
                PhaseModel::Kmer | PhaseModel::Router => {
                    if p.structure {
                        let lay = layout_from_template_two_strands(&working_array, &decomposition, period, template);
                        let n_fwd = lay.leaves.iter().filter(|l| l.source == "template").count();
                        let n_rev = lay.leaves.iter().filter(|l| l.source == "template_rc").count();
                        if n_fwd >= 2 && n_rev >= 2 {
                            structure_out = "inversion".to_string();
                        }
                        lay
                    } else {
                        layout_from_template(&working_array, &decomposition, period, template)
                    }
                }
                PhaseModel::Msa if p.structure => {
                    // Structure model: both strands, the array's own consensus
                    // learned from its turns, spacer for non-monomer sequence.
                    let t = template.seq.as_bytes();
                    match fit_array(working_array.as_bytes(), &template.all_variants(), &arraysplitter_rs::periodic::DEFAULT_COSTS) {
                        Some(f) => {
                            let wa = &f.alignment;
                            let mut lay = layout_from_cuts(&working_array, &decomposition, period, template.len(), wa.cuts.clone(), |s: &[u8]| {
                                place_identity(s, t).unwrap_or(0.0)
                            });
                            let spacers: Vec<(usize, usize)> = wa.segments.iter().filter_map(|g| match g {
                                Segment::Spacer { start, end } if end - start >= template.len() / 2 => Some((*start, *end)),
                                _ => None,
                            }).collect();
                            lay.leaves = split_spacers(std::mem::take(&mut lay.leaves), &spacers, &working_array);
                            // Complete turns on the reverse strand.
                            let rev: std::collections::HashSet<(usize, usize)> = wa.turns.iter()
                                .filter(|x| f.reverse(x.cycle)).map(|x| (x.start, x.end)).collect();
                            for leaf in lay.leaves.iter_mut() {
                                if rev.contains(&(leaf.start, leaf.start + leaf.seq.len())) {
                                    leaf.source = format!("{}_rc", leaf.source);
                                }
                            }
                            if expert == "mixed" || expert == "short_to_long" {
                                // The rest of a mixed array: its own short period.
                                let own_cuts = cached
                                    .filter(|c| c.reversed == was_reversed)
                                    .and_then(|c| c.leaf_cuts.as_ref())
                                    .map(|lc| lc.iter().map(|&x| x as usize).collect::<Vec<_>>())
                                    .unwrap_or_else(|| own_leaf_cuts(&decomposition, &monomer_sources, period, method, autocorr_params));
                                lay.leaves = split_at_own_cuts(std::mem::take(&mut lay.leaves), "spacer", "own_in_spacer", &own_cuts, &working_array);
                                own_segments_at_flanks(&mut lay, &own_cuts, &working_array);
                            }
                            let mut flags = Shape::of(&f, working_array.len(), template.len()).flags();
                            if expert == "mixed" {
                                flags.retain(|x| x != "tandem");
                                flags.push("mixed".to_string());
                            }
                            structure_out = flags.join(",");
                            let mut tl: Vec<usize> = wa.turns.iter().map(|x| x.end - x.start).collect();
                            tl.sort_unstable();
                            turn_period = tl.get(tl.len() / 2).copied();
                            lay
                        }
                        None => layout_from_template_two_strands(&working_array, &decomposition, period, template),
                    }
                }
                PhaseModel::Msa => {
                    // The whole array is aligned to the periodic template (wrap-around
                    // DP): a cut wherever the path crosses template position 0,
                    // spacer stretches for non-template sequence.
                    let t = template.seq.as_bytes();
                    match wrap_align_family(working_array.as_bytes(), &template.all_variants()).map(|x| x.0) {
                        Some(wa) => {
                            let mut lay = layout_from_cuts(&working_array, &decomposition, period, template.len(), wa.cuts.clone(), |s: &[u8]| {
                                place_identity(s, t).unwrap_or(0.0)
                            });
                            let spacers: Vec<(usize, usize)> = wa.segments.iter().filter_map(|g| match g {
                                Segment::Spacer { start, end } if end - start >= template.len() / 2 => Some((*start, *end)),
                                _ => None,
                            }).collect();
                            lay.leaves = split_spacers(std::mem::take(&mut lay.leaves), &spacers, &working_array);
                            lay
                        }
                        None => layout_from_template(&working_array, &decomposition, period, template),
                    }
                }
            };
            if layout.leaves.iter().any(|l| l.source == "template_gap") {
                // Where the template could not place cuts, use the array's own
                // leaf boundaries (own anchor / constellation of v1.9.x).
                let cuts = cached
                    .filter(|c| c.reversed == was_reversed)
                    .and_then(|c| c.leaf_cuts.as_ref())
                    .map(|lc| lc.iter().map(|&x| x as usize).collect::<Vec<_>>())
                    .unwrap_or_else(|| own_leaf_cuts(&decomposition, &monomer_sources, period, method, autocorr_params));
                layout.leaves = fill_gaps_with_own_cuts(
                    std::mem::take(&mut layout.leaves), &cuts, template.len(), &working_array,
                );
            }
            let source = if layout.sources.len() == 1 && layout.sources[0] == "template_flank_no_cut" {
                "template_no_cut"
            } else if layout.hor_snapped {
                "template_hor"
            } else {
                "template"
            };
            decomposition = layout.pieces;
            monomer_sources = layout.sources;
            period = layout.period;
            cut_sequence = template.cut_kmer().to_string();
            template_leaves = Some(layout.leaves);
            (template.id.clone(), source.to_string(), Some(m.score))
        }
    };

    // --- Compute all per-monomer stats in the worker thread ---

    let piece_types = classify_pieces(&decomposition, &monomer_sources, period, method);

    // Select template monomer (median length among non-flanks)
    let mut non_flank_lengths: Vec<(usize, usize)> = decomposition.iter().enumerate()
        .filter(|(i, _)| piece_types[*i] == "monomer")
        .map(|(i, m)| (i, m.len()))
        .collect();
    non_flank_lengths.sort_by_key(|(_, len)| *len);

    let template_idx = if !non_flank_lengths.is_empty() {
        Some(non_flank_lengths[non_flank_lengths.len() / 2].0)
    } else {
        None
    };
    let template_monomer = template_idx.map(|idx| decomposition[idx].as_str());

    // Compute EDs
    let mut ed_tmpls: Vec<Option<usize>> = vec![None; decomposition.len()];
    let mut ed_prevs: Vec<Option<usize>> = vec![None; decomposition.len()];
    let mut ed_nexts: Vec<Option<usize>> = vec![None; decomposition.len()];

    for (i, monomer) in decomposition.iter().enumerate() {
        if candidate_only { break; } // pass 1 needs only the leaves
        if piece_types[i] != "monomer" { continue; }

        if let Some(tmpl) = template_monomer {
            if template_idx == Some(i) {
                ed_tmpls[i] = Some(0);
            } else {
                ed_tmpls[i] = edit_distance(tmpl, monomer);
            }
        }
        // ed_next[i] and ed_prev[i + 1] are the same pair: computed once.
        if i + 1 < decomposition.len() && piece_types[i + 1] == "monomer" {
            let d = edit_distance(monomer, &decomposition[i + 1]);
            ed_nexts[i] = d;
            ed_prevs[i + 1] = d;
        }
    }

    // Compute array-level statistics
    let n_monomers = piece_types.iter().filter(|&&t| t == "monomer").count();
    let ed_tmpl_values: Vec<f64> = ed_tmpls.iter().filter_map(|e| e.map(|v| v as f64)).collect();
    let ed_prev_values: Vec<f64> = ed_prevs.iter().filter_map(|e| e.map(|v| v as f64)).collect();
    let ed_next_values: Vec<f64> = ed_nexts.iter().filter_map(|e| e.map(|v| v as f64)).collect();
    let monomer_len_values: Vec<f64> = decomposition.iter().enumerate()
        .filter(|(i, _)| piece_types[*i] == "monomer")
        .map(|(_, m)| m.len() as f64)
        .collect();

    let mean_ed_tmpl = if !ed_tmpl_values.is_empty() {
        Some(ed_tmpl_values.iter().sum::<f64>() / ed_tmpl_values.len() as f64)
    } else { None };
    let mean_ed_prev = if !ed_prev_values.is_empty() {
        Some(ed_prev_values.iter().sum::<f64>() / ed_prev_values.len() as f64)
    } else { None };
    let mean_ed_next = if !ed_next_values.is_empty() {
        Some(ed_next_values.iter().sum::<f64>() / ed_next_values.len() as f64)
    } else { None };
    let mean_monomer_len = if !monomer_len_values.is_empty() {
        monomer_len_values.iter().sum::<f64>() / monomer_len_values.len() as f64
    } else { 0.0 };
    let ed_per_bp = if let Some(prev) = mean_ed_prev {
        if mean_monomer_len > 0.0 {
            Some(prev / mean_monomer_len)
        } else {
            None
        }
    } else {
        None
    };

    let cv = if monomer_len_values.len() > 1 && mean_monomer_len > 0.0 {
        let variance: f64 = monomer_len_values.iter()
            .map(|&x| (x - mean_monomer_len).powi(2))
            .sum::<f64>() / monomer_len_values.len() as f64;
        variance.sqrt() / mean_monomer_len
    } else { 0.0 };

    // Compute consensus (all monomers except flanks)
    let consensus_monomers: Vec<&str> = decomposition.iter().enumerate()
        .filter(|(i, _)| piece_types[*i] == "monomer")
        .map(|(_, m)| m.as_str())
        .collect();

    let (consensus_seq, iupac_str, quality_str) = if consensus_monomers.len() >= 2 && !candidate_only {
        compute_consensus(&consensus_monomers)
    } else {
        (String::new(), String::new(), String::new())
    };

    // Recursive HOR decomposition: decompose each HOR monomer into base-level monomers.
    // Pairs each monomer sequence with its 0-based index in `decomposition` so parent_idx
    // in monomers.tsv and intermediate_hors in hors.tsv correctly join with the parent row.
    // (Not needed when a family template defines the leaves.)
    let hor_monomer_seqs: Vec<(usize, String)> = if template_leaves.is_some() {
        Vec::new()
    } else {
        decomposition.iter()
            .enumerate()
            .filter(|(i, _)| piece_types[*i] == "monomer")
            .map(|(i, m)| (i, m.clone()))
            .collect()
    };

    let mut recursive_result = if let Some(leaves) = &template_leaves {
        // The template defines the leaf unit: no recursive descent.
        let leaf_period = phase
            .zip(matched)
            .map(|(p, (_, m))| p.templates.templates[m.template_idx].len())
            .unwrap_or(period);
        // When template leaves coincide 1-to-1 with the top-level `"monomer"` pieces,
        // reuse the adjacent edit distances and consensus already computed above.
        let mono_indices: Vec<usize> = (0..decomposition.len())
            .filter(|&i| piece_types[i] == "monomer")
            .collect();
        let exact_monomer_leaves = !candidate_only
            && leaves.len() == mono_indices.len()
            && leaves.iter().zip(mono_indices.iter()).all(|(l, &mi)| {
                l.parent == mi && l.seq == decomposition[mi]
            });
        if exact_monomer_leaves {
            let mut adj = Vec::with_capacity(leaves.len().saturating_sub(1));
            for k in 0..leaves.len().saturating_sub(1) {
                let mi = mono_indices[k];
                let d = if mono_indices[k + 1] == mi + 1 {
                    ed_nexts[mi]
                } else {
                    edit_distance(&leaves[k].seq, &leaves[k + 1].seq)
                };
                adj.push(d);
            }
            let pre_cons = Some((consensus_seq.clone(), iupac_str.clone(), quality_str.clone()));
            recursive_result_from_leaves_with_adj(leaves, leaf_period, Some(&adj), pre_cons)
        } else {
            recursive_result_from_leaves_with_adj(leaves, leaf_period, None, None)
        }
    } else if !hor_monomer_seqs.is_empty() {
        decompose_hors_to_base(
            &hor_monomer_seqs,
            DEFAULT_MIN_SUBMONOMER_LEN,
            autocorr_params,
        )
    } else {
        RecursiveResult {
            base_monomers: Vec::new(),
            intermediate_hors: Vec::new(),
            max_depth: 0,
            n_expected: 0,
            median_period: 0,
            mean_autocorr: 0.0,
            consensus_seq: String::new(),
            iupac_str: String::new(),
            quality_str: String::new(),
            period_classes: "-".to_string(),
        }
    };

    if let Some(p) = turn_period {
        recursive_result.median_period = p;
    }

    // Build MonomerOutput vec
    let monomers: Vec<MonomerOutput> = decomposition.into_iter().enumerate().map(|(i, seq)| {
        let source = if i < monomer_sources.len() {
            monomer_sources[i].clone()
        } else if method == "classic" {
            if piece_types[i] == "flank" { "classic".to_string() } else { "anchor_graph".to_string() }
        } else {
            "-".to_string()
        };
        MonomerOutput {
            sequence: seq,
            piece_type: piece_types[i].to_string(),
            source,
            ed_tmpl: ed_tmpls[i],
            ed_prev: ed_prevs[i],
            ed_next: ed_nexts[i],
        }
    }).collect();

    OutputRecord {
        header: id.to_string(),
        monomers,
        cut_sequence,
        was_reversed,
        period,
        array_len,
        autocorr_period,
        autocorr_value,
        autocorr_excess: autocorr_value.map(|v| v - 0.25), // excess over uniform random
        method: if method == "autocorr" {
            autocorr_params.method_label(method)
        } else {
            method.to_string()
        },
        n_monomers,
        ed_per_bp,
        cv,
        mean_ed_tmpl,
        mean_ed_prev,
        mean_ed_next,
        consensus_seq,
        iupac_str,
        quality_str,
        recursive_result,
        family_id,
        phase_source,
        template_score,
        phase_expert: expert.to_string(),
        homogeneity: homogeneity_out,
        structure: structure_out,
    }
}

/// Representative leaf of one array for automatic templates: the medoid (least
/// total edit distance) of up to 20 evenly sampled leaves whose length is
/// within 20% of the median leaf length. A real leaf is used rather than the
/// positional consensus, which degrades after the first indel.
fn template_candidate(rec: &OutputRecord) -> Option<TemplateCandidate> {
    let leaves: Vec<&str> = rec.recursive_result.base_monomers.iter().map(|m| m.sequence.as_str()).collect();
    medoid_leaf(&leaves).map(|(seq, support)| TemplateCandidate { array_id: rec.header.clone(), seq, support })
}

/// Medoid (least total edit distance) of up to 20 evenly sampled leaves within
/// 20% of the median leaf length, and the number of such leaves.
fn medoid_leaf(leaves: &[&str]) -> Option<(String, usize)> {
    if leaves.len() < 3 {
        return None;
    }
    let mut lens: Vec<usize> = leaves.iter().map(|m| m.len()).collect();
    lens.sort_unstable();
    let med = lens[lens.len() / 2];
    if med > MAX_ED_LEN.load(Ordering::Relaxed) {
        return None;
    }
    let near: Vec<&str> = leaves
        .iter()
        .copied()
        .filter(|s| s.len() * 5 >= med * 4 && s.len() * 5 <= med * 6)
        .collect();
    if near.len() < 3 {
        return None;
    }
    let step = (near.len() / 20).max(1);
    let sample: Vec<&str> = near.iter().step_by(step).take(20).copied().collect();
    let mut best = 0usize;
    let mut best_sum = usize::MAX;
    for (i, a) in sample.iter().enumerate() {
        let sum: usize = sample
            .iter()
            .map(|b| edit_distance(a, b).unwrap_or(a.len().max(b.len())))
            .sum();
        if sum < best_sum {
            best_sum = sum;
            best = i;
        }
    }
    Some((sample[best].to_string(), near.len()))
}

/// Homogeneity of an array: the fraction of its 11-mers found in its own
/// medoid leaf. Arrays of near-identical monomers score high (CEN178 reads,
/// most satellites); heterogeneous HORs of diverged monomers score low.
fn homogeneity(array: &str, medoid: &str) -> f64 {
    match arraysplitter_rs::PhaseTemplate::new("self", medoid, "") {
        Ok(t) => t.best_strand_score(array.as_bytes()),
        Err(_) => 0.0,
    }
}

/// Phase sync pass 1: decompose every array with its own anchor, keep one
/// candidate unit per array and the decomposition itself (indexed by record
/// position) so pass 2 does not recompute it. Returns (candidates, cache,
/// arrays read).
fn collect_template_candidates(
    input_path: &str,
    lpt_entries: Vec<OrderedFastaEntry>,
    num_workers: usize,
    cuts: &Option<Vec<String>>,
    depth: usize,
    method: &str,
    max_period: usize,
    params: &AutocorrParams,
    model: PhaseModel,
    min_period: usize,
    route_homogeneity: f64,
    family_variants: usize,
) -> (Vec<TemplateCandidate>, Vec<MsaCandidate>, Vec<Option<OwnDecomp>>, usize) {
    let (input_tx, input_rx) = mpsc::sync_channel::<Option<(usize, InputRecord)>>(num_workers * 2);
    type Pass1 = (usize, Option<TemplateCandidate>, Option<MsaCandidate>, Option<OwnDecomp>);
    let (cand_tx, cand_rx) = mpsc::sync_channel::<Option<Pass1>>(num_workers * 2);
    let total_count = Arc::new(AtomicUsize::new(0));
    let total_bp = Arc::new(AtomicU64::new(0));

    let reader_total = Arc::clone(&total_count);
    let path = input_path.to_string();
    let reader = thread::spawn(move || {
        reader_thread_lpt(path, lpt_entries, input_tx, num_workers, reader_total, total_bp);
    });

    let input_rx = Arc::new(std::sync::Mutex::new(input_rx));
    let mut workers = Vec::new();
    for _ in 0..num_workers {
        let rx = Arc::clone(&input_rx);
        let tx = cand_tx.clone();
        let cuts = cuts.clone();
        let method = method.to_string();
        let params = *params;
        workers.push(thread::spawn(move || loop {
            let record = {
                let rx = rx.lock().unwrap();
                rx.recv()
            };
            match record {
                Ok(Some((_rank, input))) => {
                    let upper = input.sequence.to_uppercase();
                    let reversed = !is_canonical_orientation(&upper);
                    let working = if reversed { get_revcomp(&upper) } else { upper };
                    let own = own_decompose(&working, &cuts, depth, false, &method, max_period, &params);
                    let mut cache = OwnDecomp::capture(&own, &working, reversed);
                    let rec = process_array(
                        &input.id, &input.sequence, &cuts, depth, false, &method, max_period, &params, None,
                        cache.as_ref(), true,
                    );
                    // Router inputs, as process_array computes them in pass 2.
                    let leaf_period = rec.recursive_result.median_period;
                    let leaf_het = rec.recursive_result.base_monomers.iter().any(|m| m.source == "constellation_anchor");
                    let long = leaf_period >= min_period && own.2 < input.sequence.len();
                    let medoid = if long { template_candidate(&rec) } else { None };
                    let homog = medoid.as_ref().map(|m| homogeneity(&working, &m.seq));
                    let het = own.6 == Some(LevelRegime::HeterogeneousConstellation)
                        || leaf_het
                        || homog.map_or(false, |h| h < route_homogeneity);
                    // Unit for family building: the medoid leaf for the k-mer
                    // expert, the star-MSA consensus for the msa expert.
                    let use_consensus = model == PhaseModel::Msa || (model == PhaseModel::Router && het);
                    let leaves: Vec<&str> = rec.recursive_result.base_monomers.iter().map(|m| m.sequence.as_str()).collect();
                    let consensus = if long && use_consensus { star_consensus(&leaves) } else { None };
                    // Homogeneous arrays feed the k-mer family builder (their
                    // medoid), heterogeneous ones the msa builder (consensus).
                    let msa = if long && use_consensus {
                        consensus.clone().map(|c| MsaCandidate {
                            array_id: input.id.clone(),
                            consensus: c,
                            support: leaves.len(),
                            centers: if family_variants > 0 { monomer_centers(&leaves, family_variants) } else { Vec::new() },
                        })
                    } else {
                        None
                    };
                    if let Some(c) = cache.as_mut() {
                        // Same value own_leaf_period gives: process_array ran the same
                        // classification and recursive descent on these pieces.
                        c.leaf_period = leaf_period;
                        c.leaf_heterogeneous = leaf_het;
                        c.consensus = consensus;
                        c.homogeneity = homog;
                        // Cache `own_leaf_cuts` directly from `own.0` + `rec.recursive_result.base_monomers`
                        // so pass 2 never reruns recursive descent on `template_gap` / `spacer` arrays.
                        let mut starts = Vec::with_capacity(own.0.len());
                        let mut acc = 0usize;
                        for p_seq in &own.0 {
                            starts.push(acc);
                            acc += p_seq.len();
                        }
                        let mut lcuts: Vec<u32> = starts.iter().map(|&x| x as u32).collect();
                        lcuts.push(acc as u32);
                        let mut cursor: rustc_hash::FxHashMap<usize, usize> = rustc_hash::FxHashMap::default();
                        for bm in &rec.recursive_result.base_monomers {
                            let cur = cursor.entry(bm.hor_idx).or_insert(starts[bm.hor_idx]);
                            lcuts.push(*cur as u32);
                            *cur += bm.sequence.len();
                        }
                        lcuts.sort_unstable();
                        lcuts.dedup();
                        c.leaf_cuts = Some(lcuts);
                    }
                    let kmer_cand = if long && !use_consensus { medoid } else { None };
                    tx.send(Some((input.index, kmer_cand, msa, cache))).expect("Failed to send candidate");
                }
                Ok(None) | Err(_) => {
                    tx.send(None).expect("Failed to send termination");
                    break;
                }
            }
        }));
    }
    drop(cand_tx);

    let mut candidates = Vec::new();
    let mut msa_candidates = Vec::new();
    let mut cache: Vec<Option<OwnDecomp>> = Vec::new();
    let mut seen = 0usize;
    let mut finished = 0usize;
    while finished < num_workers {
        match cand_rx.recv() {
            Ok(Some((index, c, msa, own))) => {
                if let Some(m) = msa {
                    msa_candidates.push(m);
                }
                seen += 1;
                if cache.len() <= index {
                    cache.resize_with(index + 1, || None);
                }
                cache[index] = own;
                if seen % 100 == 0 {
                    eprint!("\r{} - arraysplitter - INFO - Phase sync pass 1: {} arrays", timestamp(), seen);
                }
                if let Some(c) = c {
                    candidates.push(c);
                }
            }
            Ok(None) => finished += 1,
            Err(_) => break,
        }
    }
    eprint!("\r{:120}\r", "");
    reader.join().expect("Reader thread panicked");
    for w in workers {
        w.join().expect("Worker thread panicked");
    }
    (candidates, msa_candidates, cache, seen)
}

/// Write templates as 2-line FASTA (`>id description` / sequence).
fn write_templates_fasta(path: &str, set: &TemplateSet) -> std::io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    for t in &set.templates {
        writeln!(w, ">{} {}", t.id, t.description)?;
        writeln!(w, "{}", t.seq)?;
        for (k, v) in t.variants.iter().enumerate() {
            writeln!(w, ">{}/v{} variant_of={}", t.id, k + 1, t.id)?;
            writeln!(w, "{}", v)?;
        }
    }
    w.flush()
}

/// Pre-indexed FASTA entry carrying both its canonical `natural_cmp` output rank
/// and its byte span for Longest-Processing-Time-First (LPT) worker dispatch.
#[derive(Clone)]
struct OrderedFastaEntry {
    orig_index: usize,
    natural_rank: usize,
    id: String,
    byte_offset: u64,
    byte_len: u64,
}

/// Index non-empty FASTA records, assign `natural_rank` in `natural_cmp` order,
/// and return them sorted descending by `byte_len` (LPT scheduling) so megabase
/// arrays start immediately across all worker cores without tail stragglers.
fn scan_fasta_lpt_order(input_path: &str) -> (Vec<OrderedFastaEntry>, bool) {
    let file = File::open(input_path).expect("Failed to open input file");
    let mut reader = BufReader::new(file);
    let mut line = String::new();
    let mut pos: u64 = 0;

    let mut entries: Vec<OrderedFastaEntry> = Vec::new();
    let mut current_id = String::new();
    let mut current_offset: u64 = 0;
    let mut has_seq = false;
    let mut orig_index: usize = 0;

    loop {
        line.clear();
        let line_start = pos;
        let bytes_read = reader.read_line(&mut line).expect("Failed to read line");
        if bytes_read == 0 {
            break;
        }
        pos += bytes_read as u64;
        let trimmed = line.trim();
        if trimmed.starts_with('>') {
            if !current_id.is_empty() && has_seq {
                entries.push(OrderedFastaEntry {
                    orig_index,
                    natural_rank: 0,
                    id: current_id,
                    byte_offset: current_offset,
                    byte_len: line_start.saturating_sub(current_offset),
                });
                orig_index += 1;
            }
            let header = &trimmed[1..];
            let parts: Vec<&str> = header.splitn(2, |c| c == ' ' || c == '\t').collect();
            current_id = parts[0].to_string();
            current_offset = line_start;
            has_seq = false;
        } else if !trimmed.is_empty() {
            has_seq = true;
        }
    }
    if !current_id.is_empty() && has_seq {
        entries.push(OrderedFastaEntry {
            orig_index,
            natural_rank: 0,
            id: current_id,
            byte_offset: current_offset,
            byte_len: pos.saturating_sub(current_offset),
        });
    }

    entries.sort_by(|a, b| {
        natural_cmp(&a.id, &b.id).then_with(|| a.orig_index.cmp(&b.orig_index))
    });
    let has_ambig = entries.windows(2).any(|w| {
        natural_cmp(&w[0].id, &w[1].id) == std::cmp::Ordering::Equal
    });
    for (rank, e) in entries.iter_mut().enumerate() {
        e.natural_rank = rank;
    }

    entries.sort_by(|a, b| {
        b.byte_len.cmp(&a.byte_len).then_with(|| a.orig_index.cmp(&b.orig_index))
    });
    (entries, has_ambig)
}

/// LPT reader thread: dispatches pre-indexed FASTA records longest-first so all
/// worker threads stay saturated from start to finish.
fn reader_thread_lpt(
    input_path: String,
    entries: Vec<OrderedFastaEntry>,
    tx: SyncSender<Option<(usize, InputRecord)>>,
    num_workers: usize,
    total_count: Arc<AtomicUsize>,
    total_bp: Arc<AtomicU64>,
) {
    let mut reader = BufReader::new(File::open(&input_path).expect("Failed to open input file"));
    total_count.store(entries.len(), Ordering::SeqCst);
    let mut bp: u64 = 0;
    let mut line = String::new();

    for entry in entries {
        reader
            .seek(SeekFrom::Start(entry.byte_offset))
            .expect("Failed to seek input file");
        line.clear();
        reader.read_line(&mut line).expect("Failed to read header line");
        let mut seq = String::with_capacity(entry.byte_len as usize);
        loop {
            line.clear();
            let n = reader.read_line(&mut line).expect("Failed to read sequence line");
            if n == 0 {
                break;
            }
            let trimmed = line.trim();
            if trimmed.starts_with('>') {
                break;
            }
            if !trimmed.is_empty() {
                seq.push_str(trimmed);
            }
        }
        bp += seq.len() as u64;
        tx.send(Some((
            entry.natural_rank,
            InputRecord {
                index: entry.orig_index,
                id: entry.id,
                sequence: seq,
            },
        )))
        .expect("Failed to send LPT record");
    }

    total_bp.store(bp, Ordering::SeqCst);
    for _ in 0..num_workers {
        tx.send(None).expect("Failed to send termination");
    }
}

/// Per-array statistics for --stats output
struct ArrayStats {
    id: String,
    n_monomers: usize,
    lengths: Vec<usize>,
    eds: Vec<usize>,
}

/// Calculate robust CV (MAD/median)
fn robust_cv(vals: &[usize]) -> f64 {
    if vals.len() < 3 {
        return f64::INFINITY;
    }
    let mut sorted: Vec<usize> = vals.to_vec();
    sorted.sort();
    let median = sorted[sorted.len() / 2];
    if median == 0 {
        return f64::INFINITY;
    }
    let mut deviations: Vec<usize> = sorted.iter()
        .map(|&v| if v > median { v - median } else { median - v })
        .collect();
    deviations.sort();
    let mad = deviations[deviations.len() / 2];
    mad as f64 / median as f64
}

/// Natural sort: compares strings treating embedded integer chunks numerically.
/// Mirrors `sort -V` (chr2 < chr10 < chr11 < chrX).
fn natural_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let mut ai = a.chars().peekable();
    let mut bi = b.chars().peekable();
    loop {
        match (ai.peek(), bi.peek()) {
            (None, None) => return Ordering::Equal,
            (None, _)    => return Ordering::Less,
            (_, None)    => return Ordering::Greater,
            (Some(&ca), Some(&cb)) => {
                if ca.is_ascii_digit() && cb.is_ascii_digit() {
                    let mut na: u64 = 0;
                    while let Some(&c) = ai.peek() {
                        if !c.is_ascii_digit() { break; }
                        na = na.saturating_mul(10).saturating_add((c as u64) - ('0' as u64));
                        ai.next();
                    }
                    let mut nb: u64 = 0;
                    while let Some(&c) = bi.peek() {
                        if !c.is_ascii_digit() { break; }
                        nb = nb.saturating_mul(10).saturating_add((c as u64) - ('0' as u64));
                        bi.next();
                    }
                    match na.cmp(&nb) {
                        Ordering::Equal => continue,
                        other => return other,
                    }
                } else {
                    match ca.cmp(&cb) {
                        Ordering::Equal => { ai.next(); bi.next(); }
                        other => return other,
                    }
                }
            }
        }
    }
}

/// Sort TSV file by chromosome and position (column 1 only)
/// Header is preserved at top
fn sort_tsv_file(path: &str) {
    let f = match File::open(path) {
        Ok(f) => f,
        Err(e) => { eprintln!("Warning: cannot open {} for sort: {}", path, e); return; }
    };
    let reader = BufReader::new(f);
    let mut lines = reader.lines();
    let header = match lines.next() {
        Some(Ok(h)) => h,
        _ => return,
    };
    let mut entries: Vec<(String, String)> = Vec::new();
    for line in lines {
        match line {
            Ok(l) => {
                if !l.is_empty() {
                    let key = l.split('\t').next().unwrap_or("").to_string();
                    entries.push((key, l));
                }
            }
            Err(e) => { eprintln!("Warning: read error on {}: {}", path, e); return; }
        }
    }

    entries.sort_by(|a, b| {
        match natural_cmp(&a.0, &b.0) {
            std::cmp::Ordering::Equal => a.1.cmp(&b.1),
            other => other,
        }
    });

    let tmp = format!("{}.sorted", path);
    {
        let out = match File::create(&tmp) {
            Ok(f) => f,
            Err(e) => { eprintln!("Warning: cannot create {}: {}", tmp, e); return; }
        };
        let mut w = BufWriter::new(out);
        if writeln!(w, "{}", header).is_err() {
            eprintln!("Warning: write error on {}", tmp);
            return;
        }
        for (_, line) in &entries {
            if writeln!(w, "{}", line).is_err() {
                eprintln!("Warning: write error on {}", tmp);
                return;
            }
        }
    }
    if let Err(e) = std::fs::rename(&tmp, path) {
        eprintln!("Warning: rename {} -> {} failed: {}", tmp, path, e);
    }
}

/// Sort a 2-lines-per-record file (`.decomposed.fasta`, `.lengths`) by the first line.
///
/// Each record is exactly 2 lines: a header line (starts with `>`) and a payload line
/// (space-joined sequence or lengths). The file is sorted in-place by header using
/// natural (version-aware) ordering — matches the chr2 < chr10 convention used by
/// `sort_tsv_file` so all 5 output files share one sort order.
fn sort_paired_lines_file(path: &str) {
    let f = match File::open(path) {
        Ok(f) => f,
        Err(e) => { eprintln!("Warning: cannot open {} for sort: {}", path, e); return; }
    };
    let reader = BufReader::new(f);
    let mut pairs: Vec<(String, String)> = Vec::new();
    let mut current_header: Option<String> = None;
    for line in reader.lines() {
        let line = match line {
            Ok(l) => l,
            Err(e) => { eprintln!("Warning: read error on {}: {}", path, e); return; }
        };
        match current_header.take() {
            None => current_header = Some(line),
            Some(h) => pairs.push((h, line)),
        }
    }
    if current_header.is_some() {
        eprintln!("Warning: {} has odd line count; skipping sort to avoid data loss", path);
        return;
    }

    pairs.sort_by(|a, b| natural_cmp(&a.0, &b.0));

    let tmp = format!("{}.sorted", path);
    {
        let out = match File::create(&tmp) {
            Ok(f) => f,
            Err(e) => { eprintln!("Warning: cannot create {}: {}", tmp, e); return; }
        };
        let mut w = BufWriter::new(out);
        for (h, p) in &pairs {
            if writeln!(w, "{}", h).is_err() || writeln!(w, "{}", p).is_err() {
                eprintln!("Warning: write error on {}", tmp);
                return;
            }
        }
    }
    if let Err(e) = std::fs::rename(&tmp, path) {
        eprintln!("Warning: rename {} -> {} failed: {}", tmp, path, e);
    }
}

fn hor_type_priority(t: &str) -> u8 {
    match t {
        "pred_array" => 0,
        "flank" => 1,
        "monomer" => 2,
        "sub_hor" => 3,
        "array" => 4,
        "consensus" => 5,
        _ => 6,
    }
}

struct HorSortKey {
    array_id: String,
    priority: u8,
    level: u64,
    idx: u64,
    line: String,
}

/// Sort hors.tsv with type priority AND level awareness.
/// Within each array_id, rows are grouped by type-priority first, then by level
/// (only meaningful for sub_hor rows; everything else is at level=1), then idx.
///
/// Order: pred_array -> flank -> monomer -> sub_hor (level 2, 3, ...) -> array -> consensus.
/// `level` is at column 17 in the new schema, `parent_idx` at column 18.
fn sort_hors_tsv(path: &str) {
    let f = match File::open(path) {
        Ok(f) => f,
        Err(e) => { eprintln!("Warning: cannot open {} for sort: {}", path, e); return; }
    };
    let reader = BufReader::new(f);
    let mut lines = reader.lines();
    let header = match lines.next() {
        Some(Ok(h)) => h,
        _ => return,
    };
    let mut entries: Vec<HorSortKey> = Vec::new();
    for line in lines {
        match line {
            Ok(l) => {
                if !l.is_empty() {
                    let cols: Vec<&str> = l.split('\t').collect();
                    let array_id = cols.first().unwrap_or(&"").to_string();
                    let piece_type = cols.get(1).unwrap_or(&"");
                    let priority = hor_type_priority(piece_type);
                    let idx = cols.get(2).and_then(|s| s.parse::<u64>().ok()).unwrap_or(0);
                    let level = cols.get(16).and_then(|s| {
                        if s.is_empty() { None } else { s.parse::<u64>().ok() }
                    }).unwrap_or(1);
                    entries.push(HorSortKey {
                        array_id,
                        priority,
                        level,
                        idx,
                        line: l,
                    });
                }
            }
            Err(e) => { eprintln!("Warning: read error on {}: {}", path, e); return; }
        }
    }

    entries.sort_by(|a, b| {
        match natural_cmp(&a.array_id, &b.array_id) {
            std::cmp::Ordering::Equal => {},
            other => return other,
        }
        match a.priority.cmp(&b.priority) {
            std::cmp::Ordering::Equal => {},
            other => return other,
        }
        match a.level.cmp(&b.level) {
            std::cmp::Ordering::Equal => {},
            other => return other,
        }
        match a.idx.cmp(&b.idx) {
            std::cmp::Ordering::Equal => {},
            other => return other,
        }
        a.line.cmp(&b.line)
    });

    let tmp = format!("{}.sorted", path);
    {
        let out = match File::create(&tmp) {
            Ok(f) => f,
            Err(e) => { eprintln!("Warning: cannot create {}: {}", tmp, e); return; }
        };
        let mut w = BufWriter::new(out);
        if writeln!(w, "{}", header).is_err() {
            eprintln!("Warning: write error on {}", tmp);
            return;
        }
        for entry in &entries {
            if writeln!(w, "{}", entry.line).is_err() {
                eprintln!("Warning: write error on {}", tmp);
                return;
            }
        }
    }
    if let Err(e) = std::fs::rename(&tmp, path) {
        eprintln!("Warning: rename {} -> {} failed: {}", tmp, path, e);
    }
}

fn monomer_type_priority(t: &str) -> u8 {
    match t {
        "pred_array" => 0,
        "flank" => 1,
        "monomer" | "base_monomer" => 2,
        "array" => 3,
        "consensus" => 4,
        _ => 5,
    }
}

struct MonomerSortKey {
    array_id: String,
    priority: u8,
    idx: u64,
    line: String,
}

/// Sort TSV file with type priority (for monomers files)
/// Order: pred_array -> flank -> monomer/base_monomer (by idx) -> array -> consensus
/// Sorted by: 1) array_id (genomic order), 2) type priority, 3) idx
fn sort_tsv_with_type_priority(path: &str) {
    let f = match File::open(path) {
        Ok(f) => f,
        Err(e) => { eprintln!("Warning: cannot open {} for sort: {}", path, e); return; }
    };
    let reader = BufReader::new(f);
    let mut lines = reader.lines();
    let header = match lines.next() {
        Some(Ok(h)) => h,
        _ => return,
    };
    let mut entries: Vec<MonomerSortKey> = Vec::new();
    for line in lines {
        match line {
            Ok(l) => {
                if !l.is_empty() {
                    let mut cols = l.split('\t');
                    let array_id = cols.next().unwrap_or("").to_string();
                    let piece_type = cols.next().unwrap_or("");
                    let priority = monomer_type_priority(piece_type);
                    let idx = cols.next().and_then(|s| s.parse::<u64>().ok()).unwrap_or(0);
                    entries.push(MonomerSortKey {
                        array_id,
                        priority,
                        idx,
                        line: l,
                    });
                }
            }
            Err(e) => { eprintln!("Warning: read error on {}: {}", path, e); return; }
        }
    }

    entries.sort_by(|a, b| {
        match natural_cmp(&a.array_id, &b.array_id) {
            std::cmp::Ordering::Equal => {},
            other => return other,
        }
        match a.priority.cmp(&b.priority) {
            std::cmp::Ordering::Equal => {},
            other => return other,
        }
        match a.idx.cmp(&b.idx) {
            std::cmp::Ordering::Equal => {},
            other => return other,
        }
        a.line.cmp(&b.line)
    });

    let tmp = format!("{}.sorted", path);
    {
        let out = match File::create(&tmp) {
            Ok(f) => f,
            Err(e) => { eprintln!("Warning: cannot create {}: {}", tmp, e); return; }
        };
        let mut w = BufWriter::new(out);
        if writeln!(w, "{}", header).is_err() {
            eprintln!("Warning: write error on {}", tmp);
            return;
        }
        for entry in &entries {
            if writeln!(w, "{}", entry.line).is_err() {
                eprintln!("Warning: write error on {}", tmp);
                return;
            }
        }
    }
    if let Err(e) = std::fs::rename(&tmp, path) {
        eprintln!("Warning: rename {} -> {} failed: {}", tmp, path, e);
    }
}

/// Writer thread: receives `(natural_rank, OutputRecord)` from LPT workers,
/// spools each array's formatted chunks to disk immediately (`O(1)` array RAM),
/// and reassembles canonical `natural_cmp` output order sequentially at the end.
fn writer_thread(
    rx: Receiver<Option<(usize, OutputRecord)>>,
    output_prefix: String,
    total_count: Arc<AtomicUsize>,
    num_workers: usize,
    collect_stats: bool,
    top_outliers: usize,
    templates_active: bool,
    needs_disk_sort: bool,
) {
    let output_file = format!("{}.decomposed.fasta", output_prefix);
    let hors_file = format!("{}.hors.tsv", output_prefix);
    let monomers_file = format!("{}.monomers.tsv", output_prefix);
    let lengths_file = format!("{}.lengths", output_prefix);
    let summary_file = format!("{}.summary.tsv", output_prefix);
    let spool_path = format!("{}._spool.{}.bin", output_prefix, std::process::id());

    let mut out_fasta = BufWriter::new(File::create(&output_file).expect("Failed to create output file"));
    let mut out_hors = BufWriter::new(File::create(&hors_file).expect("Failed to create HORs file"));
    let mut out_monomers = BufWriter::new(File::create(&monomers_file).expect("Failed to create monomers file"));
    let mut out_lengths = BufWriter::new(File::create(&lengths_file).expect("Failed to create lengths file"));
    let mut out_summary = BufWriter::new(File::create(&summary_file).expect("Failed to create summary file"));

    writeln!(out_hors, "array_id\ttype\tidx\tlength\tsource\ted_tmpl\ted_prev\ted_next\tperiod\tautocorr\tn_expected\ted_per_bp\tcv\tcut_sequence\torientation\tsequence\tlevel\tparent_idx").unwrap();
    writeln!(out_monomers, "array_id\ttype\tidx\tlength\tsource\ted_tmpl\ted_prev\ted_next\tperiod\tautocorr\tn_expected\ted_per_bp\tcv\tcut_sequence\torientation\tparent_idx\tsequence\tparent_level").unwrap();
    writeln!(out_summary, "array_id\tarray_length\torientation\tmethod\thor_period\thor_autocorr\thor_n_monomers\thor_mean_ed_tmpl\thor_mean_ed_prev\thor_cv\thor_consensus\thor_iupac\thor_quality\tmono_period\tmono_autocorr\tmono_n_monomers\tmono_mean_ed_tmpl\tmono_mean_ed_prev\tmono_cv\tmono_consensus\tmono_iupac\tmono_quality\tcut_sequence\tperiod_classes\tstatus\tfamily_id\tphase_source\ttemplate_score\tphase_expert\thomogeneity\tstructure").unwrap();

    let mut processed = 0;
    let mut finished_workers = 0;
    let mut total_monomers = 0;

    // Collect per-array stats if requested (only stats, not full results)
    let mut all_stats: Vec<(usize, ArrayStats)> = Vec::new();

    // Arrays per phase_source value (reported at the end when templates are used).
    let mut phase_counts: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    let mut expert_counts: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();

    let mut spool_w = BufWriter::with_capacity(
        256 * 1024,
        File::create(&spool_path).expect("Failed to create temporary spool file"),
    );
    let mut spool_pos: u64 = 0;
    let mut spans: Vec<Option<[(u64, u64); 5]>> = Vec::new();

    let mut fw: Vec<u8> = Vec::with_capacity(64 * 1024);
    let mut fw_hors: Vec<u8> = Vec::with_capacity(128 * 1024);
    let mut fw_monomers: Vec<u8> = Vec::with_capacity(128 * 1024);
    let mut fw_lengths: Vec<u8> = Vec::with_capacity(8 * 1024);
    let mut fw_summary: Vec<u8> = Vec::with_capacity(4 * 1024);

    let mut format_one = |rank: usize,
                          result: OutputRecord,
                          fw: &mut Vec<u8>,
                          fw_hors: &mut Vec<u8>,
                          fw_monomers: &mut Vec<u8>,
                          fw_lengths: &mut Vec<u8>,
                          fw_summary: &mut Vec<u8>| {
        processed += 1;

        // Progress output
        let total = total_count.load(Ordering::SeqCst);
        if total > 0 {
            eprint!(
                "\r{} - arraysplitter - INFO - Decomposing: {}/{} arrays ({:.1}%)",
                timestamp(),
                processed,
                total,
                (processed as f64 / total as f64) * 100.0
            );
        }

        total_monomers += result.monomers.len();

        let cut_seq = &result.cut_sequence;
        let orientation = if result.was_reversed { "rev" } else { "fwd" };

        let autocorr_str = result
            .autocorr_value
            .map(|v| format!("{:.4}", v))
            .unwrap_or_else(|| "-".to_string());
        let n_expected_str = if result.period > 0 {
            format!("{}", result.array_len / result.period)
        } else {
            "-".to_string()
        };

        // Emit hors.tsv rows in canonical `sort_hors_tsv` priority order:
        // 0: pred_array -> 1: flank -> 2: monomer -> 3: sub_hor (by level, idx) -> 4: array -> 5: consensus.
        let excess_str = result
            .autocorr_excess
            .map(|v| format!("{:.4}", v))
            .unwrap_or_else(|| "0".to_string());
        writeln!(
            fw_hors,
            "{}\tpred_array\t{}\t{}\t{}\t{}\tNA\tNA\t{}\t{}\t{}\tNA\t0\t-\t{}\t-\t1\t-1",
            result.header,
            n_expected_str,
            result.array_len,
            result.method,
            excess_str,
            result.autocorr_period.map(|p| p.to_string()).unwrap_or_else(|| "0".to_string()),
            autocorr_str,
            n_expected_str,
            orientation,
        )
        .unwrap();

        for pass_flanks in [true, false] {
            for (i, mono) in result.monomers.iter().enumerate() {
                let is_flank = mono.piece_type == "flank";
                if is_flank != pass_flanks {
                    continue;
                }
                let ed_tmpl_str = mono.ed_tmpl.map(|v| v.to_string()).unwrap_or_else(|| "NA".to_string());
                let ed_prev_str = mono.ed_prev.map(|v| v.to_string()).unwrap_or_else(|| "NA".to_string());
                let ed_next_str = mono.ed_next.map(|v| v.to_string()).unwrap_or_else(|| "NA".to_string());

                let mono_len = mono.sequence.len() as f64;
                let mono_ed_tmpl_per_bp_str = mono
                    .ed_tmpl
                    .map(|ed| if mono_len > 0.0 { format!("{:.4}", ed as f64 / mono_len) } else { "NA".to_string() })
                    .unwrap_or_else(|| "NA".to_string());
                let mono_ed_per_bp_str = mono
                    .ed_prev
                    .map(|ed| if mono_len > 0.0 { format!("{:.4}", ed as f64 / mono_len) } else { "NA".to_string() })
                    .unwrap_or_else(|| "NA".to_string());
                let size_dev = if result.period > 0 {
                    (mono_len - result.period as f64).abs() / result.period as f64
                } else {
                    0.0
                };

                writeln!(
                    fw_hors,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t1\t{}\t{:.4}\t{}\t{}\t{}\t1\t-1",
                    result.header,
                    mono.piece_type,
                    i,
                    mono.sequence.len(),
                    mono.source,
                    ed_tmpl_str,
                    ed_prev_str,
                    ed_next_str,
                    result.period,
                    mono_ed_tmpl_per_bp_str,
                    mono_ed_per_bp_str,
                    size_dev,
                    cut_seq,
                    orientation,
                    mono.sequence
                )
                .unwrap();
            }
        }

        if !result.recursive_result.intermediate_hors.is_empty() {
            let mut sub_hor_order: Vec<usize> = (0..result.recursive_result.intermediate_hors.len()).collect();
            sub_hor_order.sort_by_key(|&k| {
                let ih = &result.recursive_result.intermediate_hors[k];
                (ih.level, ih.idx_within_level)
            });
            for k in sub_hor_order {
                let ih = &result.recursive_result.intermediate_hors[k];
                writeln!(
                    fw_hors,
                    "{}\tsub_hor\t{}\t{}\t{}\tNA\tNA\tNA\t{}\t{:.4}\t{}\tNA\t0\t-\t{}\t{}\t{}\t{}",
                    result.header,
                    ih.idx_within_level,
                    ih.length,
                    ih.source,
                    ih.period,
                    ih.autocorr,
                    ih.n_children,
                    orientation,
                    ih.sequence,
                    ih.level,
                    ih.parent_idx,
                )
                .unwrap();
            }
        }

        let mean_ed_tmpl_str = result.mean_ed_tmpl.map(|v| format!("{:.1}", v)).unwrap_or_else(|| "NA".to_string());
        let mean_ed_prev_str = result.mean_ed_prev.map(|v| format!("{:.1}", v)).unwrap_or_else(|| "NA".to_string());
        let mean_ed_next_str = result.mean_ed_next.map(|v| format!("{:.1}", v)).unwrap_or_else(|| "NA".to_string());
        let ed_per_bp_str = result.ed_per_bp.map(|v| format!("{:.4}", v)).unwrap_or_else(|| "NA".to_string());

        writeln!(
            fw_hors,
            "{}\tarray\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t-\t1\t-1",
            result.header,
            result.n_monomers,
            result.array_len,
            result.method,
            mean_ed_tmpl_str,
            mean_ed_prev_str,
            mean_ed_next_str,
            result.period,
            autocorr_str,
            result.n_monomers,
            ed_per_bp_str,
            result.cv,
            cut_seq,
            orientation,
        )
        .unwrap();

        if !result.consensus_seq.is_empty() {
            let conserved = result.quality_str.chars().filter(|c| *c >= '8').count();
            let variable = result.quality_str.chars().filter(|c| *c < '8').count();
            let ambiguous = result
                .iupac_str
                .chars()
                .filter(|c| !matches!(c, 'A' | 'C' | 'G' | 'T'))
                .count();
            writeln!(
                fw_hors,
                "{}\tconsensus\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t1\t-1",
                result.header,
                result.n_monomers,
                result.consensus_seq.len(),
                result.quality_str,
                conserved,
                variable,
                ambiguous,
                result.period,
                autocorr_str,
                result.n_monomers,
                ed_per_bp_str,
                result.cv,
                result.iupac_str,
                orientation,
                result.consensus_seq,
            )
            .unwrap();
        }

        // Write pred_array line for monomers file (submonomer-level statistics)
        let rec = &result.recursive_result;
        if !rec.base_monomers.is_empty() {
            let ed_per_bp_values: Vec<f64> = rec.base_monomers.iter().map(|m| m.ed_per_bp).collect();
            let mean_ed_per_bp = if !ed_per_bp_values.is_empty() {
                ed_per_bp_values.iter().sum::<f64>() / ed_per_bp_values.len() as f64
            } else {
                0.0
            };

            let cv_values: Vec<f64> = rec.base_monomers.iter().map(|m| m.cv).collect();
            let mean_cv = if !cv_values.is_empty() {
                cv_values.iter().sum::<f64>() / cv_values.len() as f64
            } else {
                0.0
            };

            writeln!(
                fw_monomers,
                "{}\tpred_array\t{}\t{}\trecursive\tNA\tNA\tNA\t{}\t{:.4}\t{}\t{:.4}\t{:.4}\t-\t{}\t-\t-\t-",
                result.header,
                rec.n_expected,
                result.array_len,
                rec.median_period,
                rec.mean_autocorr,
                rec.n_expected,
                mean_ed_per_bp,
                mean_cv,
                orientation,
            )
            .unwrap();
        }

        for base_mono in &rec.base_monomers {
            let ed_tmpl_str = base_mono.ed_tmpl.map(|v| v.to_string()).unwrap_or_else(|| "NA".to_string());
            let ed_prev_str = base_mono.ed_prev.map(|v| v.to_string()).unwrap_or_else(|| "NA".to_string());
            let ed_next_str = base_mono.ed_next.map(|v| v.to_string()).unwrap_or_else(|| "NA".to_string());

            let mono_type = if rec.base_monomers.len() == 1 && base_mono.source == "base" {
                "monomer"
            } else {
                "base_monomer"
            };

            let ed_per_bp_str = if base_mono.ed_tmpl.is_some() {
                format!("{:.4}", base_mono.ed_per_bp)
            } else {
                "NA".to_string()
            };

            writeln!(
                fw_monomers,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t1\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}",
                result.header,
                mono_type,
                base_mono.global_idx,
                base_mono.sequence.len(),
                base_mono.source,
                ed_tmpl_str,
                ed_prev_str,
                ed_next_str,
                base_mono.period,
                base_mono.autocorr,
                ed_per_bp_str,
                base_mono.cv,
                cut_seq,
                orientation,
                base_mono.deepest_hor_idx,
                base_mono.sequence,
                base_mono.deepest_hor_level
            )
            .unwrap();
        }

        {
            let mono_mean_ed_tmpl: Option<f64> = {
                let values: Vec<f64> = rec.base_monomers.iter().filter_map(|m| m.ed_tmpl.map(|v| v as f64)).collect();
                if !values.is_empty() {
                    Some(values.iter().sum::<f64>() / values.len() as f64)
                } else {
                    None
                }
            };
            let mono_mean_ed_prev: Option<f64> = {
                let values: Vec<f64> = rec.base_monomers.iter().filter_map(|m| m.ed_prev.map(|v| v as f64)).collect();
                if !values.is_empty() {
                    Some(values.iter().sum::<f64>() / values.len() as f64)
                } else {
                    None
                }
            };
            let mono_cv: f64 = {
                let values: Vec<f64> = rec.base_monomers.iter().map(|m| m.cv).collect();
                if !values.is_empty() {
                    values.iter().sum::<f64>() / values.len() as f64
                } else {
                    0.0
                }
            };

            let hor_mean_ed_tmpl_str = result.mean_ed_tmpl.map(|v| format!("{:.2}", v)).unwrap_or_else(|| "NA".to_string());
            let hor_mean_ed_prev_str = result.mean_ed_prev.map(|v| format!("{:.2}", v)).unwrap_or_else(|| "NA".to_string());
            let mono_mean_ed_tmpl_str = mono_mean_ed_tmpl.map(|v| format!("{:.2}", v)).unwrap_or_else(|| "NA".to_string());
            let mono_mean_ed_prev_str = mono_mean_ed_prev.map(|v| format!("{:.2}", v)).unwrap_or_else(|| "NA".to_string());

            let hor_consensus = if result.consensus_seq.is_empty() { "-".to_string() } else { result.consensus_seq.clone() };
            let hor_iupac = if result.iupac_str.is_empty() { "-".to_string() } else { result.iupac_str.clone() };
            let hor_quality = if result.quality_str.is_empty() { "-".to_string() } else { result.quality_str.clone() };
            let mono_consensus = if rec.consensus_seq.is_empty() { "-".to_string() } else { rec.consensus_seq.clone() };
            let mono_iupac = if rec.iupac_str.is_empty() { "-".to_string() } else { rec.iupac_str.clone() };
            let mono_quality = if rec.quality_str.is_empty() { "-".to_string() } else { rec.quality_str.clone() };

            let status = if result.period >= result.array_len { "no_period" } else { "ok" };
            let template_score_str = result.template_score.map(|v| format!("{:.4}", v)).unwrap_or_else(|| "-".to_string());
            *phase_counts.entry(result.phase_source.clone()).or_insert(0) += 1;
            *expert_counts.entry(result.phase_expert.clone()).or_insert(0) += 1;

            writeln!(
                fw_summary,
                "{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                result.header,
                result.array_len,
                orientation,
                result.method,
                result.period,
                result.autocorr_value.unwrap_or(0.0),
                result.n_monomers,
                hor_mean_ed_tmpl_str,
                hor_mean_ed_prev_str,
                result.cv,
                hor_consensus,
                hor_iupac,
                hor_quality,
                rec.median_period,
                rec.mean_autocorr,
                rec.n_expected,
                mono_mean_ed_tmpl_str,
                mono_mean_ed_prev_str,
                mono_cv,
                mono_consensus,
                mono_iupac,
                mono_quality,
                cut_seq,
                rec.period_classes,
                status,
                result.family_id,
                result.phase_source,
                template_score_str,
                result.phase_expert,
                result.homogeneity.map(|v| format!("{:.4}", v)).unwrap_or_else(|| "-".to_string()),
                result.structure,
            )
            .unwrap();
        }

        let mut header_info = format!(
            "{} cut={} orientation={} n_monomers={} period={} method={}",
            result.header, cut_seq, orientation, result.n_monomers, result.period, result.method
        );
        if templates_active {
            header_info.push_str(&format!(
                " family={} phase={} expert={}",
                result.family_id, result.phase_source, result.phase_expert
            ));
            if result.structure != "-" {
                header_info.push_str(&format!(" structure={}", result.structure));
            }
        }
        writeln!(fw, ">{}", header_info).unwrap();
        let seqs: Vec<&str> = result.monomers.iter().map(|m| m.sequence.as_str()).collect();
        writeln!(fw, "{}", seqs.join(" ")).unwrap();

        writeln!(fw_lengths, ">{}", header_info).unwrap();
        let lengths: Vec<String> = result.monomers.iter().map(|m| m.sequence.len().to_string()).collect();
        writeln!(fw_lengths, "{}", lengths.join(" ")).unwrap();

        if collect_stats {
            let mut array_lengths: Vec<usize> = Vec::new();
            let mut array_eds: Vec<usize> = Vec::new();
            for mono in &result.monomers {
                if mono.piece_type == "monomer" {
                    array_lengths.push(mono.sequence.len());
                    if let Some(ed) = mono.ed_prev {
                        array_eds.push(ed);
                    }
                }
            }

            if !array_lengths.is_empty() {
                all_stats.push((
                    rank,
                    ArrayStats {
                        id: result.header.clone(),
                        n_monomers: array_lengths.len(),
                        lengths: array_lengths,
                        eds: array_eds,
                    },
                ));
            }
        }
    };

    loop {
        match rx.recv() {
            Ok(Some((rank, result))) => {
                fw.clear();
                fw_hors.clear();
                fw_monomers.clear();
                fw_lengths.clear();
                fw_summary.clear();
                format_one(
                    rank,
                    result,
                    &mut fw,
                    &mut fw_hors,
                    &mut fw_monomers,
                    &mut fw_lengths,
                    &mut fw_summary,
                );
                let mut rec_spans = [(0u64, 0u64); 5];
                for (si, buf) in [&fw, &fw_hors, &fw_monomers, &fw_lengths, &fw_summary]
                    .into_iter()
                    .enumerate()
                {
                    let len = buf.len() as u64;
                    if len > 0 {
                        spool_w.write_all(buf).expect("Failed to write spool chunk");
                    }
                    rec_spans[si] = (spool_pos, len);
                    spool_pos += len;
                }
                if spans.len() <= rank {
                    spans.resize(rank + 1, None);
                }
                spans[rank] = Some(rec_spans);
            }
            Ok(None) => {
                finished_workers += 1;
                if finished_workers >= num_workers {
                    break;
                }
            }
            Err(_) => break,
        }
    }

    drop(fw);
    drop(fw_hors);
    drop(fw_monomers);
    drop(fw_lengths);
    drop(fw_summary);
    drop(spool_w);

    // Reassemble all 5 output files sequentially in `natural_cmp` rank order
    {
        let mut spool_r = File::open(&spool_path).expect("Failed to reopen spool file");
        let mut copy_buf = vec![0u8; 65536];
        let copy_span = |r: &mut File, w: &mut BufWriter<File>, off: u64, len: u64, buf: &mut [u8]| {
            if len == 0 {
                return;
            }
            r.seek(SeekFrom::Start(off)).expect("Failed to seek spool file");
            let mut rem = len as usize;
            while rem > 0 {
                let take = rem.min(buf.len());
                r.read_exact(&mut buf[..take]).expect("Failed to read spool chunk");
                w.write_all(&buf[..take]).expect("Failed to write output chunk");
                rem -= take;
            }
        };
        for sp_opt in &spans {
            if let Some(sp) = sp_opt {
                copy_span(&mut spool_r, &mut out_fasta, sp[0].0, sp[0].1, &mut copy_buf);
                copy_span(&mut spool_r, &mut out_hors, sp[1].0, sp[1].1, &mut copy_buf);
                copy_span(&mut spool_r, &mut out_monomers, sp[2].0, sp[2].1, &mut copy_buf);
                copy_span(&mut spool_r, &mut out_lengths, sp[3].0, sp[3].1, &mut copy_buf);
                copy_span(&mut spool_r, &mut out_summary, sp[4].0, sp[4].1, &mut copy_buf);
            }
        }
    }
    let _ = std::fs::remove_file(&spool_path);

    // Flush all writers
    drop(out_fasta);
    drop(out_hors);
    drop(out_monomers);
    drop(out_lengths);
    drop(out_summary);

    let total = total_count.load(Ordering::SeqCst);
    // Clear the progress line and print final decomposition summary
    eprint!("\r{:120}\r", "");  // clear progress line
    log_info!("Decomposed: {}/{} arrays, {} monomers", processed, total, total_monomers);
    if templates_active {
        let parts: Vec<String> = phase_counts.iter().map(|(k, v)| format!("{} {}", v, k)).collect();
        log_info!("Phase: {}", parts.join(", "));
        let ex: Vec<String> = expert_counts.iter().map(|(k, v)| format!("{} {}", v, k)).collect();
        log_info!("Phase experts: {}", ex.join(", "));
        if let Some(n) = phase_counts.get("no_template_match") {
            eprintln!(
                "{} - arraysplitter - WARNING - {} of {} arrays matched no template and were cut at their own anchor (phase_source=no_template_match in summary.tsv)",
                timestamp(), n, processed
            );
        }
        if let Some(n) = phase_counts.get("no_template_of_period") {
            eprintln!(
                "{} - arraysplitter - WARNING - {} of {} arrays matched only templates of another period (not 0.8-1.25x their own leaf period) and were cut at their own anchor (phase_source=no_template_of_period)",
                timestamp(), n, processed
            );
        }
        if let Some(n) = phase_counts.get("template_no_cut") {
            eprintln!(
                "{} - arraysplitter - WARNING - {} arrays matched a template but no cut position was found; each is written as one flank (phase_source=template_no_cut)",
                timestamp(), n
            );
        }
    }

    if needs_disk_sort {
        log_info!("Sorting output by genomic position...");
        sort_hors_tsv(&hors_file);
        sort_tsv_with_type_priority(&monomers_file);
        sort_tsv_file(&summary_file);
        sort_paired_lines_file(&output_file);
        sort_paired_lines_file(&lengths_file);
    }

    log_info!("Output: {}.decomposed.fasta", output_prefix);
    log_info!("Output: {}.hors.tsv", output_prefix);
    log_info!("Output: {}.monomers.tsv", output_prefix);
    log_info!("Output: {}.summary.tsv", output_prefix);
    log_info!("Output: {}.lengths", output_prefix);

    // Output statistics if requested
    if collect_stats && !all_stats.is_empty() {
        log_info!("Statistics:");
        all_stats.sort_by_key(|(r, _)| *r);

        let mut stats_with_rcv: Vec<(String, usize, usize, f64, f64)> = all_stats.iter().map(|(_, s)| {
            let rcv = robust_cv(&s.lengths);
            let median_len = {
                let mut sorted = s.lengths.clone();
                sorted.sort();
                sorted[sorted.len() / 2]
            };
            let mean_ed = if s.eds.is_empty() {
                0.0
            } else {
                s.eds.iter().sum::<usize>() as f64 / s.eds.len() as f64
            };
            (s.id.clone(), s.n_monomers, median_len, rcv, mean_ed)
        }).collect();

        let excellent = stats_with_rcv.iter().filter(|s| s.3 <= 0.05).count();
        let moderate = stats_with_rcv.iter().filter(|s| s.3 > 0.05 && s.3 <= 0.20).count();
        let poor = stats_with_rcv.iter().filter(|s| s.3 > 0.20).count();
        let total_arrays = stats_with_rcv.len();

        eprintln!("Arrays: {}", total_arrays);
        eprintln!("\nQuality (Robust CV = MAD/median):");
        eprintln!("  Excellent (RCV ≤ 5%):  {:>4} ({:>2}%)", excellent, 100 * excellent / total_arrays);
        eprintln!("  Moderate  (5-20%):     {:>4} ({:>2}%)", moderate, 100 * moderate / total_arrays);
        eprintln!("  Poor      (> 20%):     {:>4} ({:>2}%)", poor, 100 * poor / total_arrays);

        stats_with_rcv.sort_by(|a, b| b.3.partial_cmp(&a.3).unwrap_or(std::cmp::Ordering::Equal));

        eprintln!("\nTop {} outliers (highest RCV):", top_outliers.min(stats_with_rcv.len()));
        eprintln!("{:<55} {:>5} {:>7} {:>7} {:>8}", "Array", "N", "Median", "RCV", "MeanED");
        for (id, n, median, rcv, mean_ed) in stats_with_rcv.iter().take(top_outliers) {
            eprintln!("{:<55} {:>5} {:>7} {:>7.3} {:>8.1}", id, n, median, rcv, mean_ed);
        }

        stats_with_rcv.sort_by(|a, b| a.3.partial_cmp(&b.3).unwrap_or(std::cmp::Ordering::Equal));
        eprintln!("\nTop {} best (lowest RCV):", top_outliers.min(stats_with_rcv.len()));
        eprintln!("{:<55} {:>5} {:>7} {:>7} {:>8}", "Array", "N", "Median", "RCV", "MeanED");
        for (id, n, median, rcv, mean_ed) in stats_with_rcv.iter().take(top_outliers) {
            eprintln!("{:<55} {:>5} {:>7} {:>7.3} {:>8.1}", id, n, median, rcv, mean_ed);
        }
    }
}

/// Format byte count as human-readable string (KB, MB, GB)
fn format_bp(bp: u64) -> String {
    if bp >= 1_000_000_000 {
        format!("{:.2} Gbp", bp as f64 / 1_000_000_000.0)
    } else if bp >= 1_000_000 {
        format!("{:.2} Mbp", bp as f64 / 1_000_000.0)
    } else if bp >= 1_000 {
        format!("{:.1} Kbp", bp as f64 / 1_000.0)
    } else {
        format!("{} bp", bp)
    }
}

fn main() {
    let start_time = Instant::now();
    let args = Args::parse();

    let version = env!("CARGO_PKG_VERSION");
    let num_workers = args.threads.unwrap_or_else(num_cpus::get);

    // Check input file
    if !Path::new(&args.input).exists() {
        eprintln!("Error: Input file '{}' not found", args.input);
        std::process::exit(1);
    }

    // Setup output prefix
    let mut output_prefix = args.output.clone();
    if output_prefix.ends_with(".fasta") {
        output_prefix = output_prefix[..output_prefix.len() - 6].to_string();
    } else if output_prefix.ends_with(".fa") {
        output_prefix = output_prefix[..output_prefix.len() - 3].to_string();
    }

    let predefined_cuts: Option<Vec<String>> = args.cuts.as_ref().map(|s| parse_cuts(s));

    // Validate method
    let method = args.method.clone();
    if !["autocorr", "classic", "both"].contains(&method.as_str()) {
        eprintln!("Error: --method must be 'autocorr', 'classic', or 'both'");
        std::process::exit(1);
    }

    // Set global MAX_ED_LEN from CLI
    MAX_ED_LEN.store(args.max_ed_len, Ordering::Relaxed);

    // Print configuration header
    log_info!("ArraySplitter v{}", version);
    log_info!("Input: {}", args.input);
    log_info!("Output prefix: {}", output_prefix);
    log_info!("Method: {}", method);
    log_info!("Threads: {}", num_workers);
    log_info!("Max ED length: {} bp", args.max_ed_len);
    if let Some(ref cuts) = predefined_cuts {
        log_info!("Predefined cuts: {:?}", cuts);
    }

    // Resource monitoring: track peak memory and CPU
    let peak_memory_kb = Arc::new(AtomicU64::new(0));
    let total_cpu_samples = Arc::new(AtomicU64::new(0));
    let total_cpu_sum = Arc::new(AtomicU64::new(0)); // sum of cpu_usage * 100 (fixed-point)
    let monitor_running = Arc::new(std::sync::atomic::AtomicBool::new(true));

    // Spawn memory/CPU monitor thread
    let peak_mem = Arc::clone(&peak_memory_kb);
    let cpu_samples = Arc::clone(&total_cpu_samples);
    let cpu_sum = Arc::clone(&total_cpu_sum);
    let monitor_flag = Arc::clone(&monitor_running);
    let monitor_handle = thread::spawn(move || {
        let mut sys = System::new();
        let pid = Pid::from_u32(std::process::id());

        // Initial refresh to set baseline for cpu_usage()
        // Only this process: refreshing every process on a busy many-core
        // host cost several cores of system time (2255 processes on aglab0).
        sys.refresh_process_specifics(pid, ProcessRefreshKind::new().with_memory().with_cpu());
        // Short baseline pause, responsive to early shutdown
        for _ in 0..4 {
            if !monitor_flag.load(Ordering::Relaxed) {
                return;
            }
            thread::sleep(std::time::Duration::from_millis(50));
        }

        while monitor_flag.load(Ordering::Relaxed) {
            sys.refresh_process_specifics(pid, ProcessRefreshKind::new().with_memory().with_cpu());

            if let Some(process) = sys.process(pid) {
                let mem_kb = process.memory() / 1024;
                let current_peak = peak_mem.load(Ordering::Relaxed);
                if mem_kb > current_peak {
                    peak_mem.store(mem_kb, Ordering::Relaxed);
                }

                // Track CPU usage (as percentage * 100 for precision)
                let cpu = process.cpu_usage();
                if cpu > 0.0 {
                    cpu_sum.fetch_add((cpu * 100.0) as u64, Ordering::Relaxed);
                    cpu_samples.fetch_add(1, Ordering::Relaxed);
                }
            }

            // Sleep in small increments for immediate response on shutdown
            for _ in 0..10 {
                if !monitor_flag.load(Ordering::Relaxed) {
                    break;
                }
                thread::sleep(std::time::Duration::from_millis(50));
            }
        }
    });

    // Channels with bounded capacity (controls memory)
    let (input_tx, input_rx) = mpsc::sync_channel::<Option<(usize, InputRecord)>>(num_workers * 2);
    let (output_tx, output_rx) = mpsc::sync_channel::<Option<(usize, OutputRecord)>>(num_workers * 2);

    let total_count = Arc::new(AtomicUsize::new(0));
    let total_bp_count = Arc::new(AtomicU64::new(0));
    let depth = args.depth;
    let verbose = args.verbose;
    let max_period = args.max_period;
    let autocorr_params = AutocorrParams {
        excess_floor: args.excess_floor,
        recursion_termination: args.recursion_termination,
        multiplet_factor: args.multiplet_factor,
        period_finder: PeriodFinder::from_cli_str(&args.period_finder)
            .unwrap_or_else(|e| {
                eprintln!("error: {}", e);
                std::process::exit(2);
            }),
        verify_nested_support: args.verify_nested_support,
    };

    // Family templates: from a file, or built from the input in a first pass.
    if !(args.template_min_score > 0.0 && args.template_min_score <= 1.0) {
        eprintln!("Error: --template-min-score must be in (0, 1], got {}", args.template_min_score);
        std::process::exit(2);
    }
    let phase_model = match args.phase_model.as_str() {
        "router" => PhaseModel::Router,
        "kmer" => PhaseModel::Kmer,
        "msa" => PhaseModel::Msa,
        other => {
            eprintln!("Error: --phase-model must be 'router', 'kmer' or 'msa', got '{}'", other);
            std::process::exit(2);
        }
    };
    // Pre-index FASTA records once for LPT (Longest-Processing-Time-First) worker
    // scheduling and canonical `natural_cmp` spool reassembly.
    let (lpt_entries, needs_disk_sort) = scan_fasta_lpt_order(&args.input);

    // Pass-1 decompositions by record index (phase sync only).
    let mut own_cache: Arc<Vec<Option<OwnDecomp>>> = Arc::new(Vec::new());
    let phase_config: Option<Arc<PhaseConfig>> = if let Some(path) = &args.templates {
        match TemplateSet::from_fasta(path) {
            Ok(set) => {
                log_info!("Templates: {} families from {}", set.len(), path);
                Some(Arc::new(PhaseConfig { templates: set, min_score: args.template_min_score, model: phase_model, min_period: args.phase_min_period, route_homogeneity: args.router_homogeneity, structure: !args.no_structure }))
            }
            Err(e) => {
                eprintln!("Error: {}", e);
                std::process::exit(2);
            }
        }
    } else if !args.no_phase_sync {
        log_info!("Phase sync pass 1: one template unit per array (turn off with --no-phase-sync)...");
        let (cands, msa_cands, cache, n_arrays) = collect_template_candidates(
            &args.input, lpt_entries.clone(), num_workers, &predefined_cuts, depth, &method, max_period, &autocorr_params, phase_model,
            args.phase_min_period, args.router_homogeneity, args.family_variants,
        );
        let n_units = cands.len() + msa_cands.len();
        log_info!("Phase sync pass 1: {} of {} arrays gave a template unit", n_units, n_arrays);
        let n_cached = cache.iter().filter(|c| c.is_some()).count();
        if n_cached < n_arrays {
            log_info!("Phase sync: {} of {} decompositions reused in pass 2 (the rest do not tile their array and are recomputed)", n_cached, n_arrays);
        }
        own_cache = Arc::new(cache);
        // No usable unit at all (e.g. only telomeric or microsatellite arrays):
        // keep going with an empty set, so every array is cut at its own anchor
        // and marked no_template_match, and say so.
        let built = if phase_model != PhaseModel::Kmer {
            // Families of homogeneous arrays first (k-mer builder, no cap), then
            // heterogeneous consensuses on top, phased to the closest family.
            let base = if cands.is_empty() {
                TemplateSet::default()
            } else {
                build_templates(cands, args.template_min_score, DEFAULT_FAMILY_SCORE).unwrap_or_default()
            };
            log_info!("Phase sync: {} families from homogeneous arrays, {} heterogeneous consensuses to add", base.len(), msa_cands.len());
            let b = if base.is_empty() { build_msa_templates(msa_cands, 5000) } else { extend_msa_templates(base, msa_cands, 5000) };
            if b.capped > 0 {
                eprintln!("{} - arraysplitter - WARNING - phase sync (msa): {} lowest-support arrays were not used to build families (cap 5000); they are still assigned to the families built", timestamp(), b.capped);
            }
            if b.unusable > 0 {
                eprintln!("{} - arraysplitter - WARNING - phase sync (msa): {} would-be families were dropped (consensus without a unique 11-mer or < 22 bp)", timestamp(), b.unusable);
            }
            if b.set.is_empty() { Err("no array consensus".to_string()) } else { Ok(b.set) }
        } else {
            build_templates(cands, args.template_min_score, DEFAULT_FAMILY_SCORE)
        };
        let set = match built {
            Ok(set) => set,
            Err(e) => {
                eprintln!(
                    "{} - arraysplitter - WARNING - phase sync built no family: {}; all arrays use their own anchor",
                    timestamp(), e
                );
                TemplateSet::default()
            }
        };
        let templates_path = format!("{}.templates.fasta", output_prefix);
        if let Err(e) = write_templates_fasta(&templates_path, &set) {
            eprintln!("Error: cannot write {}: {}", templates_path, e);
            std::process::exit(1);
        }
        log_info!("Phase sync: {} families written to {} (reuse with --templates)", set.len(), templates_path);
        Some(Arc::new(PhaseConfig { templates: set, min_score: args.template_min_score, model: phase_model, min_period: args.phase_min_period, route_homogeneity: args.router_homogeneity, structure: !args.no_structure }))
    } else {
        None
    };
    let templates_active = phase_config.is_some();

    // Spawn LPT reader thread
    let reader_total = Arc::clone(&total_count);
    let reader_bp = Arc::clone(&total_bp_count);
    let input_path = args.input.clone();
    log_info!("Reading input...");
    let reader_handle = thread::spawn(move || {
        reader_thread_lpt(
            input_path,
            lpt_entries,
            input_tx,
            num_workers,
            reader_total,
            reader_bp,
        );
    });

    // Spawn worker threads
    let input_rx = Arc::new(std::sync::Mutex::new(input_rx));
    let mut worker_handles = Vec::new();

    for _ in 0..num_workers {
        let rx = Arc::clone(&input_rx);
        let tx = output_tx.clone();
        let cuts = predefined_cuts.clone();
        let worker_method = method.clone();
        let worker_params = autocorr_params;
        let worker_phase = phase_config.clone();
        let worker_cache = Arc::clone(&own_cache);

        let handle = thread::spawn(move || {
            loop {
                let record = {
                    let rx = rx.lock().unwrap();
                    rx.recv()
                };

                match record {
                    Ok(Some((rank, input))) => {
                        let result = process_array(
                            &input.id,
                            &input.sequence,
                            &cuts,
                            depth,
                            verbose,
                            &worker_method,
                            max_period,
                            &worker_params,
                            worker_phase.as_deref(),
                            worker_cache.get(input.index).and_then(|c| c.as_ref()),
                            false,
                        );
                        tx.send(Some((rank, result))).expect("Failed to send result");
                    }
                    Ok(None) | Err(_) => {
                        tx.send(None).expect("Failed to send termination");
                        break;
                    }
                }
            }
        });
        worker_handles.push(handle);
    }

    // Drop extra sender so writer knows when to stop
    drop(output_tx);

    // Spawn writer thread
    let writer_total = Arc::clone(&total_count);
    let collect_stats = args.stats;
    let top_outliers = args.top_outliers;
    let writer_handle = thread::spawn(move || {
        writer_thread(
            output_rx,
            output_prefix,
            writer_total,
            num_workers,
            collect_stats,
            top_outliers,
            templates_active,
            needs_disk_sort,
        );
    });

    // Wait for completion
    reader_handle.join().expect("Reader thread panicked");
    for handle in worker_handles {
        handle.join().expect("Worker thread panicked");
    }
    writer_handle.join().expect("Writer thread panicked");

    // Stop memory monitor
    monitor_running.store(false, Ordering::Relaxed);
    monitor_handle.join().expect("Monitor thread panicked");

    // Calculate final stats
    let elapsed = start_time.elapsed();
    let peak_mem = peak_memory_kb.load(Ordering::Relaxed);

    // Compute average CPU usage from monitor samples
    let samples = total_cpu_samples.load(Ordering::Relaxed);
    let cpu_sum_val = total_cpu_sum.load(Ordering::Relaxed);
    let cpu_usage = if samples > 0 {
        cpu_sum_val as f64 / samples as f64 / 100.0  // Convert back from fixed-point
    } else {
        0.0
    };

    // Format elapsed time
    let total_secs = elapsed.as_secs();
    let hours = total_secs / 3600;
    let minutes = (total_secs % 3600) / 60;
    let seconds = total_secs % 60;
    let millis = elapsed.subsec_millis();

    // Print total input size
    let total_bp_val = total_bp_count.load(Ordering::SeqCst);

    let time_str = if hours > 0 {
        format!("{}h {}m {}.{:03}s", hours, minutes, seconds, millis)
    } else if minutes > 0 {
        format!("{}m {}.{:03}s", minutes, seconds, millis)
    } else {
        format!("{}.{:03}s", seconds, millis)
    };

    // Format memory
    let mem_str = if peak_mem > 1024 * 1024 {
        format!("{:.2} GB", peak_mem as f64 / 1024.0 / 1024.0)
    } else if peak_mem > 1024 {
        format!("{:.2} MB", peak_mem as f64 / 1024.0)
    } else {
        format!("{} KB", peak_mem)
    };

    log_info!("Processed {} arrays, {} in {}", total_count.load(Ordering::SeqCst), format_bp(total_bp_val), time_str);
    log_info!("Peak memory: {}, avg CPU: {:.1}%", mem_str, cpu_usage);
    log_info!("Done.");
}
