//! Family phase templates: cut every array of one repeat family at the same
//! position of the monomer.
//!
//! Without templates each array picks its own anchor k-mer (best
//! uniqueness x regularity, ties broken alphabetically), so two reads of the
//! same locus are often cut at different phases of the monomer. When adjacent
//! monomers differ (HORs), the pieces of the two reads are then not comparable
//! across reads, and rotating them afterwards produces chimeras.
//!
//! A template is one monomer sequence whose position 0 is the family cut
//! point. For each array:
//! 1. [`TemplateSet::assign`] picks the family and strand by shared k-mers.
//! 2. [`PhaseTemplate::phase_cuts`] finds every position of the array that
//!    corresponds to template position 0. Every k-mer shared with the
//!    template votes for the cut at the start (or end) of its monomer.
//! 3. [`layout_from_template`] turns the cuts into top-level pieces and
//!    leaves. The partial unit before the first cut and after the last cut
//!    are flanks.
//!
//! Templates come from a FASTA file (`--templates`) or are built from the
//! input itself in a first pass ([`build_templates`], `--phase-sync`).

use crate::io::read_fasta;
use crate::sequence::get_revcomp;
use rustc_hash::FxHashMap;
use std::collections::BTreeSet;

/// k-mer length used for family assignment and cut voting.
pub const TEMPLATE_K: usize = 11;

/// Shortest template accepted (2k keeps every circular k-mer distinct in position).
pub const MIN_TEMPLATE_LEN: usize = 2 * TEMPLATE_K;

/// Default minimum assignment score (fraction of the array's k-mers found in
/// the template). 11-mers shared at random with a 178-bp template occur at a
/// rate of ~4e-5, so 0.05 is far above noise and still accepts ~20%
/// divergence from the template.
pub const DEFAULT_MIN_TEMPLATE_SCORE: f64 = 0.05;

/// When building templates automatically, a candidate whose best score is
/// below this founds a new family (it is still phased against the closest
/// family when its score passes `DEFAULT_MIN_TEMPLATE_SCORE`).
pub const DEFAULT_FAMILY_SCORE: f64 = 0.25;

/// A cut needs at least this many votes (within +/-2 bp) to be accepted.
const MIN_CUT_VOTES: u32 = 3;

/// A cut next to an accepted cut (within 1.5 template lengths) must be one
/// template length from it, within this fraction of the length.
const LATTICE_TOLERANCE: f64 = 0.15;

fn encode(b: u8) -> Option<u32> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Call `f(start, code)` for every k-mer of `seq` made only of A/C/G/T.
fn for_each_kmer<F: FnMut(usize, u32)>(seq: &[u8], k: usize, mut f: F) {
    if seq.len() < k {
        return;
    }
    let mask: u32 = if k >= 16 { u32::MAX } else { (1u32 << (2 * k)) - 1 };
    let mut code = 0u32;
    let mut valid = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        match encode(b) {
            Some(v) => {
                code = ((code << 2) | v) & mask;
                valid += 1;
                if valid >= k {
                    f(i + 1 - k, code);
                }
            }
            None => {
                code = 0;
                valid = 0;
            }
        }
    }
}

/// Call `f(start, fwd_code, rc_code)` for every pure-ACGT `k`-mer of `seq`,
/// maintaining both strand codes in O(1) rolling shifts without allocating
/// `revcomp(seq)` or looping `k` times per position.
#[inline]
fn for_each_kmer_pair<F: FnMut(usize, u32, u32)>(seq: &[u8], k: usize, mut f: F) {
    if seq.len() < k || k == 0 {
        return;
    }
    let mask: u32 = if k >= 16 { u32::MAX } else { (1u32 << (2 * k)) - 1 };
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u32;
    let mut rc = 0u32;
    let mut valid = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        match encode(b) {
            Some(v) => {
                fwd = ((fwd << 2) | v) & mask;
                rc = (rc >> 2) | ((v ^ 3) << rc_shift);
                valid += 1;
                if valid >= k {
                    f(i + 1 - k, fwd, rc);
                }
            }
            None => {
                fwd = 0;
                rc = 0;
                valid = 0;
            }
        }
    }
}

#[inline]
fn bloom_slot_mask(code: u32) -> (usize, u64) {
    let h = code ^ (code >> 11);
    (((h >> 6) as usize) & 63, 1u64 << (h & 63))
}

/// One family template. Position 0 of `seq` is the family cut point.
#[derive(Debug, Clone)]
pub struct PhaseTemplate {
    pub id: String,
    /// Upper-case A/C/G/T only.
    pub seq: String,
    /// Free-text description (FASTA header remainder) kept for provenance.
    pub description: String,
    /// Further phased variants of the family (same position 0), for the
    /// mixture alignment of heterogeneous HORs. Written as `<id>/v<k>` records.
    pub variants: Vec<String>,
    /// k-mer code -> template position, for k-mers that occur once on the
    /// circular template. Repeated k-mers are ambiguous for phase and dropped.
    kmer_pos: FxHashMap<u32, u32>,
    /// 512-byte L1 filter rejecting >95% of non-template 11-mers before `FxHashMap` lookup.
    bloom: [u64; 64],
}

impl PhaseTemplate {
    /// Validate and index a template. Errors name the template and the problem.
    pub fn new(id: &str, seq: &str, description: &str) -> Result<Self, String> {
        let upper = seq.trim().to_ascii_uppercase();
        if upper.is_empty() {
            return Err(format!("template '{}' is empty", id));
        }
        if let Some((pos, ch)) = upper
            .char_indices()
            .find(|(_, c)| !matches!(c, 'A' | 'C' | 'G' | 'T'))
        {
            return Err(format!(
                "template '{}' has non-ACGT character '{}' at position {} (templates must be plain A/C/G/T; resolve IUPAC codes before use)",
                id, ch, pos
            ));
        }
        if upper.len() < MIN_TEMPLATE_LEN {
            return Err(format!(
                "template '{}' is {} bp; the minimum is {} bp",
                id,
                upper.len(),
                MIN_TEMPLATE_LEN
            ));
        }

        let l = upper.len();
        let bytes = upper.as_bytes();
        let mut circ = Vec::with_capacity(l + TEMPLATE_K - 1);
        circ.extend_from_slice(bytes);
        circ.extend_from_slice(&bytes[..TEMPLATE_K - 1]);

        let mut first: FxHashMap<u32, u32> = FxHashMap::default();
        let mut repeated: BTreeSet<u32> = BTreeSet::new();
        for_each_kmer(&circ, TEMPLATE_K, |pos, code| {
            if first.insert(code, pos as u32).is_some() {
                repeated.insert(code);
            }
        });
        for code in &repeated {
            first.remove(code);
        }
        if first.is_empty() {
            return Err(format!(
                "template '{}' has no k-mer (k={}) that occurs once; it cannot define a phase",
                id, TEMPLATE_K
            ));
        }

        let mut bloom = [0u64; 64];
        for &code in first.keys() {
            let (slot, bit) = bloom_slot_mask(code);
            bloom[slot] |= bit;
        }

        Ok(Self {
            id: id.to_string(),
            seq: upper,
            description: description.to_string(),
            kmer_pos: first,
            variants: Vec::new(),
            bloom,
        })
    }

    #[inline]
    fn get_kmer_pos(&self, code: u32) -> Option<u32> {
        let (slot, bit) = bloom_slot_mask(code);
        if (self.bloom[slot] & bit) == 0 {
            None
        } else {
            self.kmer_pos.get(&code).copied()
        }
    }

    /// The template and its variants, for [`crate::periodic::wrap_align_mix`].
    pub fn all_variants(&self) -> Vec<&[u8]> {
        std::iter::once(self.seq.as_bytes()).chain(self.variants.iter().map(|v| v.as_bytes())).collect()
    }

    pub fn len(&self) -> usize {
        self.seq.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// The first `TEMPLATE_K` bases: written to the `cut_sequence` columns so
    /// every array of the family reports the same cut sequence.
    pub fn cut_kmer(&self) -> &str {
        &self.seq[..TEMPLATE_K.min(self.seq.len())]
    }

    /// 11-mers of `seq` found in the template, and 11-mers of its reverse
    /// complement found in it: (this strand, other strand). A block of the
    /// array inverted relative to the template shows up as other-strand hits.
    pub fn strand_hits(&self, seq: &[u8]) -> (usize, usize) {
        let (mut fwd, mut rev) = (0usize, 0usize);
        for_each_kmer_pair(seq, TEMPLATE_K, |_, code, rc| {
            if self.get_kmer_pos(code).is_some() {
                fwd += 1;
            }
            if self.get_kmer_pos(rc).is_some() {
                rev += 1;
            }
        });
        (fwd, rev)
    }

    /// Fraction of valid 11-mers of `seq` found in `self` on the better strand
    /// (matches single-template [`TemplateSet::assign`] without building an index).
    pub fn best_strand_score(&self, seq: &[u8]) -> f64 {
        let (mut fwd, mut rev, mut n) = (0usize, 0usize, 0usize);
        for_each_kmer_pair(seq, TEMPLATE_K, |_, code, rc| {
            n += 1;
            if self.get_kmer_pos(code).is_some() {
                fwd += 1;
            }
            if self.get_kmer_pos(rc).is_some() {
                rev += 1;
            }
        });
        if n == 0 {
            0.0
        } else {
            fwd.max(rev) as f64 / n as f64
        }
    }

    /// Positions in `seq` (oriented to the template strand) that correspond to
    /// template position 0, sorted. Values are in `0..=seq.len()`.
    pub fn phase_cuts(&self, seq: &[u8]) -> Vec<usize> {
        let n = seq.len();
        let l = self.len();
        let mut votes = vec![0u32; n + 1];
        for_each_kmer(seq, TEMPLATE_K, |i, code| {
            if let Some(t) = self.get_kmer_pos(code) {
                let t = t as usize;
                if t <= l / 2 {
                    if i >= t {
                        votes[i - t] += 1;
                    }
                } else {
                    let c = i + (l - t);
                    if c <= n {
                        votes[c] += 1;
                    }
                }
            }
        });
        select_lattice_peaks(&votes, l)
    }

    /// Two-strand dihedral extension of [`Self::phase_cuts`]: places cuts at
    /// template position 0 across both forward-strand and reverse-complement
    /// monomers on one shared coordinate lattice.
    pub fn phase_cuts_two_strands(&self, seq: &[u8]) -> Vec<usize> {
        let n = seq.len();
        let l = self.len();
        if n < TEMPLATE_K {
            return Vec::new();
        }
        let mut votes_fwd = vec![0u32; n + 1];
        let mut votes_rev = vec![0u32; n + 1];
        let mut hit_fwd_pref = vec![0u32; n + 1];
        let mut hit_rev_pref = vec![0u32; n + 1];

        for_each_kmer_pair(seq, TEMPLATE_K, |i, code, rc| {
            if let Some(t) = self.get_kmer_pos(code) {
                hit_fwd_pref[i + 1] += 1;
                let t = t as usize;
                if t <= l / 2 {
                    if i >= t {
                        votes_fwd[i - t] += 1;
                    }
                } else {
                    let c = i + (l - t);
                    if c <= n {
                        votes_fwd[c] += 1;
                    }
                }
            }
            if let Some(t) = self.get_kmer_pos(rc) {
                hit_rev_pref[i + 1] += 1;
                let t = t as usize;
                let end_proj = i + t + TEMPLATE_K;
                if t <= l / 2 {
                    if end_proj <= n {
                        votes_rev[end_proj] += 1;
                    }
                } else if end_proj >= l {
                    let c = end_proj - l;
                    if c <= n {
                        votes_rev[c] += 1;
                    }
                }
            }
        });

        for idx in 1..=n {
            hit_fwd_pref[idx] += hit_fwd_pref[idx - 1];
            hit_rev_pref[idx] += hit_rev_pref[idx - 1];
        }
        let win = l.min(n);
        let kmer_span = win.saturating_sub(TEMPLATE_K - 1);
        let mut has_fwd_window = false;
        let mut has_rev_window = false;
        if kmer_span > 0 {
            let step = (kmer_span / 4).max(1);
            let mut s = 0usize;
            loop {
                let e = (s + kmer_span).min(n);
                let fh = hit_fwd_pref[e] - hit_fwd_pref[s];
                let rh = hit_rev_pref[e] - hit_rev_pref[s];
                if fh > rh && fh >= MIN_CUT_VOTES {
                    has_fwd_window = true;
                }
                if rh > fh && rh >= MIN_CUT_VOTES {
                    has_rev_window = true;
                }
                if (has_fwd_window && has_rev_window) || e == n {
                    break;
                }
                s += step;
            }
        }

        if !has_rev_window {
            return select_lattice_peaks(&votes_fwd, l);
        }
        if !has_fwd_window {
            return select_lattice_peaks(&votes_rev, l);
        }
        let combined: Vec<u32> = votes_fwd
            .iter()
            .zip(&votes_rev)
            .map(|(&f, &r)| f + r)
            .collect();
        select_lattice_peaks(&combined, l)
    }
}

fn select_lattice_peaks(votes: &[u32], l: usize) -> Vec<usize> {
    let n = votes.len().saturating_sub(1);
    let mut smoothed = vec![0u32; n + 1];
    for c in 0..=n {
        let lo = c.saturating_sub(2);
        let hi = (c + 2).min(n);
        smoothed[c] = votes[lo..=hi].iter().sum();
    }

    let mut candidates: Vec<usize> = (0..=n)
        .filter(|&c| votes[c] > 0 && smoothed[c] >= MIN_CUT_VOTES)
        .collect();
    candidates.sort_by(|&a, &b| {
        smoothed[b]
            .cmp(&smoothed[a])
            .then(votes[b].cmp(&votes[a]))
            .then(a.cmp(&b))
    });

    // A peak is checked against its accepted neighbours only within 1.5
    // template lengths: phase is local, because an indel shifts the
    // lattice for the rest of the array. A peak with no accepted
    // neighbour that close starts a new stretch if it is strong enough.
    // Rejected peaks are revisited while new neighbours keep appearing.
    let half = l / 2;
    let reach = l * 3 / 2;
    let tol = (l as f64 * LATTICE_TOLERANCE).round() as usize;
    let start_votes = {
        let mut maxima: Vec<u32> = candidates
            .iter()
            .filter(|&&c| {
                let left = if c > 0 { smoothed[c - 1] } else { 0 };
                let right = if c < n { smoothed[c + 1] } else { 0 };
                smoothed[c] >= left && smoothed[c] >= right
            })
            .map(|&c| smoothed[c])
            .collect();
        maxima.sort_unstable();
        let median = maxima.get(maxima.len() / 2).copied().unwrap_or(0);
        MIN_CUT_VOTES.max(median / 4)
    };

    let mut kept: BTreeSet<usize> = BTreeSet::new();
    let mut pending = candidates;
    loop {
        let mut rejected = Vec::with_capacity(pending.len());
        let mut changed = false;
        for c in pending {
            let lo = c.saturating_sub(reach);
            let near: Vec<usize> = kept.range(lo..=c + reach).copied().collect();
            if near.iter().any(|&k| (k as isize - c as isize).unsigned_abs() < half) {
                continue; // too close to an accepted cut: never a cut
            }
            let accept = if near.is_empty() {
                smoothed[c] >= start_votes
            } else {
                near.iter().any(|&k| {
                    let d = (k as isize - c as isize).unsigned_abs();
                    (d as isize - l as isize).unsigned_abs() <= tol
                })
            };
            if accept {
                kept.insert(c);
                changed = true;
            } else {
                rejected.push(c);
            }
        }
        if !changed || rejected.is_empty() {
            break;
        }
        pending = rejected;
    }
    kept.into_iter().collect()
}

/// Best family and strand for one array.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TemplateMatch {
    pub template_idx: usize,
    /// True when the array must be reverse-complemented to match the template.
    pub reverse: bool,
    /// Fraction of the array's k-mers found in the template.
    pub score: f64,
}

/// A set of family templates with a shared k-mer index for fast assignment.
#[derive(Debug, Clone, Default)]
pub struct TemplateSet {
    pub templates: Vec<PhaseTemplate>,
    /// k-mer code -> templates that contain it once.
    index: FxHashMap<u32, Vec<u32>>,
    /// Exact 512-KB bitset over all `4^11` 11-mer codes present in `index`,
    /// rejecting >99.5% of array 11-mers in one L2 bit-test without hashing.
    present_bits: Vec<u64>,
}

impl TemplateSet {
    pub fn new(templates: Vec<PhaseTemplate>) -> Result<Self, String> {
        let mut set = TemplateSet::default();
        for t in templates {
            set.push(t)?;
        }
        if set.templates.is_empty() {
            return Err("no templates given".to_string());
        }
        Ok(set)
    }

    /// Load templates from FASTA. Any malformed record is an error.
    pub fn from_fasta(path: &str) -> Result<Self, String> {
        let records = read_fasta(path)
            .map_err(|e| format!("cannot read templates file '{}': {}", path, e))?;
        if records.is_empty() {
            return Err(format!("templates file '{}' has no FASTA records", path));
        }
        let mut templates: Vec<PhaseTemplate> = Vec::with_capacity(records.len());
        for r in records {
            // `<family>/v<k>` records are phased variants of the family before them.
            if let Some((fam, _)) = r.id.split_once('/') {
                let seq = r.sequence.trim().to_ascii_uppercase();
                if let Some((pos, ch)) = seq.char_indices().find(|(_, c)| !matches!(c, 'A' | 'C' | 'G' | 'T')) {
                    return Err(format!("{}: variant '{}' has non-ACGT character '{}' at position {}", path, r.id, ch, pos));
                }
                if seq.len() < MIN_TEMPLATE_LEN {
                    return Err(format!("{}: variant '{}' is {} bp; the minimum is {} bp", path, r.id, seq.len(), MIN_TEMPLATE_LEN));
                }
                match templates.last_mut() {
                    Some(t) if t.id == fam => t.variants.push(seq),
                    _ => return Err(format!("{}: variant '{}' does not follow its family '{}'", path, r.id, fam)),
                }
                continue;
            }
            templates.push(
                PhaseTemplate::new(&r.id, &r.sequence, &r.description)
                    .map_err(|e| format!("{}: {}", path, e))?,
            );
        }
        TemplateSet::new(templates).map_err(|e| format!("{}: {}", path, e))
    }

    /// Add one template. Duplicate ids are an error.
    pub fn push(&mut self, t: PhaseTemplate) -> Result<(), String> {
        if self.templates.iter().any(|x| x.id == t.id) {
            return Err(format!("duplicate template id '{}'", t.id));
        }
        if self.present_bits.is_empty() {
            self.present_bits = vec![0u64; 1 << (2 * TEMPLATE_K - 6)];
        }
        let idx = self.templates.len() as u32;
        for &code in t.kmer_pos.keys() {
            self.present_bits[(code >> 6) as usize] |= 1u64 << (code & 63);
            self.index.entry(code).or_default().push(idx);
        }
        self.templates.push(t);
        Ok(())
    }

    pub fn len(&self) -> usize {
        self.templates.len()
    }

    pub fn is_empty(&self) -> bool {
        self.templates.is_empty()
    }

    #[inline]
    fn count_both_strands(&self, seq: &[u8]) -> (Vec<u32>, Vec<u32>, usize) {
        let t = self.templates.len();
        let mut fwd = vec![0u32; t];
        let mut rev = vec![0u32; t];
        let mut n = 0usize;
        let bits = self.present_bits.as_slice();
        if bits.is_empty() {
            return (fwd, rev, 0);
        }
        for_each_kmer_pair(seq, TEMPLATE_K, |_, code, rc| {
            n += 1;
            if ((bits[(code >> 6) as usize] >> (code & 63)) & 1) != 0 {
                if let Some(list) = self.index.get(&code) {
                    for &ti in list {
                        fwd[ti as usize] += 1;
                    }
                }
            }
            if ((bits[(rc >> 6) as usize] >> (rc & 63)) & 1) != 0 {
                if let Some(list) = self.index.get(&rc) {
                    for &ti in list {
                        rev[ti as usize] += 1;
                    }
                }
            }
        });
        (fwd, rev, n)
    }

    /// Best (template, strand) for `seq` by shared k-mer fraction. Ties go to
    /// the lower template index, then to the forward strand. `None` when no
    /// k-mer is shared with any template.
    pub fn assign(&self, seq: &str) -> Option<TemplateMatch> {
        self.assign_where(seq, |_| true)
    }

    /// Templates for which `keep` is true that share at least one 11-mer with
    /// `seq` (either strand), most hits first (ties: lower index). Used to
    /// shortlist templates before aligning.
    pub fn ranked_where<F: Fn(&PhaseTemplate) -> bool>(&self, seq: &str, keep: F) -> Vec<TemplateMatch> {
        let t = self.templates.len();
        if t == 0 {
            return Vec::new();
        }
        let (fwd, rev, n_raw) = self.count_both_strands(seq.as_bytes());
        let n = n_raw.max(1) as f64;
        let mut out: Vec<TemplateMatch> = (0..t)
            .filter(|&i| keep(&self.templates[i]))
            .filter_map(|i| {
                let (h, reverse) = if rev[i] > fwd[i] { (rev[i], true) } else { (fwd[i], false) };
                if h == 0 { None } else { Some(TemplateMatch { template_idx: i, reverse, score: h as f64 / n }) }
            })
            .collect();
        out.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap().then(a.template_idx.cmp(&b.template_idx)));
        out
    }

    /// As [`assign`](Self::assign), among the templates for which `keep` is true.
    pub fn assign_where<F: Fn(&PhaseTemplate) -> bool>(&self, seq: &str, keep: F) -> Option<TemplateMatch> {
        let t = self.templates.len();
        if t == 0 {
            return None;
        }
        let (fwd, rev, n) = self.count_both_strands(seq.as_bytes());
        if n == 0 {
            return None;
        }

        let mut best: Option<(u32, usize, bool)> = None;
        for ti in 0..t {
            if !keep(&self.templates[ti]) {
                continue;
            }
            for (h, reverse) in [(fwd[ti], false), (rev[ti], true)] {
                if h == 0 {
                    continue;
                }
                let better = match best {
                    None => true,
                    Some((bh, _, _)) => h > bh,
                };
                if better {
                    best = Some((h, ti, reverse));
                }
            }
        }
        best.map(|(h, ti, reverse)| TemplateMatch {
            template_idx: ti,
            reverse,
            score: h as f64 / n as f64,
        })
    }
}

/// One leaf of a template layout.
#[derive(Debug, Clone)]
pub struct PhasedLeaf {
    /// Index of the enclosing top-level piece.
    pub parent: usize,
    /// Start in the working (template-strand) array.
    pub start: usize,
    pub seq: String,
    /// `template`, or `template_gap` for a unit >= 1.5 template lengths.
    pub source: String,
}

/// Pieces and leaves of one array cut at its family template.
#[derive(Debug, Clone)]
pub struct PhasedLayout {
    /// Top-level pieces; they tile the array in order.
    pub pieces: Vec<String>,
    /// One source label per piece: `template`, `template_gap` (a unit at least
    /// 1.5 template lengths long: an internal cut had too few votes),
    /// `template_hor`, `template_left_flank`, `template_right_flank`,
    /// `template_flank_no_cut`.
    pub sources: Vec<String>,
    /// Leaves, in order. Every leaf runs from one template position 0 to the
    /// next. The partial units at the two ends are not leaves.
    pub leaves: Vec<PhasedLeaf>,
    /// Period to report for the top level: the template length, or the
    /// array's own HOR period when top-level pieces are HOR units.
    pub period: usize,
    /// True when top-level pieces are HOR units (own HOR boundaries moved to
    /// the nearest template cut).
    pub hor_snapped: bool,
}

fn unit_source(len: usize, l: usize) -> &'static str {
    if len * 2 >= l * 3 {
        "template_gap"
    } else {
        "template"
    }
}

/// Fraction of the k-mers of `seq` found in `template`.
fn template_similarity(seq: &[u8], template: &PhaseTemplate) -> f64 {
    let (mut hit, mut n) = (0usize, 0usize);
    for_each_kmer(seq, TEMPLATE_K, |_, code| {
        n += 1;
        if template.kmer_pos.contains_key(&code) {
            hit += 1;
        }
    });
    if n == 0 { 0.0 } else { hit as f64 / n as f64 }
}

/// Put HOR boundaries at the same HOR monomer in every read of a locus.
///
/// The array's own decomposition only says how many monomers a HOR has
/// (`m = own_period / L`) and roughly where its boundaries are. Leaves get
/// monomer ordinals (a `template_gap` leaf of two units counts as two); the
/// residue `r` (mod m) whose leaves are on average most similar to the family
/// template is the HOR start (ties: smaller r), and every own boundary moves
/// to the nearest leaf with that residue. Per-leaf similarity is noisy (11-mer
/// fractions of A-copies and B-copies overlap), so only the mean over all HOR
/// copies decides; no single boundary is placed by its own similarity.
fn hor_phase<F: Fn(&[u8]) -> f64>(snapped: &[usize], cuts: &[usize], own_period: usize, seq: &[u8], l: usize, similarity: &F) -> Vec<usize> {
    let m = ((own_period as f64) / (l as f64)).round() as usize;
    let idx: Vec<usize> = snapped.iter().filter_map(|b| cuts.binary_search(b).ok()).collect();
    if m < 2 || idx.is_empty() || cuts.len() < 2 {
        return snapped.to_vec();
    }
    let n_leaves = cuts.len() - 1;
    let units: Vec<usize> = cuts.windows(2).map(|w| (((w[1] - w[0]) as f64 / l as f64).round() as usize).max(1)).collect();
    let mut ord = Vec::with_capacity(cuts.len());
    let mut acc = 0usize;
    ord.push(0);
    for &u in &units {
        acc += u;
        ord.push(acc);
    }
    let mut sum = vec![0.0f64; m];
    let mut cnt = vec![0usize; m];
    for i in 0..n_leaves {
        if units[i] == 1 {
            sum[ord[i] % m] += similarity(&seq[cuts[i]..cuts[i + 1]]);
            cnt[ord[i] % m] += 1;
        }
    }
    let mut r = None::<(usize, f64)>;
    for k in 0..m {
        if cnt[k] == 0 {
            continue;
        }
        let mean = sum[k] / cnt[k] as f64;
        if r.map_or(true, |(_, b)| mean > b + 1e-12) {
            r = Some((k, mean));
        }
    }
    let r = match r {
        Some((k, _)) => k,
        None => return snapped.to_vec(),
    };
    let mut out: Vec<usize> = idx
        .iter()
        .filter_map(|&c| {
            let lo = c.saturating_sub(m);
            let hi = (c + m).min(cuts.len() - 1);
            (lo..=hi)
                .filter(|&j| ord[j] % m == r)
                .min_by_key(|&j| ((ord[j] as isize - ord[c] as isize).abs(), ord[j]))
                .map(|j| cuts[j])
        })
        .collect();
    out.sort_unstable();
    out.dedup();
    if out.is_empty() { snapped.to_vec() } else { out }
}

/// Fraction of the k-mers of `seq` found in `template` on either strand when
/// reverse support reaches `MIN_CUT_VOTES`, or forward strand otherwise.
fn template_similarity_two_strands(seq: &[u8], template: &PhaseTemplate) -> f64 {
    if seq.len() < TEMPLATE_K {
        return 0.0;
    }
    let n = seq.len() - TEMPLATE_K + 1;
    let (fwd, rev) = template.strand_hits(seq);
    let best = if rev > fwd && rev >= MIN_CUT_VOTES as usize { rev } else { fwd };
    best as f64 / n as f64
}

/// Cut `working` (already on the template strand) at template position 0.
///
/// `own_pieces` / `own_period` are the array's own decomposition. When the
/// own period is a HOR (>= 1.5 template lengths) and the own pieces tile the
/// array, each own HOR boundary moves to the nearest template cut (within
/// L/2), and then all of them by the same number of monomers so that HOR
/// units start at the HOR monomer most similar to the template
/// ([`hor_phase`]). HOR units thus start at template position 0, keep their
/// HOR length, and open with the same monomer in every read of a locus.
/// Otherwise the top-level pieces are the template units themselves.
pub fn layout_from_template(
    working: &str,
    own_pieces: &[String],
    own_period: usize,
    template: &PhaseTemplate,
) -> PhasedLayout {
    let cuts = template.phase_cuts(working.as_bytes());
    layout_from_cuts(working, own_pieces, own_period, template.len(), cuts, |s: &[u8]| template_similarity(s, template))
}

/// Two-strand dihedral extension of [`layout_from_template`]: places cuts
/// across both forward and reverse-complement monomers via
/// [`PhaseTemplate::phase_cuts_two_strands`] and tags reverse-strand monomer
/// leaves as `template_rc`. Pure single-strand arrays produce the exact same
/// output as [`layout_from_template`].
pub fn layout_from_template_two_strands(
    working: &str,
    own_pieces: &[String],
    own_period: usize,
    template: &PhaseTemplate,
) -> PhasedLayout {
    let bytes = working.as_bytes();
    let cuts = template.phase_cuts_two_strands(bytes);
    let mut lay = layout_from_cuts(working, own_pieces, own_period, template.len(), cuts, |s: &[u8]| {
        template_similarity_two_strands(s, template)
    });
    for leaf in lay.leaves.iter_mut() {
        if leaf.source == "template" {
            let (fwd, rev) = template.strand_hits(leaf.seq.as_bytes());
            if rev > fwd && rev >= MIN_CUT_VOTES as usize {
                leaf.source = "template_rc".to_string();
            }
        }
    }
    lay
}

/// [`layout_from_template`] for cuts found by any model (k-mer votes or
/// monomer alignments, `phase_msa`). `similarity` scores one leaf against the
/// template for choosing the HOR start ([`hor_phase`]).
pub fn layout_from_cuts<F: Fn(&[u8]) -> f64>(
    working: &str,
    own_pieces: &[String],
    own_period: usize,
    l: usize,
    cuts: Vec<usize>,
    similarity: F,
) -> PhasedLayout {
    let n = working.len();

    if cuts.is_empty() {
        return PhasedLayout {
            pieces: vec![working.to_string()],
            sources: vec!["template_flank_no_cut".to_string()],
            leaves: Vec::new(),
            period: l,
            hor_snapped: false,
        };
    }

    let own_tiles = own_pieces.len() >= 2
        && own_pieces.iter().map(|p| p.len()).sum::<usize>() == n
        && own_pieces.concat() == working;
    let mut top: Vec<usize> = Vec::new();
    let mut hor_snapped = false;
    if own_tiles && own_period * 2 >= l * 3 && own_period < n {
        let mut acc = 0usize;
        let mut snapped: BTreeSet<usize> = BTreeSet::new();
        for p in &own_pieces[..own_pieces.len() - 1] {
            acc += p.len();
            let i = cuts.partition_point(|&c| c < acc);
            let mut best: Option<usize> = None;
            for j in [i.wrapping_sub(1), i] {
                if let Some(&c) = cuts.get(j) {
                    let d = (c as isize - acc as isize).unsigned_abs();
                    // Within 1.5 monomers: the own HOR anchor can sit on a
                    // monomer type that is never placed (a variant far from
                    // the family consensus); hor_phase then picks the start.
                    if d <= l * 3 / 2 && best.map_or(true, |b| d < (b as isize - acc as isize).unsigned_abs()) {
                        best = Some(c);
                    }
                }
            }
            if let Some(c) = best {
                snapped.insert(c);
            }
        }
        if !snapped.is_empty() {
            top = hor_phase(&snapped.into_iter().collect::<Vec<_>>(), &cuts, own_period, working.as_bytes(), l, &similarity);
            hor_snapped = true;
        }
    }
    if !hor_snapped {
        top = cuts.clone();
    }

    let mut pieces: Vec<String> = Vec::new();
    let mut sources: Vec<String> = Vec::new();
    let mut piece_starts: Vec<usize> = Vec::new();
    let mut push = |a: usize, b: usize, src: &str| {
        piece_starts.push(a);
        pieces.push(working[a..b].to_string());
        sources.push(src.to_string());
    };
    // With HOR units, the whole monomers between the array end and the first
    // (last) HOR boundary form a template_hor_partial monomer piece, and only
    // the partial monomer at the very end is a flank: leaves never have a
    // flank parent and children tile their parent (check_tiling.py).
    let first = top[0];
    let lead = if hor_snapped { cuts[0].min(first) } else { first };
    if lead > 0 {
        push(0, lead, "template_left_flank");
    }
    if lead < first {
        push(lead, first, "template_hor_partial");
    }
    for w in top.windows(2) {
        let src = if hor_snapped { "template_hor" } else { unit_source(w[1] - w[0], l) };
        push(w[0], w[1], src);
    }
    let last = *top.last().unwrap();
    let tail = if hor_snapped { (*cuts.last().unwrap()).max(last) } else { last };
    if last < tail {
        push(last, tail, "template_hor_partial");
    }
    if tail < n {
        push(tail, n, "template_right_flank");
    }
    drop(push);

    let mut leaves = Vec::new();
    for w in cuts.windows(2) {
        let parent = piece_starts.partition_point(|&s| s <= w[0]) - 1;
        leaves.push(PhasedLeaf {
            parent,
            start: w[0],
            seq: working[w[0]..w[1]].to_string(),
            source: unit_source(w[1] - w[0], l).to_string(),
        });
    }

    PhasedLayout {
        pieces,
        sources,
        leaves,
        period: if hor_snapped { own_period } else { l },
        hor_snapped,
    }
}

/// Rotation that puts `parent` position 0 at position 0 of `cand` (a
/// circular unit on the parent's strand): the most common cyclic offset
/// `(pos_cand - pos_parent) mod len(cand)` over shared unique 11-mers (ties:
/// smallest offset). Works with a handful of shared k-mers. `None` when no
/// k-mer is shared or `cand` cannot be indexed.
fn rotation_to_parent(cand: &str, parent: &PhaseTemplate) -> Option<usize> {
    let c = PhaseTemplate::new("cand", cand, "").ok()?;
    let l = c.len();
    let mut votes = vec![0u32; l];
    for (code, &pc) in &c.kmer_pos {
        if let Some(&pp) = parent.kmer_pos.get(code) {
            votes[(pc as usize + l - (pp as usize % l)) % l] += 1;
        }
    }
    let (best, &n) = votes.iter().enumerate().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(&a.0)))?;
    if n == 0 {
        None
    } else {
        Some(best)
    }
}

/// Split every `template_gap` leaf at the array's own leaf boundaries that lie
/// inside it (at least L/4 from its ends, so no sliver is made). The pieces are
/// labelled `own_in_gap`: where the template shares too few 11-mers to place
/// cuts (a diverged variant, a heterogeneous HOR), the own decomposition keeps
/// the monomer resolution, without a shared phase. A gap with no own cut
/// inside stays one `template_gap` leaf. `own_cuts` must be sorted.
pub fn fill_gaps_with_own_cuts(leaves: Vec<PhasedLeaf>, own_cuts: &[usize], l: usize, working: &str) -> Vec<PhasedLeaf> {
    let margin = (l / 4).max(1);
    let mut out = Vec::with_capacity(leaves.len());
    for leaf in leaves {
        if leaf.source != "template_gap" {
            out.push(leaf);
            continue;
        }
        let s = leaf.start;
        let e = s + leaf.seq.len();
        let lo = own_cuts.partition_point(|&c| c < s + margin);
        let hi = own_cuts.partition_point(|&c| c + margin <= e);
        if lo >= hi {
            out.push(leaf);
            continue;
        }
        let mut a = s;
        for &c in own_cuts[lo..hi].iter().chain(std::iter::once(&e)) {
            if c <= a {
                continue;
            }
            out.push(PhasedLeaf { parent: leaf.parent, start: a, seq: working[a..c].to_string(), source: "own_in_gap".to_string() });
            a = c;
        }
    }
    out
}

/// One candidate unit per array for automatic template building.
#[derive(Debug, Clone)]
pub struct TemplateCandidate {
    pub array_id: String,
    /// A real leaf sequence of the array (its medoid), on the array's
    /// working strand.
    pub seq: String,
    /// Number of leaves of the array near the median leaf length.
    pub support: usize,
}

/// Build family templates from per-array candidates.
///
/// Candidates are taken by decreasing support (ties by array id), so the
/// result does not depend on input or thread order. Only templates within
/// 0.8-1.25x of the candidate's length are considered first: the candidate
/// joins the best of them when its score reaches `family_score`. Otherwise
/// it founds a family; if it matches an existing family at `min_score` or
/// more (a compatible-length one if any, else any), it is oriented to that
/// family's strand and rotated to its position 0 by shared 11-mer offsets,
/// so related families share one coordinate system.
pub fn build_templates(
    mut candidates: Vec<TemplateCandidate>,
    min_score: f64,
    family_score: f64,
) -> Result<TemplateSet, String> {
    candidates.retain(|c| c.seq.len() >= MIN_TEMPLATE_LEN);
    candidates.sort_by(|a, b| b.support.cmp(&a.support).then(a.array_id.cmp(&b.array_id)));

    let mut set = TemplateSet::default();
    for cand in candidates {
        let l = cand.seq.len();
        let mut circ = cand.seq.clone();
        circ.push_str(&cand.seq[..TEMPLATE_K - 1]);

        // Join or take phase only from templates of compatible length: a
        // 138-bp deletion variant shares most k-mers with a full 178-bp
        // monomer, but its lattice would shift the full monomer's cut.
        let compatible = |t: &PhaseTemplate| l * 5 >= t.len() * 4 && l * 4 <= t.len() * 5;
        let m_compat = set.assign_where(&circ, compatible);
        if m_compat.map_or(false, |m| m.score >= family_score) {
            continue;
        }
        let parent_match = m_compat
            .filter(|m| m.score >= min_score)
            .or_else(|| set.assign(&circ).filter(|m| m.score >= min_score));
        let (seq, parent) = match parent_match {
            Some(m) => {
                let parent = &set.templates[m.template_idx];
                let oriented = if m.reverse { get_revcomp(&cand.seq) } else { cand.seq.clone() };
                match rotation_to_parent(&oriented, parent) {
                    Some(shift) => (
                        format!("{}{}", &oriented[shift..], &oriented[..shift]),
                        Some(parent.id.clone()),
                    ),
                    None => (cand.seq.clone(), None),
                }
            }
            None => (cand.seq.clone(), None),
        };

        let id = format!("fam{}", set.len() + 1);
        let desc = format!(
            "seed={} support={} len={} phase_from={}",
            cand.array_id,
            cand.support,
            seq.len(),
            parent.as_deref().unwrap_or("-")
        );
        match PhaseTemplate::new(&id, &seq, &desc) {
            Ok(t) => set.push(t)?,
            // A candidate without a single unique k-mer cannot define a phase;
            // it simply does not found a family.
            Err(_) => continue,
        }
    }
    if set.is_empty() {
        return Err(
            "no array produced a usable template unit (needs >= 3 leaves of >= 22 bp with a unique 11-mer)"
                .to_string(),
        );
    }
    Ok(set)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_seq(len: usize, seed: u64) -> String {
        let mut s = seed;
        (0..len)
            .map(|_| {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[((s >> 33) % 4) as usize] as char
            })
            .collect()
    }

    #[test]
    fn template_rejects_iupac_short_empty_and_duplicates() {
        assert!(PhaseTemplate::new("t", "", "").unwrap_err().contains("empty"));
        let e = PhaseTemplate::new("t", &format!("{}R{}", random_seq(30, 1), random_seq(30, 2)), "").unwrap_err();
        assert!(e.contains("non-ACGT character 'R' at position 30"), "{}", e);
        let e = PhaseTemplate::new("t", "ACGTACGTAC", "").unwrap_err();
        assert!(e.contains("minimum is 22"), "{}", e);
        let e = PhaseTemplate::new("t", &"AC".repeat(30), "").unwrap_err();
        assert!(e.contains("no k-mer"), "{}", e);
        let a = PhaseTemplate::new("x", &random_seq(100, 3), "").unwrap();
        let b = PhaseTemplate::new("x", &random_seq(100, 4), "").unwrap();
        let e = TemplateSet::new(vec![a, b]).unwrap_err();
        assert!(e.contains("duplicate template id 'x'"), "{}", e);
    }

    #[test]
    fn lowercase_template_is_accepted_and_uppercased() {
        let s = random_seq(60, 5).to_lowercase();
        let t = PhaseTemplate::new("t", &s, "").unwrap();
        assert_eq!(t.seq, s.to_uppercase());
        assert_eq!(t.cut_kmer(), &s.to_uppercase()[..TEMPLATE_K]);
    }

    #[test]
    fn phase_cuts_land_on_template_position_zero() {
        let mono = random_seq(178, 7);
        // Array starts 50 bp into a monomer and ends 30 bp into one.
        let array = format!("{}{}{}", &mono[50..], mono.repeat(10), &mono[..30]);
        let t = PhaseTemplate::new("t", &mono, "").unwrap();
        let cuts = t.phase_cuts(array.as_bytes());
        let expected: Vec<usize> = (0..=10).map(|i| 128 + i * 178).collect();
        assert_eq!(cuts, expected);
    }

    #[test]
    fn rotated_template_moves_the_cut() {
        let mono = random_seq(178, 7);
        let rotated = format!("{}{}", &mono[40..], &mono[..40]);
        let array = mono.repeat(6);
        let t = PhaseTemplate::new("t", &rotated, "").unwrap();
        let cuts = t.phase_cuts(array.as_bytes());
        assert_eq!(cuts, vec![40, 218, 396, 574, 752, 930]);
    }

    #[test]
    fn phase_cuts_follow_a_phase_shift_after_a_deletion() {
        // 10 monomers, one monomer missing its first 60 bp, 10 monomers.
        // Votes after the deletion sit 60 bp off the first lattice; both
        // stretches must still be cut at every template position 0.
        let mono = random_seq(191, 61);
        let array = format!("{}{}{}", mono.repeat(10), &mono[60..], mono.repeat(10));
        let t = PhaseTemplate::new("t", &mono, "").unwrap();
        let cuts = t.phase_cuts(array.as_bytes());
        let mut expected: Vec<usize> = (0..=10).map(|i| i * 191).collect();
        expected.extend((0..=10).map(|i| 1910 + 131 + i * 191));
        assert_eq!(cuts, expected);
    }

    #[test]
    fn phase_cuts_follow_a_phase_shift_after_an_insertion() {
        let mono = random_seq(191, 62);
        let ins = random_seq(60, 63);
        // Insertion in the middle of monomer 10.
        let array = format!("{}{}{}{}{}", mono.repeat(9), &mono[..100], ins, &mono[100..], mono.repeat(9));
        let t = PhaseTemplate::new("t", &mono, "").unwrap();
        let cuts = t.phase_cuts(array.as_bytes());
        let mut expected: Vec<usize> = (0..=9).map(|i| i * 191).collect();
        expected.extend((1..=10).map(|i| 9 * 191 + 251 + (i - 1) * 191));
        assert_eq!(cuts, expected);
    }

    #[test]
    fn assign_picks_family_and_strand() {
        let f1 = random_seq(178, 11);
        let f2 = random_seq(171, 12);
        let set = TemplateSet::new(vec![
            PhaseTemplate::new("f1", &f1, "").unwrap(),
            PhaseTemplate::new("f2", &f2, "").unwrap(),
        ])
        .unwrap();
        let m = set.assign(&f2.repeat(5)).unwrap();
        assert_eq!((m.template_idx, m.reverse), (1, false));
        assert!(m.score > 0.9, "{}", m.score);
        let m = set.assign(&get_revcomp(&f1.repeat(5))).unwrap();
        assert_eq!((m.template_idx, m.reverse), (0, true));
        assert!(m.score > 0.9, "{}", m.score);
        let unrelated = random_seq(2000, 99);
        let best = set.assign(&unrelated).map(|m| m.score).unwrap_or(0.0);
        assert!(best < DEFAULT_MIN_TEMPLATE_SCORE, "{}", best);
    }

    #[test]
    fn layout_flat_has_flanks_and_unit_leaves() {
        let mono = random_seq(178, 21);
        let array = format!("{}{}{}", &mono[100..], mono.repeat(4), &mono[..60]);
        let t = PhaseTemplate::new("t", &mono, "").unwrap();
        let lay = layout_from_template(&array, &[array.clone()], 178, &t);
        assert_eq!(lay.pieces.concat(), array);
        assert_eq!(
            lay.sources,
            vec!["template_left_flank", "template", "template", "template", "template", "template_right_flank"]
        );
        assert_eq!(lay.pieces[0].len(), 78);
        assert_eq!(lay.pieces[5].len(), 60);
        assert_eq!(lay.leaves.len(), 4);
        for (i, leaf) in lay.leaves.iter().enumerate() {
            assert_eq!(leaf.parent, i + 1);
            assert_eq!(leaf.start, 78 + i * 178);
            assert_eq!(leaf.seq, mono);
            assert_eq!(leaf.source, "template");
        }
        assert!(!lay.hor_snapped);
        assert_eq!(lay.period, 178);
    }

    #[test]
    fn layout_hor_snaps_own_boundaries_to_template_cuts() {
        let mono = random_seq(178, 31);
        let hor = mono.repeat(3); // 534-bp HOR unit
        let array = format!("{}{}", &mono[20..], hor.repeat(4));
        // Own decomposition cut 9 bp after a template cut, at HOR length.
        let first_cut = 158;
        let mut own = vec![array[..first_cut + 9].to_string()];
        let mut pos = first_cut + 9;
        while pos + 534 <= array.len() {
            own.push(array[pos..pos + 534].to_string());
            pos += 534;
        }
        own.push(array[pos..].to_string());
        let t = PhaseTemplate::new("t", &mono, "").unwrap();
        let lay = layout_from_template(&array, &own, 534, &t);
        assert!(lay.hor_snapped);
        assert_eq!(lay.period, 534);
        assert_eq!(lay.pieces.concat(), array);
        let lens: Vec<usize> = lay.pieces.iter().map(|p| p.len()).collect();
        assert_eq!(lens[0], first_cut);
        assert!(lens[1..lens.len() - 1].iter().all(|&x| x == 534), "{:?}", lens);
        // Every leaf is one whole monomer, including those inside flank pieces.
        assert!(lay.leaves.iter().all(|leaf| leaf.seq == mono));
        // The first leaf starts the first HOR piece; the left flank holds only
        // a partial monomer.
        assert_eq!((lay.leaves[0].parent, lay.leaves[0].start), (1, first_cut));
        // The partial HOR at the right end is whole monomers (the array ends at
        // a cut): it is a template_hor_partial monomer piece with 3 leaves, and
        // no leaf has a flank parent.
        let last = lay.pieces.len() - 1;
        assert_eq!(lay.sources[last], "template_hor_partial");
        assert_eq!(lay.leaves.iter().filter(|l| l.parent == last).count(), 3);
        assert!(lay.leaves.iter().all(|l| !lay.sources[l.parent].contains("flank")));
        assert_eq!(lay.leaves.len(), (array.len() - first_cut) / 178);
    }

    #[test]
    fn layout_hor_partial_units_split_from_partial_monomers() {
        // Partial HOR at both ends, each with a partial monomer at the array end.
        let mono = random_seq(178, 33);
        let hor = mono.repeat(3);
        let array = format!("{}{}{}{}", &mono[50..], mono.repeat(2), hor.repeat(3), &mono[..70]);
        let first_cut = 128;
        let hor_start = first_cut + 2 * 178;
        let mut own = vec![array[..hor_start + 5].to_string()];
        let mut pos = hor_start + 5;
        while pos + 534 <= array.len() {
            own.push(array[pos..pos + 534].to_string());
            pos += 534;
        }
        own.push(array[pos..].to_string());
        let t = PhaseTemplate::new("t", &mono, "").unwrap();
        let lay = layout_from_template(&array, &own, 534, &t);
        assert!(lay.hor_snapped);
        assert_eq!(lay.pieces.concat(), array);
        assert_eq!(lay.sources.first().unwrap(), "template_left_flank");
        assert_eq!(lay.pieces[0].len(), first_cut);
        assert_eq!(lay.sources[1], "template_hor_partial");
        assert_eq!(lay.sources.last().unwrap(), "template_right_flank");
        assert_eq!(lay.pieces.last().unwrap().len(), 70);
        assert!(lay.leaves.iter().all(|l| !lay.sources[l.parent].contains("flank")), "{:?}", lay.sources);
        // Every leaf is a whole monomer and every whole monomer is a leaf.
        assert_eq!(lay.leaves.len(), (array.len() - first_cut - 70) / 178);
    }

    #[test]
    fn gap_leaves_take_own_cuts_inside_them() {
        let l = 113;
        let leaf = |start: usize, len: usize, source: &str| PhasedLeaf {
            parent: 1,
            start,
            seq: "A".repeat(len),
            source: source.to_string(),
        };
        let leaves = vec![leaf(0, 113, "template"), leaf(113, 600, "template_gap"), leaf(713, 113, "template")];
        // Own cuts: one too close to the gap start (dropped), three inside.
        let own = vec![120, 226, 339, 452, 700, 713];
        let seq = "A".repeat(826);
        let out = fill_gaps_with_own_cuts(leaves, &own, l, &seq);
        let got: Vec<(usize, usize, &str)> = out.iter().map(|x| (x.start, x.seq.len(), x.source.as_str())).collect();
        assert_eq!(
            got,
            vec![
                (0, 113, "template"),
                (113, 113, "own_in_gap"),
                (226, 113, "own_in_gap"),
                (339, 113, "own_in_gap"),
                (452, 261, "own_in_gap"),
                (713, 113, "template"),
            ]
        );
        // A gap with no own cut inside stays one template_gap leaf.
        let out = fill_gaps_with_own_cuts(vec![leaf(0, 400, "template_gap")], &[], l, &"A".repeat(400));
        assert_eq!(out[0].source, "template_gap");
    }

    #[test]
    fn layout_without_cuts_is_one_flank() {
        let t = PhaseTemplate::new("t", &random_seq(178, 41), "").unwrap();
        let other = random_seq(1000, 42);
        let lay = layout_from_template(&other, &[other.clone()], 1000, &t);
        assert_eq!(lay.sources, vec!["template_flank_no_cut"]);
        assert!(lay.leaves.is_empty());
    }

    #[test]
    fn build_templates_takes_phase_from_a_parent_of_compatible_length() {
        // V: full 178-bp monomer. M: V with a substitution every 14 bp
        // (score ~0.2 against V: related, but founds its own family).
        // D: V with a 40-bp deletion (138 bp), so it shares most k-mers with V.
        // V must take its phase from M (same length), not from D, whose
        // 138-bp lattice would shift V's cut.
        let v = random_seq(178, 71);
        let mut m: Vec<u8> = v.clone().into_bytes();
        for i in (5..178).step_by(14) {
            m[i] = if m[i] == b'A' { b'C' } else { b'A' };
        }
        let m = String::from_utf8(m).unwrap();
        let d = format!("{}{}", &v[..70], &v[110..]);
        let mk = |id: &str, s: &str, support| TemplateCandidate { array_id: id.to_string(), seq: s.to_string(), support };
        let set = build_templates(
            vec![mk("m", &m, 100), mk("d", &d, 50), mk("v", &v, 30)],
            DEFAULT_MIN_TEMPLATE_SCORE,
            DEFAULT_FAMILY_SCORE,
        )
        .unwrap();
        let ids: Vec<(String, String)> = set.templates.iter().map(|t| (t.id.clone(), t.description.clone())).collect();
        assert_eq!(set.len(), 3, "{:?}", ids);
        let fam_v = set.templates.iter().find(|t| t.description.contains("seed=v")).unwrap();
        assert!(fam_v.description.contains("phase_from=fam1"), "{:?}", ids);
        assert_eq!(fam_v.seq, v, "V must keep M's position 0 (no rotation)");
    }

    #[test]
    fn inherited_phase_survives_few_shared_kmers() {
        // A rotated, reverse-complemented variant sharing only a handful of
        // 11-mers with the parent is still rotated exactly to its phase.
        let mono = random_seq(178, 81);
        let mut far: Vec<u8> = mono.clone().into_bytes();
        for i in (2..178).step_by(13) {
            far[i] = if far[i] == b'G' { b'T' } else { b'G' };
        }
        let far = String::from_utf8(far).unwrap();
        let far_rot = get_revcomp(&format!("{}{}", &far[77..], &far[..77]));
        let mk = |id: &str, s: &str, support| TemplateCandidate { array_id: id.to_string(), seq: s.to_string(), support };
        let set = build_templates(vec![mk("a", &mono, 10), mk("b", &far_rot, 5)], DEFAULT_MIN_TEMPLATE_SCORE, DEFAULT_FAMILY_SCORE).unwrap();
        assert_eq!(set.len(), 2);
        assert_eq!(set.templates[1].seq, far);
    }

    #[test]
    fn build_templates_is_order_independent_and_inherits_phase() {
        let mono = random_seq(178, 51);
        // Close variant (~3% diverged): joins fam1.
        let mut close: Vec<u8> = mono.clone().into_bytes();
        for i in (0..178).step_by(37) {
            close[i] = if close[i] == b'A' { b'C' } else { b'A' };
        }
        let close = String::from_utf8(close).unwrap();
        // Diverged variant (one substitution every 12 bp: ~8%, score ~0.08),
        // rotated by 60 and reverse-complemented: founds fam2 but must be
        // phased to fam1's position 0.
        let mut far: Vec<u8> = mono.clone().into_bytes();
        for i in (3..178).step_by(12) {
            far[i] = if far[i] == b'G' { b'T' } else { b'G' };
        }
        let far = String::from_utf8(far).unwrap();
        let far_rot = get_revcomp(&format!("{}{}", &far[60..], &far[..60]));
        let other = random_seq(171, 52);

        let mk = |id: &str, s: &str, support| TemplateCandidate {
            array_id: id.to_string(),
            seq: s.to_string(),
            support,
        };
        let cands = vec![
            mk("r3", &far_rot, 20),
            mk("r1", &mono, 50),
            mk("r4", &other, 10),
            mk("r2", &close, 30),
        ];
        let mut rev = cands.clone();
        rev.reverse();
        let a = build_templates(cands, DEFAULT_MIN_TEMPLATE_SCORE, DEFAULT_FAMILY_SCORE).unwrap();
        let b = build_templates(rev, DEFAULT_MIN_TEMPLATE_SCORE, DEFAULT_FAMILY_SCORE).unwrap();
        let ids = |s: &TemplateSet| s.templates.iter().map(|t| (t.id.clone(), t.seq.clone())).collect::<Vec<_>>();
        assert_eq!(ids(&a), ids(&b));
        assert_eq!(a.len(), 3, "{:?}", ids(&a));
        assert_eq!(a.templates[0].seq, mono);
        assert!(a.templates[0].description.contains("seed=r1"));
        // fam2 is the diverged variant on fam1's strand and phase.
        assert_eq!(a.templates[1].seq, far);
        assert!(a.templates[1].description.contains("phase_from=fam1"));
        assert_eq!(a.templates[2].seq, other);
        assert!(a.templates[2].description.contains("phase_from=-"));
    }

    #[test]
    fn two_strand_phase_cuts_recover_micro_inversion_at_exact_position_zero() {
        // 58 forward monomers + 2 inverted monomers (~3.3% off-strand, below
        // the 5% whole-array kmer_inverted threshold) must all be cut at
        // exact template position 0, with the two inverted units tagged
        // `template_rc`.
        let mono = random_seq(178, 91);
        let mono_rc = get_revcomp(&mono);
        let t = PhaseTemplate::new("cen", &mono, "").unwrap();
        let mut array = String::with_capacity(60 * 178);
        for k in 0..60 {
            if k == 24 || k == 25 {
                array.push_str(&mono_rc);
            } else {
                array.push_str(&mono);
            }
        }
        let lay = layout_from_template_two_strands(&array, std::slice::from_ref(&array), 178, &t);
        assert_eq!(lay.leaves.len(), 60, "all 60 monomers (58 fwd + 2 rev) must be cut");
        for (k, leaf) in lay.leaves.iter().enumerate() {
            assert_eq!(leaf.start, k * 178, "monomer {} drifted from exact phase 0", k);
            assert_eq!(leaf.seq.len(), 178);
            if k == 24 || k == 25 {
                assert_eq!(leaf.source, "template_rc");
                assert_eq!(leaf.seq, mono_rc);
            } else {
                assert_eq!(leaf.source, "template");
                assert_eq!(leaf.seq, mono);
            }
        }
    }

    #[test]
    fn two_strand_phase_cuts_obey_revcomp_reflection_and_preserve_single_strand() {
        let mono = random_seq(171, 92);
        let mono_rc = get_revcomp(&mono);
        let t = PhaseTemplate::new("alpha", &mono, "").unwrap();

        // Pure single-strand array: exact agreement with one-strand phase_cuts.
        let fwd_only = format!("{}{}{}", &mono[70..], mono.repeat(12), &mono[..45]);
        assert_eq!(
            t.phase_cuts_two_strands(fwd_only.as_bytes()),
            t.phase_cuts(fwd_only.as_bytes()),
        );

        // Mixed array with flanks and an inverted block: cuts on revcomp(seq)
        // must be the exact mirror `n - c` of cuts on seq.
        let mixed = format!(
            "{}{}{}{}{}",
            &mono[90..],
            mono.repeat(5),
            mono_rc.repeat(3),
            mono.repeat(4),
            &mono[..53],
        );
        let mixed_rc = get_revcomp(&mixed);
        let n = mixed.len();
        let cuts_fwd = t.phase_cuts_two_strands(mixed.as_bytes());
        let cuts_rc = t.phase_cuts_two_strands(mixed_rc.as_bytes());
        let reflected: Vec<usize> = cuts_rc.iter().rev().map(|&c| n - c).collect();
        assert_eq!(cuts_fwd.len(), 13, "{:?}", cuts_fwd);
        assert_eq!(cuts_fwd, reflected, "dihedral reflection symmetry violated");
    }
}
