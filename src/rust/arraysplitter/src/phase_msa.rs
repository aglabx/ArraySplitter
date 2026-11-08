//! MSA phase model: a family template is a star-MSA consensus of monomers,
//! and every monomer is placed on it by a gapped alignment. Identical
//! monomers are the special case of high identity; monomers of a
//! heterogeneous HOR (up to ~45% apart, with indels) are placed the same way.

use crate::align::{fit, fit_cost, global_columns, MAX_ALIGN_LEN};
use crate::phase_template::{PhaseTemplate, TemplateSet};
use triple_accel::levenshtein_exp;

/// Placement of one unit on a circular template.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Placement {
    /// 1 - edit distance / unit length.
    pub identity: f64,
    /// Boundary of the unit aligned to a template position 0 (0..=len),
    /// `None` when the aligned stretch of the template holds no position 0.
    pub cut: Option<usize>,
}

/// Align all of `unit` to the circular template `t` (fitting alignment into
/// enough copies of `t` that any placement holds a whole period).
pub fn place(unit: &[u8], t: &[u8]) -> Option<Placement> {
    let l = t.len();
    if unit.is_empty() || l == 0 || unit.len() > MAX_ALIGN_LEN {
        return None;
    }
    let copies = unit.len() / l + 3;
    let text: Vec<u8> = t.iter().copied().cycle().take(copies * l).collect();
    let f = fit(unit, &text)?;
    let identity = 1.0 - f.cost as f64 / unit.len() as f64;
    let first = (f.start + l - 1) / l * l; // first multiple of l >= start
    let cut = if first <= f.end { f.query_at(first) } else { None };
    Some(Placement { identity, cut })
}

/// Star-MSA consensus of the leaves of one array: leaves within 0.8-1.25x
/// of the median length (at most 60, evenly sampled) are aligned to their
/// medoid, the column majority (a gap majority drops the column) gives a
/// consensus, and a second round aligns them to that consensus. `None` with
/// fewer than 3 usable leaves.
pub fn star_consensus(leaves: &[&str]) -> Option<String> {
    let mut lens: Vec<usize> = leaves.iter().map(|s| s.len()).collect();
    lens.sort_unstable();
    let med = *lens.get(lens.len() / 2)?;
    if med == 0 || med > MAX_ALIGN_LEN {
        return None;
    }
    let near: Vec<&[u8]> = leaves
        .iter()
        .map(|s| s.as_bytes())
        .filter(|s| s.len() * 5 >= med * 4 && s.len() * 4 <= med * 5)
        .collect();
    if near.len() < 3 {
        return None;
    }
    let step = (near.len() / 60).max(1);
    let sample: Vec<&[u8]> = near.iter().step_by(step).take(60).copied().collect();
    let mstep = (sample.len() / 20).max(1);
    let msample: Vec<&[u8]> = sample.iter().step_by(mstep).take(20).copied().collect();
    let medoid = msample
        .iter()
        .enumerate()
        .min_by_key(|(i, a)| (msample.iter().map(|b| levenshtein_exp(a, b) as u64).sum::<u64>(), *i))
        .map(|(_, a)| a.to_vec())?;
    let mut reference = medoid;
    for _round in 0..2 {
        let mut counts = vec![[0u32; 5]; reference.len()]; // A C G T gap
        for leaf in &sample {
            let cols = global_columns(&reference, leaf)?;
            for (c, b) in counts.iter_mut().zip(cols) {
                let k = match b {
                    Some(b'A') => 0,
                    Some(b'C') => 1,
                    Some(b'G') => 2,
                    Some(b'T') => 3,
                    Some(_) => continue,
                    None => 4,
                };
                c[k] += 1;
            }
        }
        let next: Vec<u8> = counts
            .iter()
            .filter_map(|c| {
                let (k, _) = c.iter().enumerate().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(&a.0)))?;
                if k == 4 { None } else { Some(b"ACGT"[k]) }
            })
            .collect();
        if next.is_empty() {
            return None;
        }
        reference = next;
    }
    String::from_utf8(reference).ok()
}

/// Lowest identity for placing one monomer (random 113-bp units reach at
/// most 0.566; copies 45% diverged with indels have p01 0.584).
pub const MIN_LEAF_IDENTITY: f64 = 0.60;
/// Lowest identity of an array consensus to a family template for the array
/// to be cut at it, and for a new family to take its phase from it.
pub const MIN_ARRAY_IDENTITY: f64 = 0.62;
/// Identity at which a candidate joins an existing family instead of founding one.
pub const JOIN_IDENTITY: f64 = 0.75;

/// Identity of the best fitting placement of `unit` on the circular `t`
/// (no traceback), or None.
pub fn place_identity(unit: &[u8], t: &[u8]) -> Option<f64> {
    let l = t.len();
    if unit.is_empty() || l == 0 || unit.len() > MAX_ALIGN_LEN {
        return None;
    }
    let copies = unit.len() / l + 3;
    let text: Vec<u8> = t.iter().copied().cycle().take(copies * l).collect();
    fit_cost(unit, &text).map(|c| 1.0 - c as f64 / unit.len() as f64)
}

/// Best placement of `unit` on `t` over both strands:
/// (identity, reverse, rotation) where rotating the oriented unit by
/// `rotation` puts template position 0 at its start.
pub fn circular_match(unit: &str, t: &str) -> Option<(f64, bool, usize)> {
    let fwd = place(unit.as_bytes(), t.as_bytes());
    let rc = crate::sequence::get_revcomp(unit);
    let rev = place(rc.as_bytes(), t.as_bytes());
    let pick = |p: Option<Placement>, r: bool| p.map(|p| (p.identity, r, p.cut.unwrap_or(0) % unit.len().max(1)));
    match (pick(fwd, false), pick(rev, true)) {
        (Some(a), Some(b)) => Some(if b.0 > a.0 { b } else { a }),
        (a, b) => a.or(b),
    }
}

/// Lengths compatible for one family (0.8-1.25x).
pub fn compatible(a: usize, b: usize) -> bool {
    a * 5 >= b * 4 && a * 4 <= b * 5
}

/// One array's contribution to automatic MSA templates.
#[derive(Debug, Clone)]
pub struct MsaCandidate {
    pub array_id: String,
    /// Star-MSA consensus of the array's own leaves (canonical strand).
    pub consensus: String,
    pub support: usize,
    /// Monomer types of the array ([`monomer_centers`]), canonical strand;
    /// they become phased variants of the family.
    pub centers: Vec<String>,
}

/// Most variants a family keeps.
pub const MAX_VARIANTS: usize = 16;

/// Monomer types of one array: leaves within 0.8-1.25x of the median length
/// (at most 200, evenly sampled) are taken in order, and a leaf founds a new
/// type when it is below 0.80 identity to every type so far (at most
/// `max_centers`). Each type is the star-MSA consensus of the leaves nearest to
/// it (the leaf itself with fewer than 3).
pub fn monomer_centers(leaves: &[&str], max_centers: usize) -> Vec<String> {
    let mut lens: Vec<usize> = leaves.iter().map(|s| s.len()).collect();
    lens.sort_unstable();
    let med = match lens.get(lens.len() / 2) {
        Some(&m) if m > 0 && m <= MAX_ALIGN_LEN => m,
        _ => return Vec::new(),
    };
    let near: Vec<&str> = leaves.iter().copied().filter(|s| s.len() * 5 >= med * 4 && s.len() * 4 <= med * 5).collect();
    let step = (near.len() / 200).max(1);
    let sample: Vec<&str> = near.iter().step_by(step).take(200).copied().collect();
    let ident = |a: &str, b: &str| 1.0 - levenshtein_exp(a.as_bytes(), b.as_bytes()) as f64 / a.len().max(b.len()).max(1) as f64;
    let mut seeds: Vec<&str> = Vec::new();
    for &leaf in &sample {
        if seeds.len() >= max_centers {
            break;
        }
        if seeds.iter().all(|c| ident(leaf, c) < 0.80) {
            seeds.push(leaf);
        }
    }
    let mut members: Vec<Vec<&str>> = vec![Vec::new(); seeds.len()];
    for &leaf in &sample {
        if let Some((k, _)) = seeds
            .iter()
            .enumerate()
            .map(|(k, c)| (k, ident(leaf, c)))
            .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap().then(b.0.cmp(&a.0)))
        {
            members[k].push(leaf);
        }
    }
    seeds
        .iter()
        .zip(members)
        .map(|(seed, m)| if m.len() >= 3 { star_consensus(&m).unwrap_or_else(|| seed.to_string()) } else { seed.to_string() })
        .collect()
}

/// Add `units` (canonical-strand monomer types of one array) to family `fi`
/// as phased variants: each is oriented and rotated to the family's position 0
/// by its best circular alignment to the family template (kept at identity >=
/// MIN_LEAF_IDENTITY), and skipped when a variant at >= 0.85 identity exists.
fn add_variants(set: &mut TemplateSet, fi: usize, units: &[String]) {
    for u in units {
        if set.templates[fi].variants.len() >= MAX_VARIANTS {
            return;
        }
        let (id, reverse, rot) = match circular_match(u, &set.templates[fi].seq) {
            Some(m) => m,
            None => continue,
        };
        if id < MIN_LEAF_IDENTITY || u.len() < 22 {
            continue;
        }
        let o = if reverse { crate::sequence::get_revcomp(u) } else { u.clone() };
        let phased = format!("{}{}", &o[rot..], &o[..rot]);
        let dup = set.templates[fi]
            .all_variants()
            .iter()
            .any(|v| place_identity(phased.as_bytes(), v).map_or(false, |x| x >= 0.85));
        if !dup {
            set.templates[fi].variants.push(phased);
        }
    }
}

/// Up to `k` templates passing `keep`, ranked by shared 11-mers with `seq`
/// (either strand); when none shares an 11-mer (diverged monomers), by shared
/// 7-mers, which survive ~45% divergence.
pub fn shortlist<F: Fn(&PhaseTemplate) -> bool>(seq: &str, set: &TemplateSet, keep: F, k: usize) -> Vec<usize> {
    let idx: Vec<usize> = set.ranked_where(seq, &keep).iter().take(k).map(|m| m.template_idx).collect();
    if !idx.is_empty() {
        return idx;
    }
    let mut u7: Vec<u16> = kmer7_codes(seq.as_bytes());
    u7.extend(kmer7_codes(crate::sequence::get_revcomp(seq).as_bytes()));
    let mut scored: Vec<(usize, usize)> = (0..set.len())
        .filter(|&i| keep(&set.templates[i]))
        .filter_map(|i| {
            let bits = kmer7_bits(set.templates[i].seq.as_bytes());
            let n = u7.iter().filter(|&&c| bits[c as usize]).count();
            if n > 0 { Some((i, n)) } else { None }
        })
        .collect();
    scored.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    scored.into_iter().take(k).map(|x| x.0).collect()
}

/// Minimum support (leaves of the seed array) of an automatic family for it
/// to be a descent target; templates without `support=` (user-given) qualify.
pub const DESCENT_MIN_SUPPORT: usize = 5;
/// The own leaf period must be k template lengths (k >= 2): one unit within
/// this fraction of the template length.
pub const DESCENT_MULTIPLE_TOLERANCE: f64 = 0.04;
/// The sample must align at least this much cheaper per base (in edits) than
/// the same sample shuffled.
pub const DESCENT_MIN_GAIN: f64 = 0.08;

pub(crate) fn support_of(t: &PhaseTemplate) -> Option<usize> {
    t.description.split_whitespace().find_map(|w| w.strip_prefix("support=")).and_then(|v| v.parse().ok())
}

/// Deterministic shuffle (xorshift, fixed seed): same composition, no order.
pub(crate) fn shuffled(s: &[u8]) -> Vec<u8> {
    let mut v = s.to_vec();
    let mut x: u64 = 0x9E3779B97F4A7C15 ^ s.len() as u64;
    for i in (1..v.len()).rev() {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        v.swap(i, (x % (i as u64 + 1)) as usize);
    }
    v
}

/// Descent to a finer level, when the array's own decomposition stopped at
/// a HOR made of a known family's monomers (a few copies of diverged
/// monomers). A family template qualifies when
/// 1. the own leaf period is a whole number k >= 2 of its length (one unit
///    within 4% of it),
/// 2. the family is supported (>= 5 leaves of its seed array, or user-given),
/// 3. a sample window of `seq` (canonical strand) aligns to it, on either
///    strand, with at least 60% aligned (not spacer), aligned identity >= 0.60,
///    and a cost per base at least 0.08 below the same window shuffled (a
///    short template explains anything a little better than chance; the null
///    measures how much).
/// The shortest qualifying template wins (the finest level). Returns
/// (template index, reverse, aligned identity).
pub fn find_descent(seq: &str, leaf_period: usize, set: &TemplateSet) -> Option<(usize, bool, f64)> {
    let max_len = leaf_period * 10 / 18;
    if max_len < 22 || set.is_empty() {
        return None;
    }
    let keep = |t: &PhaseTemplate| {
        let l = t.len();
        if l < 22 || l > max_len {
            return false;
        }
        // k units of length l make the own leaf: |P/k - l| <= 4% of l. (For
        // large k almost any P has such a k; there the null test decides.)
        let k = ((leaf_period as f64) / (l as f64)).round();
        if k < 2.0 || ((leaf_period as f64 / k) - l as f64).abs() > DESCENT_MULTIPLE_TOLERANCE * l as f64 {
            return false;
        }
        support_of(t).map_or(true, |n| n >= DESCENT_MIN_SUPPORT)
    };
    let cands = shortlist(seq, set, keep, 3);
    if cands.is_empty() {
        return None;
    }
    let w = seq.len().min(3 * leaf_period + 2 * max_len).min(20_000);
    let fwd = &seq.as_bytes()[..w];
    let rc_full = crate::sequence::get_revcomp(seq);
    let rev = &rc_full.as_bytes()[..w];
    let null = shuffled(fwd);
    let mut best: Option<(usize, usize, bool, f64)> = None; // (len, idx, reverse, identity)
    for i in cands {
        let t = set.templates[i].seq.as_bytes();
        let mix = set.templates[i].all_variants();
        let pick = [(false, fwd), (true, rev)]
            .into_iter()
            .filter_map(|(r, s)| crate::periodic::wrap_align_family(s, &mix).map(|(a, used)| (r, a, used)))
            .min_by_key(|(_, a, _)| a.cost);
        let (r, a, used_mix) = match pick {
            Some(p) => p,
            None => continue,
        };
        // The null is aligned the way the sample was: single template, or mixture.
        let null_mix: Vec<&[u8]> = if used_mix { mix.clone() } else { mix[..1].to_vec() };
        let cov = 1.0 - a.spacer_bases() as f64 / w as f64;
        let id = a.aligned_identity();
        if cov < 0.6 || id < MIN_LEAF_IDENTITY {
            continue;
        }
        let real = a.cost as f64 / 100.0 / w as f64;
        let null_cost = match crate::periodic::wrap_align_mix(&null, &null_mix) {
            Some(n) => n.cost as f64 / 100.0 / w as f64,
            None => continue,
        };
        if null_cost - real < DESCENT_MIN_GAIN {
            continue;
        }
        let c = (t.len(), i, r, id);
        let better = match best {
            None => true,
            Some(b) => c.0 < b.0 || (c.0 == b.0 && c.3 > b.3),
        };
        if better {
            best = Some(c);
        }
    }
    best.map(|(_, i, r, id)| (i, r, id))
}

/// Best family for `unit` among templates of compatible length: the 8 with
/// most shared 11-mers are aligned (all compatible ones when none shares an
/// 11-mer, as in a heterogeneous HOR), and the highest identity wins (ties:
/// lower index). Returns (template index, identity, reverse, rotation).
pub fn best_family(unit: &str, set: &TemplateSet, only_compatible: bool) -> Option<(usize, f64, bool, usize)> {
    let l = unit.len();
    let idx = shortlist(unit, set, |t: &PhaseTemplate| !only_compatible || compatible(l, t.len()), 8);
    // Identity of every shortlisted template on both strands without the
    // traceback; the full alignment (for the rotation) only for the best.
    let rc = crate::sequence::get_revcomp(unit);
    let best = idx
        .into_iter()
        .filter_map(|i| {
            let t = set.templates[i].seq.as_bytes();
            let f = place_identity(unit.as_bytes(), t);
            let r = place_identity(rc.as_bytes(), t);
            match (f, r) {
                (Some(a), Some(b)) if b > a => Some((i, b)),
                (Some(a), _) => Some((i, a)),
                (None, Some(b)) => Some((i, b)),
                _ => None,
            }
        })
        .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap().then(b.0.cmp(&a.0)))?;
    circular_match(unit, &set.templates[best.0].seq).map(|(id, r, rot)| (best.0, id, r, rot))
}

fn kmer7_codes(seq: &[u8]) -> Vec<u16> {
    let mut out = Vec::with_capacity(seq.len());
    let (mut code, mut valid) = (0u16, 0usize);
    for &b in seq {
        let v = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                valid = 0;
                continue;
            }
        };
        code = ((code << 2) | v) & 0x3FFF;
        valid += 1;
        if valid >= 7 {
            out.push(code);
        }
    }
    out
}

/// 7-mers of a circular template as a 4^7 bitset.
fn kmer7_bits(t: &[u8]) -> Vec<bool> {
    let mut bits = vec![false; 1 << 14];
    let circ: Vec<u8> = t.iter().chain(t.iter().take(6)).copied().collect();
    for c in kmer7_codes(&circ) {
        bits[c as usize] = true;
    }
    bits
}

/// Result of [`build_msa_templates`].
pub struct MsaBuild {
    pub set: TemplateSet,
    /// Candidates beyond the `max_candidates` cap (lowest support).
    pub capped: usize,
    /// Would-be founders that cannot be indexed (no unique 11-mer, < 22 bp).
    pub unusable: usize,
}

/// Families from array consensuses, largest support first (ties by id), at
/// most `max_candidates` of them. A candidate joins the best
/// compatible-length family at JOIN_IDENTITY; otherwise it founds one,
/// oriented and rotated to the closest family (compatible length first) when
/// that is at least MIN_ARRAY_IDENTITY.
pub fn build_msa_templates(cands: Vec<MsaCandidate>, max_candidates: usize) -> MsaBuild {
    extend_msa_templates(TemplateSet::default(), cands, max_candidates)
}

/// As [`build_msa_templates`], adding to existing families (e.g. those the
/// k-mer expert built from homogeneous arrays), so new families take their
/// phase from the closest existing one.
pub fn extend_msa_templates(initial: TemplateSet, mut cands: Vec<MsaCandidate>, max_candidates: usize) -> MsaBuild {
    cands.sort_by(|a, b| b.support.cmp(&a.support).then(a.array_id.cmp(&b.array_id)));
    let capped = cands.len().saturating_sub(max_candidates);
    cands.truncate(max_candidates);
    let mut set = initial;
    let mut unusable = 0usize;
    for c in cands {
        let compat = best_family(&c.consensus, &set, true);
        if let Some((fi, id, _, _)) = compat {
            if id >= JOIN_IDENTITY {
                // Variants only when monomer types were collected (opt-in).
                if !c.centers.is_empty() {
                    let mut units = vec![c.consensus.clone()];
                    units.extend(c.centers.iter().cloned());
                    add_variants(&mut set, fi, &units);
                }
                continue;
            }
        }
        let parent = compat
            .filter(|m| m.1 >= MIN_ARRAY_IDENTITY)
            .or_else(|| best_family(&c.consensus, &set, false).filter(|m| m.1 >= MIN_ARRAY_IDENTITY));
        let (seq, from) = match parent {
            Some((i, _, reverse, rot)) => {
                let o = if reverse { crate::sequence::get_revcomp(&c.consensus) } else { c.consensus.clone() };
                (format!("{}{}", &o[rot..], &o[..rot]), set.templates[i].id.clone())
            }
            None => (c.consensus.clone(), "-".to_string()),
        };
        let id = format!("fam{}", set.len() + 1);
        let desc = format!("seed={} support={} len={} phase_from={} model=msa", c.array_id, c.support, seq.len(), from);
        match PhaseTemplate::new(&id, &seq, &desc) {
            Ok(t) => {
                set.push(t).expect("generated family ids are unique");
                let fi = set.len() - 1;
                add_variants(&mut set, fi, &c.centers);
            }
            Err(_) => unusable += 1,
        }
    }
    MsaBuild { set, capped, unusable }
}

/// Cut positions in `seq` (template strand) at template position 0: each
/// own leaf `[s, e)` (0.5-2x the template length) is placed on the template
/// and, at MIN_LEAF_IDENTITY or more, gives the cut at the position aligned
/// to template position 0. Cuts closer than half a template length keep the
/// better-placed one. Returns sorted cuts and, per cut, the identity of the
/// leaf that placed it.
pub fn msa_cuts(seq: &[u8], leaves: &[(usize, usize)], t: &[u8]) -> Vec<(usize, f64)> {
    let l = t.len();
    let mut raw: Vec<(usize, f64)> = Vec::new();
    for &(s, e) in leaves {
        let n = e - s;
        if n * 2 < l || n > 2 * l {
            continue;
        }
        if let Some(p) = place(&seq[s..e], t) {
            if p.identity >= MIN_LEAF_IDENTITY {
                if let Some(c) = p.cut {
                    raw.push((s + c, p.identity));
                }
            }
        }
    }
    raw.sort_by_key(|x| x.0);
    let mut out: Vec<(usize, f64)> = Vec::new();
    for (c, id) in raw {
        if let Some(last) = out.last_mut() {
            if c < last.0 + l / 2 {
                if id > last.1 {
                    *last = (c, id);
                }
                continue;
            }
        }
        out.push((c, id));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn seq(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
        }
        /// Substitutions, insertions, deletions at `rate` (per mille) each third.
        fn diverge(&mut self, s: &[u8], rate: usize) -> Vec<u8> {
            let mut out = Vec::with_capacity(s.len() + 10);
            for &b in s {
                let r = self.below(1000);
                if r < rate / 3 {
                    continue; // deletion
                }
                if r < 2 * rate / 3 {
                    out.push(b"ACGT"[self.below(4)]); // insertion before
                }
                if self.below(1000) < rate / 3 {
                    let mut nb = b"ACGT"[self.below(4)];
                    while nb == b {
                        nb = b"ACGT"[self.below(4)];
                    }
                    out.push(nb);
                } else {
                    out.push(b);
                }
            }
            out
        }
    }

    #[test]
    fn star_consensus_recovers_the_centre_of_diverged_copies() {
        let mut rng = Rng(11);
        let t = rng.seq(113);
        let copies: Vec<String> = (0..40).map(|_| String::from_utf8(rng.diverge(&t, 300)).unwrap()).collect();
        let refs: Vec<&str> = copies.iter().map(|s| s.as_str()).collect();
        let c = star_consensus(&refs).unwrap();
        let id = place(c.as_bytes(), &t).unwrap().identity;
        let single = place(copies[0].as_bytes(), &t).unwrap().identity;
        assert!(id > 0.9 && id > single, "consensus identity {:.3}, one copy {:.3}", id, single);
    }

    #[test]
    fn msa_cuts_put_every_diverged_monomer_at_template_zero() {
        // 30 monomers, each a 30%-diverged copy of T (subs + indels), cut by
        // their own boundaries 40 bp into the monomer. Every cut must land
        // on a true monomer start (where each copy begins), within 2 bp.
        let mut rng = Rng(12);
        let t = rng.seq(113);
        let mut seq = Vec::new();
        let mut starts = Vec::new();
        for _ in 0..30 {
            starts.push(seq.len());
            seq.extend(rng.diverge(&t, 300));
        }
        let mut own: Vec<(usize, usize)> = Vec::new();
        let mut prev = 40usize;
        for w in starts.windows(2).skip(1) {
            let b = w[1] + 40;
            own.push((prev, b.min(seq.len())));
            prev = b;
        }
        let cuts = msa_cuts(&seq, &own, &t);
        assert!(cuts.len() >= 26, "{} cuts", cuts.len());
        for (c, _) in &cuts {
            let d = starts.iter().map(|&s| (s as isize - *c as isize).abs()).min().unwrap();
            assert!(d <= 2, "cut {} is {} bp from a monomer start", c, d);
        }
    }

    #[test]
    fn templates_share_one_phase_across_rotated_diverged_families() {
        let mut rng = Rng(13);
        let t = rng.seq(113);
        let a = String::from_utf8(rng.diverge(&t, 150)).unwrap();
        let b0 = String::from_utf8(rng.diverge(&t, 400)).unwrap();
        let rot = 50.min(b0.len() - 1);
        let b = crate::sequence::get_revcomp(&format!("{}{}", &b0[rot..], &b0[..rot]));
        let built = build_msa_templates(vec![
            MsaCandidate { array_id: "a".into(), consensus: a.clone(), support: 10, centers: Vec::new() },
            MsaCandidate { array_id: "b".into(), consensus: b, support: 5, centers: Vec::new() },
        ], 100);
        let fams = &built.set.templates;
        assert_eq!(fams.len(), 2, "{:?}", fams.iter().map(|t| &t.description).collect::<Vec<_>>());
        assert!(fams[1].description.contains("phase_from=fam1"));
        // fam2 starts where fam1 starts: its position 0 places at fam1's 0.
        let p = place(fams[1].seq.as_bytes(), fams[0].seq.as_bytes()).unwrap();
        let c = p.cut.unwrap();
        let l = fams[1].seq.len();
        assert!(c <= 2 || c + 2 >= l, "fam2 position 0 sits {} bp into fam1's frame", c);
    }

    #[test]
    fn best_family_finds_a_diverged_family_without_shared_11mers() {
        let mut rng = Rng(21);
        let t = rng.seq(113);
        let mut set = TemplateSet::default();
        for i in 0..40 {
            let decoy = String::from_utf8(rng.seq(113)).unwrap();
            set.push(PhaseTemplate::new(&format!("d{}", i), &decoy, "").unwrap()).unwrap();
        }
        set.push(PhaseTemplate::new("true", std::str::from_utf8(&t).unwrap(), "").unwrap()).unwrap();
        // Diverge until no 11-mer is shared with the true template.
        let mut unit = rng.diverge(&t, 450);
        while !set.ranked_where(std::str::from_utf8(&unit).unwrap(), |x| x.id == "true").is_empty() {
            unit = rng.diverge(&t, 450);
        }
        let u = String::from_utf8(unit).unwrap();
        let (i, id, _, _) = best_family(&u, &set, true).unwrap();
        assert_eq!(set.templates[i].id, "true", "identity {:.3}", id);
    }

    #[test]
    fn no_descent_to_a_piece_of_the_monomer() {
        // CEN178-like reads (178-bp monomers, 2% noise) and a 56-bp template
        // cut from inside the monomer: 178 is not a whole number of 56-bp
        // units and the piece explains the array no better than chance.
        let mut rng = Rng(31);
        let mono = rng.seq(178);
        let mut arr = Vec::new();
        for _ in 0..60 {
            arr.extend(rng.diverge(&mono, 20));
        }
        let piece = String::from_utf8(mono[60..116].to_vec()).unwrap();
        let mut set = TemplateSet::default();
        set.push(PhaseTemplate::new("piece", &piece, "support=50").unwrap()).unwrap();
        let s = String::from_utf8(arr).unwrap();
        assert_eq!(find_descent(&s, 178, &set), None);
    }

    #[test]
    fn descent_needs_a_supported_family_and_a_whole_multiple() {
        // A 13-variant HOR of a 113-bp family (each variant ~30% away), 5 copies.
        let mut rng = Rng(32);
        let t = rng.seq(113);
        let variants: Vec<Vec<u8>> = (0..13).map(|_| rng.diverge(&t, 300)).collect();
        let mut arr = Vec::new();
        for _ in 0..5 {
            for v in &variants {
                arr.extend(rng.diverge(v, 10));
            }
        }
        let s = String::from_utf8(arr).unwrap();
        let hor = s.len() / 5;
        let ts = String::from_utf8(t).unwrap();
        let mut set = TemplateSet::default();
        set.push(PhaseTemplate::new("mono", &ts, "support=200").unwrap()).unwrap();
        assert!(find_descent(&s, hor, &set).is_some(), "13 x 113 ~ {} must descend", hor);
        // The same family seeded by 3 leaves only is not trusted.
        let mut weak = TemplateSet::default();
        weak.push(PhaseTemplate::new("mono", &ts, "seed=x support=3 len=113").unwrap()).unwrap();
        assert_eq!(find_descent(&s, hor, &weak), None);
        // A leaf period of 2.5 monomers is not a whole multiple: no descent.
        assert_eq!(find_descent(&s, 282, &set), None);
    }

    #[test]
    fn identity_baseline_random_vs_diverged() {
        // Calibration: identity of a placement for random units, and for
        // copies diverged by 20/30/45% (subs+indels).
        let mut rng = Rng(7);
        let t = rng.seq(113);
        let mut rnd: Vec<f64> = (0..200).map(|_| place(&rng.seq(113), &t).unwrap().identity).collect();
        rnd.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let mut report = format!("random: p50 {:.3} p99 {:.3} max {:.3}", rnd[100], rnd[198], rnd[199]);
        for rate in [200usize, 300, 450] {
            let mut v: Vec<f64> = (0..200).map(|_| place(&rng.diverge(&t, rate), &t).unwrap().identity).collect();
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            report += &format!(" | {}%: p01 {:.3} p50 {:.3}", rate / 10, v[2], v[100]);
        }
        eprintln!("{}", report);
    }
}
