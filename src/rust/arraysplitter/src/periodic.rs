//! Wrap-around alignment of a whole array to a periodic template.
//!
//! The phase of an array is a map from its positions onto the circle Z/LZ of
//! template coordinates. The optimal map is the alignment of the array to the
//! infinite periodic template T^inf (wrap-around dynamic programming,
//! Fischetti et al. 1993): one monotone path around the template circle.
//! - a cut is where the path crosses template boundary 0;
//! - a monomer is one turn of the path; divergence and indels are absorbed
//!   by the gapped alignment, so every monomer gets exactly one cut;
//! - a spacer state, cheaper per base than aligning random sequence but
//!   dearer than aligning a diverged monomer, takes non-template sequence
//!   (inserts inside composite HOR units, non-satellite read ends);
//! - the phase is global by construction: there is one boundary 0.
//! Cost is O(n L) time and n L bytes of traceback (arrays longer than
//! [`CHUNK`] are aligned in overlapping chunks; the phase is absolute, so
//! chunk cuts agree).

/// Costs in hundredths of an edit.
const MISMATCH: u32 = 100;
const GAP: u32 = 100;
/// Spacer cost per base: random sequence aligns at ~0.47-0.49 edits per base
/// to a template (identity 0.51-0.54), monomers 45% diverged at ~0.33-0.42.
const SPACER_BASE: u32 = 45;
/// Cost of entering the spacer state from an aligned position.
const SPACER_OPEN: u32 = 1000;
/// Arrays longer than this (or than ~200 MB of traceback) are aligned in chunks.
pub const CHUNK: usize = 60_000;
/// Longest template aligned (HOR-length templates are not cut by this expert).
pub const MAX_TEMPLATE: usize = 4000;

fn chunk_len(l: usize) -> usize {
    (200_000_000 / l.max(1)).min(CHUNK).max(8 * overlap_len(l))
}

fn overlap_len(l: usize) -> usize {
    (2 * l).max(2000)
}

/// One stretch of the alignment path.
#[derive(Debug, Clone, PartialEq)]
pub enum Segment {
    /// Aligned to the template from array position `start` to `end`
    /// (exclusive), with `edits` (in hundredths) along the way.
    Aligned { start: usize, end: usize, edits: u32 },
    /// Taken by the spacer state.
    Spacer { start: usize, end: usize },
}

/// Result of [`wrap_align`].
#[derive(Debug, Clone)]
pub struct WrapAlignment {
    /// Array positions where the path crosses template boundary 0, sorted.
    pub cuts: Vec<usize>,
    /// Variant of the turn that ended at each cut (0 for a single template).
    pub turn_variant: Vec<usize>,
    /// Aligned and spacer stretches in order; they tile the array.
    pub segments: Vec<Segment>,
    /// Total cost (hundredths of an edit).
    pub cost: u64,
}

impl WrapAlignment {
    /// Bases of the array taken by the spacer state.
    pub fn spacer_bases(&self) -> usize {
        self.segments
            .iter()
            .map(|s| match s {
                Segment::Spacer { start, end } => end - start,
                _ => 0,
            })
            .sum()
    }

    /// Identity of the aligned part: 1 - edits / aligned bases.
    pub fn aligned_identity(&self) -> f64 {
        let (mut bases, mut edits) = (0usize, 0u64);
        for s in &self.segments {
            if let Segment::Aligned { start, end, edits: e } = s {
                bases += end - start;
                edits += *e as u64;
            }
        }
        if bases == 0 { 0.0 } else { 1.0 - edits as f64 / 100.0 / bases as f64 }
    }
}

const FROM_DIAG: u8 = 0;
const FROM_UP: u8 = 1; // array base against a gap
const FROM_LEFT: u8 = 2; // template base against a gap
const FROM_SPACER: u8 = 3; // re-entry after spacer

/// Align `seq` to the periodic template `t` (free start and end phase; the
/// array may also start and end in the spacer state).
pub fn wrap_align(seq: &[u8], t: &[u8]) -> Option<WrapAlignment> {
    wrap_align_mix(seq, &[t])
}

/// Align `seq` to a family given as a mixture of phased variants: one cycle
/// per variant, all sharing the node "template position 0". At every turn the
/// path may enter any variant, so each monomer is aligned to its closest
/// variant; a single variant is the plain periodic template. Cuts are the
/// entries into the shared node; `turn_variant[k]` is the variant of the turn
/// that ended at `cuts[k]`.
pub fn wrap_align_mix(seq: &[u8], variants: &[&[u8]]) -> Option<WrapAlignment> {
    let n = seq.len();
    if n == 0 || variants.is_empty() || variants.iter().any(|v| v.len() < 2 || v.len() > MAX_TEMPLATE) {
        return None;
    }
    let total: usize = variants.iter().map(|v| v.len()).sum();
    if n > chunk_len(total) {
        return Some(wrap_align_chunked(seq, variants));
    }
    // State 0: the shared boundary 0. Variant v, boundary j (1..L_v-1):
    // base[v] + j - 1.
    let mut base = Vec::with_capacity(variants.len());
    let mut s_total = 1usize;
    for v in variants {
        base.push(s_total);
        s_total += v.len() - 1;
    }
    let mut var_of = vec![usize::MAX; s_total];
    let mut j_of = vec![0usize; s_total];
    for (vi, v) in variants.iter().enumerate() {
        for j in 1..v.len() {
            var_of[base[vi] + j - 1] = vi;
            j_of[base[vi] + j - 1] = j;
        }
    }
    let last = |vi: usize| base[vi] + variants[vi].len() - 2; // boundary L_v - 1
    let inf = u32::MAX / 4;
    let mut prev = vec![0u32; s_total];
    let mut cur = vec![inf; s_total];
    let mut tb = vec![FROM_SPACER; (n + 1) * s_total];
    let mut zsrc = vec![0u16; n + 1]; // variant entering state 0 by DIAG/LEFT
    let mut x_prev: u32 = 0;
    let mut x_from: Vec<u32> = vec![u32::MAX; n + 1];
    let cost = |a: u8, b: u8| if a == b { 0 } else { MISMATCH };
    for i in 1..=n {
        let b = seq[i - 1];
        let (mut sbest, mut vbest) = (0usize, prev[0]);
        for (k, &v) in prev.iter().enumerate() {
            if v < vbest {
                vbest = v;
                sbest = k;
            }
        }
        let stay = x_prev + SPACER_BASE;
        let open = vbest + SPACER_OPEN + SPACER_BASE;
        let x_cur = if stay <= open {
            x_from[i] = u32::MAX;
            stay
        } else {
            x_from[i] = sbest as u32;
            open
        };
        let row = i * s_total;
        // Shared node, without same-row deletions yet.
        {
            let mut best = (prev[0] + GAP, FROM_UP, 0u16);
            for (vi, v) in variants.iter().enumerate() {
                let d = prev[last(vi)] + cost(b, v[v.len() - 1]);
                if d < best.0 || (d == best.0 && best.1 != FROM_DIAG) {
                    best = (d, FROM_DIAG, vi as u16);
                }
            }
            if x_cur < best.0 {
                best = (x_cur, FROM_SPACER, 0);
            }
            cur[0] = best.0;
            tb[row] = best.1;
            zsrc[i] = best.2;
        }
        // Variant states in order: deletions from the previous boundary of
        // this row are taken as we go.
        for (vi, v) in variants.iter().enumerate() {
            for j in 1..v.len() {
                let k = base[vi] + j - 1;
                let pred = if j == 1 { 0 } else { k - 1 };
                let d = prev[pred] + cost(b, v[j - 1]);
                let u = prev[k] + GAP;
                let (mut val, mut dir) = if d <= u && d <= x_cur {
                    (d, FROM_DIAG)
                } else if u <= x_cur {
                    (u, FROM_UP)
                } else {
                    (x_cur, FROM_SPACER)
                };
                let l = cur[pred] + GAP;
                if l < val {
                    val = l;
                    dir = FROM_LEFT;
                }
                cur[k] = val;
                tb[row + k] = dir;
            }
        }
        // Deletions through the shared node, then once more around each cycle.
        let mut z_changed = false;
        for vi in 0..variants.len() {
            let l = cur[last(vi)] + GAP;
            if l < cur[0] {
                cur[0] = l;
                tb[row] = FROM_LEFT;
                zsrc[i] = vi as u16;
                z_changed = true;
            }
        }
        if z_changed {
            for (vi, v) in variants.iter().enumerate() {
                for j in 1..v.len() {
                    let k = base[vi] + j - 1;
                    let pred = if j == 1 { 0 } else { k - 1 };
                    let l = cur[pred] + GAP;
                    if l < cur[k] {
                        cur[k] = l;
                        tb[row + k] = FROM_LEFT;
                    } else if j > 1 {
                        break; // the chain from the shared node stopped improving
                    }
                }
            }
        }
        std::mem::swap(&mut prev, &mut cur);
        x_prev = x_cur;
    }

    let (mut kend, mut vend) = (0usize, prev[0]);
    for (k, &v) in prev.iter().enumerate() {
        if v < vend {
            vend = v;
            kend = k;
        }
    }
    let end_in_spacer = x_prev < vend;
    let total_cost = vend.min(x_prev) as u64;

    let mut cuts: Vec<(usize, usize)> = Vec::new();
    let mut i = n;
    let mut k = kend;
    let mut spacer = end_in_spacer;
    let mut seg_end = n;
    let mut segments_rev: Vec<Segment> = Vec::new();
    let mut edits: u32 = 0;
    while i > 0 {
        if spacer {
            let from = x_from[i];
            i -= 1;
            if from != u32::MAX {
                segments_rev.push(Segment::Spacer { start: i, end: seg_end });
                seg_end = i;
                spacer = false;
                k = from as usize;
                edits = 0;
            }
            continue;
        }
        let dir = tb[i * s_total + k];
        if dir == FROM_SPACER {
            segments_rev.push(Segment::Aligned { start: i, end: seg_end, edits });
            seg_end = i;
            spacer = true;
            edits = 0;
            continue;
        }
        if k == 0 {
            match dir {
                FROM_UP => {
                    edits += GAP;
                    i -= 1;
                }
                _ => {
                    let vi = zsrc[i] as usize;
                    let v = variants[vi];
                    cuts.push((i, vi));
                    if dir == FROM_DIAG {
                        edits += cost(seq[i - 1], v[v.len() - 1]);
                        i -= 1;
                    } else {
                        edits += GAP;
                    }
                    k = last(vi);
                }
            }
        } else {
            let (vi, j) = (var_of[k], j_of[k]);
            let pred = if j == 1 { 0 } else { k - 1 };
            match dir {
                FROM_DIAG => {
                    edits += cost(seq[i - 1], variants[vi][j - 1]);
                    i -= 1;
                    k = pred;
                }
                FROM_UP => {
                    edits += GAP;
                    i -= 1;
                }
                _ => {
                    edits += GAP;
                    k = pred;
                }
            }
        }
    }
    if spacer {
        segments_rev.push(Segment::Spacer { start: 0, end: seg_end });
    } else {
        segments_rev.push(Segment::Aligned { start: 0, end: seg_end, edits });
    }
    segments_rev.reverse();
    let segments: Vec<Segment> = segments_rev
        .into_iter()
        .filter(|s| match s {
            Segment::Aligned { start, end, .. } | Segment::Spacer { start, end } => end > start,
        })
        .collect();
    cuts.sort_unstable();
    cuts.dedup_by_key(|c| c.0);
    Some(WrapAlignment {
        cuts: cuts.iter().map(|c| c.0).collect(),
        turn_variant: cuts.iter().map(|c| c.1).collect(),
        segments,
        cost: total_cost,
    })
}

/// Share of the array taken by the spacer above which the mixture is tried.
pub const MIXTURE_TRIGGER: f64 = 0.20;
/// The mixture is kept only if it lowers the spacer share by this much.
pub const MIXTURE_MIN_GAIN: f64 = 0.10;

/// Cascade: align to the family's main template; only when more than
/// [`MIXTURE_TRIGGER`] of the array falls to the spacer (diverged variants a
/// single consensus does not reach) and the family has variants, align to the
/// mixture, and keep it if the spacer share drops by [`MIXTURE_MIN_GAIN`].
/// Returns the alignment and whether the mixture was used.
pub fn wrap_align_family(seq: &[u8], variants: &[&[u8]]) -> Option<(WrapAlignment, bool)> {
    let single = wrap_align_mix(seq, &variants[..1])?;
    if variants.len() < 2 || seq.is_empty() {
        return Some((single, false));
    }
    let share = |a: &WrapAlignment| a.spacer_bases() as f64 / seq.len() as f64;
    if share(&single) <= MIXTURE_TRIGGER {
        return Some((single, false));
    }
    match wrap_align_mix(seq, variants) {
        Some(mix) if share(&single) - share(&mix) >= MIXTURE_MIN_GAIN => Some((mix, true)),
        _ => Some((single, false)),
    }
}

/// Long arrays in overlapping chunks; each chunk keeps the cuts and
/// segments of its core (the overlap halves go to the neighbours).
fn wrap_align_chunked(seq: &[u8], variants: &[&[u8]]) -> WrapAlignment {
    let n = seq.len();
    let total: usize = variants.iter().map(|v| v.len()).sum();
    let longest = variants.iter().map(|v| v.len()).max().unwrap_or(1);
    let overlap = overlap_len(longest);
    let chunk = chunk_len(total);
    let step = chunk - overlap;
    let mut cuts = Vec::new();
    let mut turn_variant = Vec::new();
    let mut segments: Vec<Segment> = Vec::new();
    let mut cost = 0u64;
    let mut start = 0usize;
    while start < n {
        let end = (start + chunk).min(n);
        let core_lo = if start == 0 { 0 } else { start + overlap / 2 };
        let core_hi = if end == n { n } else { end - overlap / 2 };
        let a = wrap_align_mix(&seq[start..end], variants).expect("non-empty chunk");
        cost += a.cost;
        for (c, v) in a.cuts.iter().zip(&a.turn_variant) {
            let c = c + start;
            if c >= core_lo && c < core_hi.max(core_lo + 1) {
                cuts.push(c);
                turn_variant.push(*v);
            }
        }
        for s in a.segments {
            let (s0, s1, sp, e) = match s {
                Segment::Aligned { start: a0, end: a1, edits } => (a0 + start, a1 + start, false, edits),
                Segment::Spacer { start: a0, end: a1 } => (a0 + start, a1 + start, true, 0),
            };
            let (c0, c1) = (s0.max(core_lo), s1.min(core_hi));
            if c1 <= c0 {
                continue;
            }
            let part = ((e as u64) * (c1 - c0) as u64 / (s1 - s0).max(1) as u64) as u32;
            let seg = if sp { Segment::Spacer { start: c0, end: c1 } } else { Segment::Aligned { start: c0, end: c1, edits: part } };
            match (segments.last_mut(), &seg) {
                (Some(Segment::Aligned { end: pe, edits: pd, .. }), Segment::Aligned { start: s, end: e2, edits: d }) if *pe == *s => {
                    *pe = *e2;
                    *pd += *d;
                }
                (Some(Segment::Spacer { end: pe, .. }), Segment::Spacer { start: s, end: e2 }) if *pe == *s => {
                    *pe = *e2;
                }
                _ => segments.push(seg),
            }
        }
        if end == n {
            break;
        }
        start += step;
    }
    let mut pairs: Vec<(usize, usize)> = cuts.into_iter().zip(turn_variant).collect();
    pairs.sort_unstable();
    pairs.dedup_by_key(|c| c.0);
    WrapAlignment {
        cuts: pairs.iter().map(|c| c.0).collect(),
        turn_variant: pairs.iter().map(|c| c.1).collect(),
        segments,
        cost,
    }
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
        fn diverge(&mut self, s: &[u8], rate: usize) -> Vec<u8> {
            let mut out = Vec::new();
            for &b in s {
                let r = self.below(1000);
                if r < rate / 3 {
                    continue;
                }
                if r < 2 * rate / 3 {
                    out.push(b"ACGT"[self.below(4)]);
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

    fn near(cuts: &[usize], truth: &[usize], tol: usize) -> (usize, usize) {
        let hit = truth.iter().filter(|&&s| cuts.iter().any(|&c| (c as isize - s as isize).unsigned_abs() <= tol)).count();
        let extra = cuts.iter().filter(|&&c| !truth.iter().any(|&s| (c as isize - s as isize).unsigned_abs() <= tol)).count();
        (hit, extra)
    }

    #[test]
    fn exact_repeat_any_start_phase() {
        let mut rng = Rng(1);
        let t = rng.seq(113);
        let mut s: Vec<u8> = t[40..].to_vec();
        for _ in 0..10 {
            s.extend_from_slice(&t);
        }
        s.extend_from_slice(&t[..30]);
        let a = wrap_align(&s, &t).unwrap();
        let truth: Vec<usize> = (0..=10).map(|k| 73 + k * 113).collect();
        assert_eq!(a.cuts, truth);
        assert_eq!(a.cost, 0);
        assert_eq!(a.spacer_bases(), 0);
    }

    #[test]
    fn diverged_monomers_with_indels_get_one_cut_each() {
        // 40 copies, each 30% diverged (subs + indels) independently.
        let mut rng = Rng(2);
        let t = rng.seq(113);
        let mut s = Vec::new();
        let mut starts = Vec::new();
        for _ in 0..40 {
            starts.push(s.len());
            s.extend(rng.diverge(&t, 300));
        }
        let a = wrap_align(&s, &t).unwrap();
        let (hit, extra) = near(&a.cuts, &starts[1..], 3);
        assert!(hit >= 37 && extra <= 1, "hit {} of 39, extra {}", hit, extra);
        assert!(a.spacer_bases() * 20 < s.len(), "spacer {} of {}", a.spacer_bases(), s.len());
    }

    #[test]
    fn spacer_takes_non_template_inserts() {
        // Composite unit: 4 monomers + a 1000-bp insert, three times.
        let mut rng = Rng(3);
        let t = rng.seq(113);
        let mut s = Vec::new();
        let mut starts = Vec::new();
        let mut inserts = Vec::new();
        for _ in 0..3 {
            for _ in 0..4 {
                starts.push(s.len());
                s.extend(rng.diverge(&t, 200));
            }
            let a = s.len();
            s.extend(rng.seq(1000));
            inserts.push((a, s.len()));
        }
        let a = wrap_align(&s, &t).unwrap();
        // The inserts are spacer (at least 90% of each), the monomers are not.
        for &(i0, i1) in &inserts {
            let covered: usize = a.segments.iter().map(|g| match g {
                Segment::Spacer { start, end } => (*end).min(i1).saturating_sub((*start).max(i0)),
                _ => 0,
            }).sum();
            assert!(covered * 10 >= (i1 - i0) * 9, "insert {}-{} spacer {}", i0, i1, covered);
        }
        // Every monomer start after the first of a block is cut.
        let inner: Vec<usize> = starts.iter().copied().filter(|&p| !inserts.iter().any(|&(_, e)| e == p) && p > 0).collect();
        let (hit, _) = near(&a.cuts, &inner, 3);
        assert!(hit + 1 >= inner.len(), "hit {} of {}", hit, inner.len());
    }

    #[test]
    fn hor_of_diverged_monomers_descends_to_monomers() {
        // A 13-monomer HOR of distinct 30%-diverged variants, 5 copies (the
        // own decomposition stops at the HOR); the monomer template cuts
        // every monomer.
        let mut rng = Rng(4);
        let t = rng.seq(113);
        let variants: Vec<Vec<u8>> = (0..13).map(|_| rng.diverge(&t, 300)).collect();
        let mut s = Vec::new();
        let mut starts = Vec::new();
        for _ in 0..5 {
            for v in &variants {
                starts.push(s.len());
                let mut c = v.clone();
                // 1% copy noise
                for x in c.iter_mut() {
                    if rng.below(100) == 0 {
                        *x = b"ACGT"[rng.below(4)];
                    }
                }
                s.extend(c);
            }
        }
        let a = wrap_align(&s, &t).unwrap();
        let (hit, extra) = near(&a.cuts, &starts[1..], 3);
        assert!(hit * 100 >= (starts.len() - 1) * 93 && extra <= 2, "hit {} of {}, extra {}", hit, starts.len() - 1, extra);
    }

    #[test]
    fn mixture_of_variants_covers_a_heterogeneous_hor() {
        // 13 variants, each ~50% from the base monomer (70% of positions
        // redrawn), so a single consensus costs more per base than the spacer
        // (as for half of the cat B1 field). Substitutions only, so all share
        // the base's coordinates (position 0). 6 copies of the HOR, 1% noise.
        let mut rng = Rng(9);
        let t = rng.seq(113);
        let variants: Vec<Vec<u8>> = (0..13)
            .map(|_| t.iter().map(|&b| if rng.below(100) < 70 { b"ACGT"[rng.below(4)] } else { b }).collect())
            .collect();
        let mut s = Vec::new();
        let mut starts = Vec::new();
        let mut which = Vec::new();
        for _ in 0..6 {
            for (vi, v) in variants.iter().enumerate() {
                starts.push(s.len());
                which.push(vi);
                s.extend(rng.diverge(v, 10));
            }
        }
        let single = wrap_align(&s, &t).unwrap();
        let refs: Vec<&[u8]> = variants.iter().map(|v| v.as_slice()).collect();
        let mix = wrap_align_mix(&s, &refs).unwrap();
        let cov = |a: &WrapAlignment| 1.0 - a.spacer_bases() as f64 / s.len() as f64;
        assert!(cov(&mix) > 0.97, "mixture coverage {:.3}", cov(&mix));
        assert!(cov(&mix) > cov(&single) + 0.2, "single {:.3} vs mixture {:.3}", cov(&single), cov(&mix));
        let (hit, extra) = near(&mix.cuts, &starts[1..], 2);
        assert!(hit * 100 >= (starts.len() - 1) * 97 && extra <= 1, "hit {} of {}, extra {}", hit, starts.len() - 1, extra);
        // The turn ending at the start of monomer k used monomer k-1's variant.
        let mut right = 0;
        for (c, v) in mix.cuts.iter().zip(&mix.turn_variant) {
            if let Some(p) = starts.iter().position(|&x| x == *c) {
                if p > 0 && which[p - 1] == *v {
                    right += 1;
                }
            }
        }
        assert!(right * 100 >= mix.cuts.len() * 95, "variant right for {} of {} turns", right, mix.cuts.len());
    }

    #[test]
    fn cascade_uses_the_mixture_only_where_one_consensus_falls_short() {
        let mut rng = Rng(10);
        let t = rng.seq(113);
        let variants: Vec<Vec<u8>> = (0..13)
            .map(|_| t.iter().map(|&b| if rng.below(100) < 70 { b"ACGT"[rng.below(4)] } else { b }).collect())
            .collect();
        let mut refs: Vec<&[u8]> = vec![t.as_slice()];
        refs.extend(variants.iter().map(|v| v.as_slice()));
        // Homogeneous: copies of the main template.
        let mut homo = Vec::new();
        for _ in 0..60 {
            homo.extend(rng.diverge(&t, 20));
        }
        let (_, used) = wrap_align_family(&homo, &refs).unwrap();
        assert!(!used, "homogeneous array must stay on the single template");
        // Heterogeneous: the 13 variants, 6 copies.
        let mut het = Vec::new();
        for _ in 0..6 {
            for v in &variants {
                het.extend(rng.diverge(v, 10));
            }
        }
        let (a, used) = wrap_align_family(&het, &refs).unwrap();
        assert!(used, "heterogeneous HOR must switch to the mixture");
        assert!((a.spacer_bases() as f64) < 0.05 * het.len() as f64);
    }

    #[test]
    fn chunked_alignment_matches_on_a_long_array() {
        let mut rng = Rng(5);
        let t = rng.seq(113);
        let mut s = Vec::new();
        let mut starts = Vec::new();
        while s.len() < CHUNK * 2 + 5000 {
            starts.push(s.len());
            s.extend(rng.diverge(&t, 150));
        }
        let a = wrap_align(&s, &t).unwrap();
        let (hit, extra) = near(&a.cuts, &starts[1..], 3);
        assert!(hit * 100 >= (starts.len() - 1) * 97 && extra <= 3, "hit {} of {}, extra {}", hit, starts.len() - 1, extra);
        let total: usize = a.segments.iter().map(|g| match g {
            Segment::Aligned { start, end, .. } | Segment::Spacer { start, end } => end - start,
        }).sum();
        assert_eq!(total, s.len(), "segments tile the array");
    }
}
