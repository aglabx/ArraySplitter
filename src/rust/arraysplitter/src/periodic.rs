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
    let l = t.len();
    let n = seq.len();
    if l == 0 || n == 0 || l > MAX_TEMPLATE {
        return None;
    }
    if n > chunk_len(l) {
        return Some(wrap_align_chunked(seq, t));
    }
    // d[j]: best cost of a path that has consumed seq[..i] and sits at
    // template boundary j (next template base t[j]).
    let inf = u32::MAX / 4;
    let mut prev = vec![0u32; l];
    let mut cur = vec![inf; l];
    let mut tb = vec![FROM_DIAG; (n + 1) * l];
    // Spacer state per row and where it was entered from.
    let mut x_prev: u32 = 0;
    let mut x_from: Vec<u32> = vec![u32::MAX; n + 1]; // u32::MAX: from spacer; else template boundary j it left at row i-1
    for c in tb[..l].iter_mut() {
        *c = FROM_SPACER;
    }
    for i in 1..=n {
        let b = seq[i - 1];
        // Spacer: stay, or open from the best aligned boundary of row i-1.
        let (mut jbest, mut vbest) = (0usize, prev[0]);
        for (j, &v) in prev.iter().enumerate() {
            if v < vbest {
                vbest = v;
                jbest = j;
            }
        }
        let stay = x_prev + SPACER_BASE;
        let open = vbest + SPACER_OPEN + SPACER_BASE;
        let x_cur = if stay <= open {
            x_from[i] = u32::MAX;
            stay
        } else {
            x_from[i] = jbest as u32;
            open
        };
        let row = &mut tb[i * l..(i + 1) * l];
        for j in 0..l {
            let jm = if j == 0 { l - 1 } else { j - 1 };
            let d = prev[jm] + if b == t[jm] { 0 } else { MISMATCH };
            let u = prev[j] + GAP;
            let s = x_cur; // re-enter at boundary j after this spacer base
            let (v, dir) = if d <= u && d <= s {
                (d, FROM_DIAG)
            } else if u <= s {
                (u, FROM_UP)
            } else {
                (s, FROM_SPACER)
            };
            cur[j] = v;
            row[j] = dir;
        }
        // Template deletions around the circle: two passes reach every chain.
        for _pass in 0..2 {
            for j in 0..l {
                let jm = if j == 0 { l - 1 } else { j - 1 };
                let v = cur[jm] + GAP;
                if v < cur[j] {
                    cur[j] = v;
                    row[j] = FROM_LEFT;
                }
            }
        }
        std::mem::swap(&mut prev, &mut cur);
        x_prev = x_cur;
    }

    // End: best aligned boundary, or the spacer state.
    let (mut jend, mut vend) = (0usize, prev[0]);
    for (j, &v) in prev.iter().enumerate() {
        if v < vend {
            vend = v;
            jend = j;
        }
    }
    let end_in_spacer = x_prev < vend;
    let cost = vend.min(x_prev) as u64;

    // Traceback: (row i, boundary j, in_spacer).
    let mut cuts = Vec::new();
    let mut i = n;
    let mut j = jend;
    let mut spacer = end_in_spacer;
    let mut seg_end = n;
    let mut segments_rev: Vec<Segment> = Vec::new();
    let mut edits: u32 = 0;
    while i > 0 {
        if spacer {
            // Walk back through spacer bases.
            let from = x_from[i];
            i -= 1;
            if from != u32::MAX {
                // Spacer opened after row i at boundary `from`.
                segments_rev.push(Segment::Spacer { start: i, end: seg_end });
                seg_end = i;
                spacer = false;
                j = from as usize;
                edits = 0;
            }
            continue;
        }
        let dir = tb[i * l + j];
        match dir {
            FROM_DIAG => {
                let jm = if j == 0 { l - 1 } else { j - 1 };
                if seq[i - 1] != t[jm] {
                    edits += MISMATCH;
                }
                if j == 0 {
                    cuts.push(i);
                }
                i -= 1;
                j = jm;
            }
            FROM_UP => {
                edits += GAP;
                i -= 1;
            }
            FROM_LEFT => {
                let jm = if j == 0 { l - 1 } else { j - 1 };
                edits += GAP;
                if j == 0 {
                    cuts.push(i);
                }
                j = jm;
            }
            _ => {
                // Re-entered from the spacer after consuming base i-1.
                segments_rev.push(Segment::Aligned { start: i, end: seg_end, edits });
                seg_end = i;
                spacer = true;
                edits = 0;
            }
        }
    }
    if seg_end > 0 || segments_rev.is_empty() {
        if spacer {
            segments_rev.push(Segment::Spacer { start: 0, end: seg_end });
        } else {
            segments_rev.push(Segment::Aligned { start: 0, end: seg_end, edits });
        }
    }
    segments_rev.reverse();
    let segments: Vec<Segment> = segments_rev
        .into_iter()
        .filter(|s| match s {
            Segment::Aligned { start, end, .. } | Segment::Spacer { start, end } => end > start,
        })
        .collect();
    cuts.sort_unstable();
    cuts.dedup();
    Some(WrapAlignment { cuts, segments, cost })
}

/// Long arrays in overlapping chunks; each chunk keeps the cuts and
/// segments of its core (the overlap halves go to the neighbours).
fn wrap_align_chunked(seq: &[u8], t: &[u8]) -> WrapAlignment {
    let n = seq.len();
    let overlap = overlap_len(t.len());
    let chunk = chunk_len(t.len());
    let step = chunk - overlap;
    let mut cuts = Vec::new();
    let mut segments: Vec<Segment> = Vec::new();
    let mut cost = 0u64;
    let mut start = 0usize;
    while start < n {
        let end = (start + chunk).min(n);
        let core_lo = if start == 0 { 0 } else { start + overlap / 2 };
        let core_hi = if end == n { n } else { end - overlap / 2 };
        let a = wrap_align(&seq[start..end], t).expect("non-empty chunk");
        cost += a.cost;
        cuts.extend(a.cuts.iter().map(|c| c + start).filter(|&c| c >= core_lo && c < core_hi.max(core_lo + 1)));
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
            // Merge with the previous segment of the same kind.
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
    cuts.sort_unstable();
    cuts.dedup();
    WrapAlignment { cuts, segments, cost }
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
