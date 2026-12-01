//! Unit-cost alignments with traceback, for placing monomer boundaries and
//! building monomer consensuses (star MSA). Monomers of one satellite can
//! differ by up to ~45% with indels, so positions are mapped through gapped
//! alignments rather than exact k-mer matches.

/// Longest query accepted by [`fit`] and [`global_columns`] (memory is
/// |query| x |text| bytes for the traceback).
pub const MAX_ALIGN_LEN: usize = 4000;

/// Result of a fitting alignment of a whole query into a text substring.
#[derive(Debug, Clone)]
pub struct Fit {
    /// Edit distance of the alignment.
    pub cost: u32,
    /// Text start (inclusive) and end (exclusive) of the aligned substring.
    pub start: usize,
    pub end: usize,
    /// For each text boundary `j` in `start..=end`, the query boundary the
    /// alignment path passes through at that column (the smallest one when
    /// the path runs down the column through a query insertion).
    pub boundary: Vec<usize>,
}

impl Fit {
    /// Query boundary aligned to text boundary `j` (`start <= j <= end`).
    pub fn query_at(&self, j: usize) -> Option<usize> {
        if j < self.start || j > self.end {
            None
        } else {
            Some(self.boundary[j - self.start])
        }
    }
}

const DIAG: u8 = 0;
const UP: u8 = 1; // query base against a gap
const LEFT: u8 = 2; // text base against a gap

/// Fitting ("semi-global") alignment: all of `query`, a substring of `text`
/// (free leading and trailing text). Ties prefer the diagonal, then the
/// earliest text end. `None` if `query` is empty or longer than
/// [`MAX_ALIGN_LEN`], or `text` is empty.
pub fn fit(query: &[u8], text: &[u8]) -> Option<Fit> {
    let m = query.len();
    let n = text.len();
    if m == 0 || n == 0 || m > MAX_ALIGN_LEN {
        return None;
    }
    let w = n + 1;
    let mut tb = vec![DIAG; (m + 1) * w];
    let mut prev: Vec<u32> = vec![0; w]; // row 0: free text start
    let mut cur: Vec<u32> = vec![0; w];
    for i in 1..=m {
        cur[0] = i as u32;
        tb[i * w] = UP;
        let qb = query[i - 1];
        for j in 1..=n {
            let d = prev[j - 1] + (qb != text[j - 1]) as u32;
            let u = prev[j] + 1;
            let l = cur[j - 1] + 1;
            let (v, dir) = if d <= u && d <= l {
                (d, DIAG)
            } else if u <= l {
                (u, UP)
            } else {
                (l, LEFT)
            };
            cur[j] = v;
            tb[i * w + j] = dir;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    // prev is row m.
    let (end, cost) = prev.iter().enumerate().min_by_key(|&(j, &c)| (c, j)).map(|(j, &c)| (j, c))?;
    let mut i = m;
    let mut j = end;
    let mut path: Vec<(usize, usize)> = vec![(i, j)];
    while i > 0 {
        match tb[i * w + j] {
            DIAG => {
                i -= 1;
                j -= 1;
            }
            UP => i -= 1,
            _ => j -= 1,
        }
        path.push((i, j));
    }
    let start = j;
    let mut boundary = vec![usize::MAX; end - start + 1];
    for &(pi, pj) in &path {
        let slot = &mut boundary[pj - start];
        if pi < *slot {
            *slot = pi;
        }
    }
    Some(Fit { cost, start, end, boundary })
}

/// Three-slope (`d0 in {-1, 0, +1}`) bit-parallel Myers wavefront step over `w`
/// query positions (`1 <= w <= 64`). Chaining words via `d_w in {-1, 0, +1}`
/// handles arbitrary pattern lengths without heap allocation up to 256 bp.
#[inline]
pub(crate) const fn myers_three_slope_step(vp: u64, vn: u64, pm: u64, d0: i32, w: u32) -> (u64, u64, i32) {
    let mask = if w >= 64 { u64::MAX } else { (1u64 << w) - 1 };
    let vp = vp & mask;
    let vn = vn & mask;
    let pm = pm & mask;
    let d0_neg = if d0 < 0 { 1u64 } else { 0u64 };
    let d0_pos = if d0 > 0 { 1u64 } else { 0u64 };

    let x = pm | vn | d0_neg;
    let diag0 = (((x & vp).wrapping_add(vp)) ^ vp) | x;
    let hp = (vn | !(diag0 | vp)) & mask;
    let hn = (diag0 & vp) & mask;

    let hp_shift = ((hp << 1) | d0_pos) & mask;
    let hn_shift = ((hn << 1) | d0_neg) & mask;

    let vp_next = (hn_shift | !(diag0 | hp_shift)) & mask;
    let vn_next = (diag0 & hp_shift) & mask;
    let d_w = (((hp >> (w - 1)) & 1) as i32) - (((hn >> (w - 1)) & 1) as i32);
    (vp_next, vn_next, d_w)
}

#[inline]
fn acgt_slot(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

/// Cost of the fitting alignment of [`fit`] without the traceback, computed via
/// 64-bit three-slope bit-parallel Myers wavefronts (`O(n * ceil(m / 64))`).
pub fn fit_cost(query: &[u8], text: &[u8]) -> Option<u32> {
    let m = query.len();
    let n = text.len();
    if m == 0 || n == 0 || m > MAX_ALIGN_LEN {
        return None;
    }

    // Fast zero-allocation stack path for DNA queries up to 256 bp (covers >99% of monomers).
    if m <= 256 && query.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        let n_words = (m + 63) / 64;
        let last_w = (m - (n_words - 1) * 64) as u32;
        let mut eq = [[0u64; 5]; 4];
        for (pos, &qb) in query.iter().enumerate() {
            eq[pos >> 6][acgt_slot(qb)] |= 1u64 << (pos & 63);
        }
        let mut vp = [u64::MAX; 4];
        let mut vn = [0u64; 4];
        if last_w < 64 {
            vp[n_words - 1] = (1u64 << last_w) - 1;
        }
        let mut score = m as i32;
        let mut best = score;
        for &tb in text {
            let slot = acgt_slot(tb);
            let mut d_in = 0i32;
            for wi in 0..n_words {
                let w = if wi + 1 == n_words { last_w } else { 64 };
                let (nvp, nvn, d_out) = myers_three_slope_step(vp[wi], vn[wi], eq[wi][slot], d_in, w);
                vp[wi] = nvp;
                vn[wi] = nvn;
                d_in = d_out;
            }
            score += d_in;
            if score < best {
                best = score;
            }
        }
        return Some(best as u32);
    }

    // General multi-word Myers path for arbitrary bytes up to MAX_ALIGN_LEN.
    let n_words = (m + 63) / 64;
    let last_w = (m - (n_words - 1) * 64) as u32;
    let mut eq_masks = vec![[0u64; 256]; n_words];
    for (pos, &qb) in query.iter().enumerate() {
        eq_masks[pos >> 6][qb as usize] |= 1u64 << (pos & 63);
    }
    let mut vp = vec![u64::MAX; n_words];
    let mut vn = vec![0u64; n_words];
    if last_w < 64 {
        vp[n_words - 1] = (1u64 << last_w) - 1;
    }
    let mut score = m as i32;
    let mut best = score;
    for &tb in text {
        let mut d_in = 0i32;
        for wi in 0..n_words {
            let w = if wi + 1 == n_words { last_w } else { 64 };
            let (nvp, nvn, d_out) =
                myers_three_slope_step(vp[wi], vn[wi], eq_masks[wi][tb as usize], d_in, w);
            vp[wi] = nvp;
            vn[wi] = nvn;
            d_in = d_out;
        }
        score += d_in;
        if score < best {
            best = score;
        }
    }
    Some(best as u32)
}

/// Global alignment of `query` to `reference`: for each reference position,
/// the query base aligned to it, or `None` (deleted in the query). Bases the
/// query inserts between reference positions are dropped. `None` if either
/// is empty or the query is longer than [`MAX_ALIGN_LEN`].
pub fn global_columns(reference: &[u8], query: &[u8]) -> Option<Vec<Option<u8>>> {
    let m = query.len();
    let n = reference.len();
    if m == 0 || n == 0 || m > MAX_ALIGN_LEN || n > MAX_ALIGN_LEN {
        return None;
    }
    let w = n + 1;
    let mut tb = vec![DIAG; (m + 1) * w];
    let mut prev: Vec<u32> = (0..=n as u32).collect();
    let mut cur: Vec<u32> = vec![0; w];
    for j in 1..=n {
        tb[j] = LEFT;
    }
    for i in 1..=m {
        cur[0] = i as u32;
        tb[i * w] = UP;
        let qb = query[i - 1];
        for j in 1..=n {
            let d = prev[j - 1] + (qb != reference[j - 1]) as u32;
            let u = prev[j] + 1;
            let l = cur[j - 1] + 1;
            let (v, dir) = if d <= u && d <= l {
                (d, DIAG)
            } else if u <= l {
                (u, UP)
            } else {
                (l, LEFT)
            };
            cur[j] = v;
            tb[i * w + j] = dir;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    let mut cols: Vec<Option<u8>> = vec![None; n];
    let (mut i, mut j) = (m, n);
    while i > 0 || j > 0 {
        match tb[i * w + j] {
            DIAG if i > 0 && j > 0 => {
                cols[j - 1] = Some(query[i - 1]);
                i -= 1;
                j -= 1;
            }
            UP if i > 0 => i -= 1,
            _ => j -= 1,
        }
    }
    Some(cols)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fit_finds_query_inside_text_and_maps_boundaries() {
        let text = b"TTTTACGTACGGATTTT";
        let q = b"ACGTACGGA";
        let f = fit(q, text).unwrap();
        assert_eq!((f.cost, f.start, f.end), (0, 4, 13));
        assert_eq!(f.query_at(4), Some(0));
        assert_eq!(f.query_at(8), Some(4));
        assert_eq!(f.query_at(13), Some(9));
        assert_eq!(f.query_at(3), None);
    }

    #[test]
    fn fit_maps_across_a_deletion_and_an_insertion() {
        // text column 6 ('G' of ...CGG...) lies after a 1-bp deletion in the query.
        let text = b"AAACCCGGGTTT";
        let q = b"AAACCGGGTTT"; // one C missing
        let f = fit(q, text).unwrap();
        assert_eq!(f.cost, 1);
        assert_eq!(f.query_at(9), Some(8)); // first T of text -> first T of query
        let q2 = b"AAACCCAGGGTTT"; // extra A
        let f2 = fit(q2, text).unwrap();
        assert_eq!(f2.cost, 1);
        assert_eq!(f2.query_at(9), Some(10));
    }

    #[test]
    fn global_columns_marks_deletions_and_drops_insertions() {
        let r = b"ACGTACGT";
        let q = b"ACGACGTT"; // T at 3 deleted, extra T at the end
        let cols = global_columns(r, q).unwrap();
        assert_eq!(cols.len(), 8);
        assert_eq!(cols.iter().filter(|c| c.is_none()).count(), 1);
        assert_eq!(cols[0], Some(b'A'));
        assert_eq!(cols[7], Some(b'T'));
    }

    #[test]
    fn fit_cost_equals_fit() {
        let text = b"GATTACAGATTACATTTACGGA";
        for q in [&b"TTACAG"[..], b"ACGGAT", b"CATTTAC", b"GGGGGG"] {
            assert_eq!(fit_cost(q, text), fit(q, text).map(|f| f.cost));
        }
    }

    #[test]
    fn fit_cost_matches_fit_across_multiword_boundaries_and_non_acgt() {
        let mut seed: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next_base = || -> u8 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[((seed >> 60) & 3) as usize]
        };
        let text: Vec<u8> = (0..520).map(|_| next_base()).collect();
        for m in [1usize, 63, 64, 65, 127, 128, 129, 171, 255, 256, 257, 340] {
            let mut q: Vec<u8> = text[90..90 + m].to_vec();
            for k in (0..m).step_by(17) {
                q[k] = next_base();
            }
            if m > 20 {
                q.remove(m / 3);
                q.insert((2 * m) / 3, b'G');
            }
            assert_eq!(fit_cost(&q, &text), fit(&q, &text).map(|f| f.cost), "m={}", m);
        }
        // Non-ACGT fallback check
        let mut q_n = text[50..180].to_vec();
        q_n[70] = b'N';
        assert_eq!(fit_cost(&q_n, &text), fit(&q_n, &text).map(|f| f.cost));
    }

    #[test]
    fn limits_return_none() {
        assert!(fit(b"", b"ACGT").is_none());
        assert!(fit(b"A", b"").is_none());
        assert!(global_columns(b"", b"A").is_none());
    }
}
