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

/// Cost of the fitting alignment of [`fit`] without the traceback (two DP
/// rows): for ranking many candidates before one full [`fit`].
pub fn fit_cost(query: &[u8], text: &[u8]) -> Option<u32> {
    let m = query.len();
    let n = text.len();
    if m == 0 || n == 0 || m > MAX_ALIGN_LEN {
        return None;
    }
    let mut prev: Vec<u32> = vec![0; n + 1];
    let mut cur: Vec<u32> = vec![0; n + 1];
    for i in 1..=m {
        cur[0] = i as u32;
        let qb = query[i - 1];
        for j in 1..=n {
            let d = prev[j - 1] + (qb != text[j - 1]) as u32;
            let u = prev[j] + 1;
            let l = cur[j - 1] + 1;
            cur[j] = d.min(u).min(l);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev.iter().min().copied()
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
    fn limits_return_none() {
        assert!(fit(b"", b"ACGT").is_none());
        assert!(fit(b"A", b"").is_none());
        assert!(global_columns(b"", b"A").is_none());
    }
}
