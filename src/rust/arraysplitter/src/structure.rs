//! Self-trained periodic model of one array.
//!
//! An array is a path through monomer cycles on both strands, with a
//! background (spacer) state (`periodic`). The family template gives the
//! phase (position 0) and the first alignment. Its complete turns all start
//! at position 0, so they are already phased samples of the array's own
//! monomers. Re-estimating variants from them and aligning again is hard
//! (Viterbi) EM on the periodic model:
//!
//! - with a HOR period P, a turn's offset modulo P is its monomer type (its
//!   position in the HOR). Each type gets its own consensus, so the HOR
//!   monomers become the mixture's variants;
//! - without one, the turns give one consensus of the array's own monomer;
//! - turns on the reverse strand are reverse-complemented first, so every
//!   variant is on the template strand and both strands share position 0.
//!
//! Identical monomers are the special case of one type.

use crate::periodic::{wrap_align_two_strands, Costs, WrapAlignment};
use crate::phase_msa::star_consensus;
use crate::sequence::get_revcomp;

/// Most monomer types learned for one array.
pub const MAX_TYPES: usize = 24;
/// Turns sampled per type for its consensus.
const TURNS_PER_TYPE: usize = 60;
/// Fewest turns that make a type.
const MIN_TURNS_PER_TYPE: usize = 3;

/// A fitted model: the alignment and the forward-strand variants it used
/// (given variants first, then the learned types).
#[derive(Debug, Clone)]
pub struct Fitted {
    pub alignment: WrapAlignment,
    pub variants: Vec<Vec<u8>>,
    pub n_given: usize,
    /// EM rounds whose result was kept.
    pub rounds: usize,
}

impl Fitted {
    /// Whether cycle `c` of the alignment is on the reverse strand.
    pub fn reverse(&self, c: usize) -> bool {
        c >= self.variants.len()
    }
}

fn align(seq: &[u8], variants: &[Vec<u8>], costs: &Costs) -> Option<WrapAlignment> {
    let refs: Vec<&[u8]> = variants.iter().map(|v| v.as_slice()).collect();
    wrap_align_two_strands(seq, &refs, costs)
}

/// Group turn offsets modulo `p` into types: sorted offsets split where
/// neighbours are more than `tol` apart (circularly). Returns the type of
/// each offset, in input order.
fn offset_types(offsets: &[usize], p: usize, tol: usize) -> Vec<usize> {
    let mut order: Vec<usize> = (0..offsets.len()).collect();
    order.sort_by_key(|&i| (offsets[i], i));
    let mut ty = vec![0usize; offsets.len()];
    let mut cur = 0usize;
    for w in 0..order.len() {
        if w > 0 && offsets[order[w]] - offsets[order[w - 1]] > tol {
            cur += 1;
        }
        ty[order[w]] = cur;
    }
    // The last group continues the first across offset 0.
    if cur > 0 {
        let (first, last) = (offsets[order[0]], offsets[order[order.len() - 1]]);
        if first + p - last <= tol {
            for t in ty.iter_mut() {
                if *t == cur {
                    *t = 0;
                }
            }
        }
    }
    ty
}

/// Consensus variants of the array's own complete turns of alignment `a`
/// (`n_fwd` forward-strand variants; cycles from `n_fwd` on are the reverse
/// strand). Largest types first, at most [`MAX_TYPES`].
pub fn learn_types(seq: &[u8], a: &WrapAlignment, n_fwd: usize, hor_period: Option<usize>, l: usize) -> Vec<Vec<u8>> {
    if a.turns.is_empty() {
        return Vec::new();
    }
    let oriented: Vec<String> = a
        .turns
        .iter()
        .map(|t| {
            let s = String::from_utf8_lossy(&seq[t.start..t.end]).into_owned();
            if t.cycle >= n_fwd { get_revcomp(&s) } else { s }
        })
        .collect();
    let types = match hor_period {
        Some(p) if p >= 2 * l => offset_types(&a.turns.iter().map(|t| t.start % p).collect::<Vec<_>>(), p, (l / 3).max(1)),
        _ => vec![0; oriented.len()],
    };
    let n_types = types.iter().copied().max().map_or(0, |m| m + 1);
    let mut groups: Vec<Vec<&str>> = vec![Vec::new(); n_types];
    for (s, &t) in oriented.iter().zip(&types) {
        groups[t].push(s.as_str());
    }
    let mut order: Vec<usize> = (0..n_types).filter(|&t| groups[t].len() >= MIN_TURNS_PER_TYPE).collect();
    order.sort_by_key(|&t| (std::cmp::Reverse(groups[t].len()), t));
    order
        .into_iter()
        .take(MAX_TYPES)
        .filter_map(|t| {
            let g = &groups[t];
            let step = (g.len() / TURNS_PER_TYPE).max(1);
            let sample: Vec<&str> = g.iter().step_by(step).take(TURNS_PER_TYPE).copied().collect();
            star_consensus(&sample).map(|c| c.into_bytes())
        })
        .collect()
}

/// Align `seq` to the given variants on both strands, then `rounds` times
/// learn the array's own types from the turns and align to given + learned.
/// A round is kept only if it lowers the cost.
pub fn fit_self_trained(seq: &[u8], given: &[&[u8]], hor_period: Option<usize>, rounds: usize, costs: &Costs) -> Option<Fitted> {
    let given: Vec<Vec<u8>> = given.iter().map(|v| v.to_vec()).collect();
    let l = given.first()?.len();
    let mut best = Fitted { alignment: align(seq, &given, costs)?, variants: given.clone(), n_given: given.len(), rounds: 0 };
    for r in 1..=rounds {
        let learned = learn_types(seq, &best.alignment, best.variants.len(), hor_period, l);
        if learned.is_empty() {
            break;
        }
        let mut variants = given.clone();
        variants.extend(learned);
        let a = match align(seq, &variants, costs) {
            Some(a) => a,
            None => break,
        };
        if a.cost >= best.alignment.cost {
            break;
        }
        best = Fitted { alignment: a, variants, n_given: given.len(), rounds: r };
    }
    Some(best)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::periodic::DEFAULT_COSTS;

    #[test]
    fn offset_types_split_and_wrap() {
        // Offsets of a 3-type HOR of period 340 (types near 0, 113, 226), one
        // type-0 offset just below 340.
        let offs = [2, 115, 228, 338, 112, 226, 1];
        let t = offset_types(&offs, 340, 37);
        assert_eq!(t[0], t[3]);
        assert_eq!(t[0], t[6]);
        assert_eq!(t[1], t[4]);
        assert_eq!(t[2], t[5]);
        assert!(t[0] != t[1] && t[1] != t[2] && t[0] != t[2]);
    }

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
        fn mutate(&mut self, s: &[u8], pct: usize) -> Vec<u8> {
            s.iter().map(|&b| if self.below(100) < pct { b"ACGT"[self.below(4)] } else { b }).collect()
        }
    }

    /// A HOR of a subfamily the family template barely reaches: subfamily
    /// S is `sub` % of positions redrawn from the family template T;
    /// 8 HOR monomer types each ~25% from S; 12 copies, 3% copy noise; the
    /// last third inverted. Returns (array, monomer starts, reversed).
    fn subfamily_hor(rng: &mut Rng, t: &[u8], sub: usize) -> (Vec<u8>, Vec<(usize, bool)>) {
        let sf = rng.mutate(t, sub);
        let types: Vec<Vec<u8>> = (0..8).map(|_| rng.mutate(&sf, 33)).collect();
        let mut s = Vec::new();
        let mut truth = Vec::new();
        for c in 0..12 {
            for ty in &types {
                let rev = c >= 8;
                let m = rng.mutate(ty, 4);
                let m = if rev { get_revcomp(&String::from_utf8(m).unwrap()).into_bytes() } else { m };
                truth.push((s.len(), rev));
                s.extend(m);
            }
        }
        (s, truth)
    }

    #[test]
    fn own_consensus_recovers_a_subfamily_the_family_template_barely_reaches() {
        // cat113 E3: the family consensus reaches part of the turns; the
        // consensus learned from them reaches nearly all, on the right
        // strand, at position 0. With no turn to learn from nothing changes.
        let mut bootstrapped = 0;
        for seed in 21..27 {
            let mut rng = Rng(seed);
            let t = rng.seq(113);
            let (s, truth) = subfamily_hor(&mut rng, &t, 55);
            let plain = crate::periodic::wrap_align_two_strands(&s, &[&t], &DEFAULT_COSTS).unwrap();
            let f = fit_self_trained(&s, &[&t], None, 3, &DEFAULT_COSTS).unwrap();
            let cov = |a: &WrapAlignment| 1.0 - a.spacer_bases() as f64 / s.len() as f64;
            let mut right = 0;
            for &(p, rev) in &truth[1..] {
                if let Some(tr) = f.alignment.turns.iter().find(|tr| tr.start.abs_diff(p) <= 2) {
                    if f.reverse(tr.cycle) == rev {
                        right += 1;
                    }
                }
            }
            let msg = format!("seed {} family cov {:.3} turns {} | self cov {:.3} turns {} rounds {} right {}/{}", seed, cov(&plain), plain.turns.len(), cov(&f.alignment), f.alignment.turns.len(), f.rounds, right, truth.len() - 1);
            if plain.turns.len() >= 3 {
                bootstrapped += 1;
                assert!(cov(&plain) < 0.8, "family template too close for this test: {}", msg);
                assert!(f.rounds >= 1 && cov(&f.alignment) > 0.97, "{}", msg);
                assert!(right * 100 >= (truth.len() - 1) * 95, "{}", msg);
            } else {
                assert_eq!(f.rounds, 0, "{}", msg);
            }
        }
        assert!(bootstrapped >= 3, "only {} of 6 seeds give the family template 3 turns", bootstrapped);
    }

    #[test]
    fn no_turns_no_learning() {
        let mut rng = Rng(22);
        let t = rng.seq(113);
        let s = rng.seq(5000);
        let f = fit_self_trained(&s, &[&t], None, 3, &DEFAULT_COSTS).unwrap();
        assert_eq!((f.rounds, f.variants.len()), (0, 1));
        assert!(f.alignment.turns.is_empty(), "{} turns in random sequence", f.alignment.turns.len());
    }
}
