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

use crate::periodic::{wrap_align_two_strands, Costs, Segment, WrapAlignment, DEFAULT_COSTS};
use crate::phase_msa::{place, shortlist, shuffled, star_consensus, support_of, DESCENT_MIN_SUPPORT, MIN_ARRAY_IDENTITY};
use crate::phase_template::{PhaseTemplate, TemplateSet};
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
/// strand). Largest types first, at most [`MAX_TYPES`]. A consensus outside
/// 0.8-1.25x the template length `l` is dropped: the column majority of
/// turns that do not share coordinates keeps few columns, and such a short
/// cycle aligns to anything (EM collapse).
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
        .filter(|c| c.len() * 5 >= l * 4 && c.len() * 4 <= l * 5)
        .collect()
}

/// Circularly re-anchor a learned forward-strand consensus `c` to `template`
/// position 0 when their circular alignment reaches [`MIN_ARRAY_IDENTITY`].
/// Deep subfamilies below [`MIN_ARRAY_IDENTITY`] keep the phase inherited from
/// their seed turns unchanged. Returns the rotation applied in `0..c.len()`.
pub fn reanchor_to_template(c: &mut [u8], template: &[u8]) -> usize {
    if c.is_empty() || template.is_empty() {
        return 0;
    }
    if let Some(p) = place(c, template) {
        if p.identity >= MIN_ARRAY_IDENTITY {
            if let Some(cut) = p.cut {
                let rot = cut % c.len();
                if rot > 0 {
                    c.rotate_left(rot);
                    return rot;
                }
            }
        }
    }
    0
}

/// Align `seq` to the given variants on both strands, then `rounds` times
/// learn the array's own types from the turns and align to given + learned.
/// A round is kept only if it lowers the cost.
pub fn fit_self_trained(seq: &[u8], given: &[&[u8]], hor_period: Option<usize>, rounds: usize, costs: &Costs) -> Option<Fitted> {
    let given: Vec<Vec<u8>> = given.iter().map(|v| v.to_vec()).collect();
    let anchor = given.first()?.as_slice();
    let l = anchor.len();
    let mut best = Fitted { alignment: align(seq, &given, costs)?, variants: given.clone(), n_given: given.len(), rounds: 0 };
    for r in 1..=rounds {
        let mut learned = learn_types(seq, &best.alignment, best.variants.len(), hor_period, l);
        if learned.is_empty() {
            break;
        }
        for c in &mut learned {
            reanchor_to_template(c, anchor);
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

/// Longest window the types are learned on (the whole array is then aligned
/// to given + learned variants).
pub const LEARN_WINDOW: usize = 60_000;
/// EM rounds when cutting an array.
pub const ROUNDS: usize = 2;

/// [`fit_self_trained`] for a whole array: types are learned on its central
/// [`LEARN_WINDOW`] bases, then the array is aligned to given + learned.
pub fn fit_array(seq: &[u8], given: &[&[u8]], costs: &Costs) -> Option<Fitted> {
    if seq.len() <= LEARN_WINDOW {
        return fit_self_trained(seq, given, None, ROUNDS, costs);
    }
    let a = (seq.len() - LEARN_WINDOW) / 2;
    let w = fit_self_trained(&seq[a..a + LEARN_WINDOW], given, None, ROUNDS, costs)?;
    Some(Fitted { alignment: align(seq, &w.variants, costs)?, variants: w.variants, n_given: w.n_given, rounds: w.rounds })
}

/// What the fitted model says about the array's structure (the assumptions
/// of the plain tandem model it checks).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Shape {
    /// Complete turns on the template strand and on the reverse strand.
    pub turns_fwd: usize,
    pub turns_rev: usize,
    /// Spacer stretches of at least half a monomer between aligned stretches
    /// (inserts of non-monomer sequence).
    pub inserts: usize,
    /// Share of the array in the spacer state.
    pub spacer_frac: f64,
    /// The array's own consensus was learned and kept.
    pub self_trained: bool,
}

impl Shape {
    pub fn of(f: &Fitted, n: usize, l: usize) -> Shape {
        let a = &f.alignment;
        let turns_rev = a.turns.iter().filter(|t| f.reverse(t.cycle)).count();
        let segs = &a.segments;
        let inserts = (1..segs.len().saturating_sub(1))
            .filter(|&k| matches!(segs[k], Segment::Spacer { start, end } if (end - start) * 2 >= l))
            .count();
        Shape {
            turns_fwd: a.turns.len() - turns_rev,
            turns_rev,
            inserts,
            spacer_frac: if n == 0 { 0.0 } else { a.spacer_bases() as f64 / n as f64 },
            self_trained: f.rounds > 0,
        }
    }

    /// Comma-separated violations of the plain tandem model: `inversion`
    /// (at least 2 complete turns on each strand), `inserts:N`, `composite`
    /// (at least [`1 - COMPOSITE_COVERAGE`](COMPOSITE_COVERAGE) of the array
    /// in spacer, in at least 2 inserts: units of monomer blocks and other
    /// sequence), `self_trained`; `tandem` when none.
    pub fn flags(&self) -> Vec<String> {
        let mut v = Vec::new();
        if self.turns_fwd.min(self.turns_rev) >= 2 {
            v.push("inversion".to_string());
        }
        if self.inserts > 0 {
            v.push(format!("inserts:{}", self.inserts));
        }
        if self.inserts >= 2 && self.spacer_frac >= 1.0 - COMPOSITE_COVERAGE {
            v.push("composite".to_string());
        }
        if self.self_trained {
            v.push("self_trained".to_string());
        }
        if v.is_empty() {
            v.push("tandem".to_string());
        }
        v
    }
}

/// Bases in complete turns.
fn turn_bases(a: &WrapAlignment) -> usize {
    a.turns.iter().map(|t| t.end - t.start).sum()
}

/// Significance of a fitted model: (turn bases of `seq`, turn bases of `seq`
/// shuffled and aligned to the same variants). A shuffled array gives no
/// complete turn at the spacer price, so a real one with many is the
/// family's repeat, whatever its divergence.
pub fn turn_yield(seq: &[u8], f: &Fitted, costs: &Costs) -> Option<(usize, usize)> {
    let null = align(&shuffled(seq), &f.variants, costs)?;
    Some((turn_bases(&f.alignment), turn_bases(&null)))
}

/// Least share of a sample in complete turns for a family to explain it.
pub const MIN_TURN_YIELD: f64 = 0.25;
/// Most turn bases of the shuffled sample, relative to the real sample.
pub const MAX_NULL_YIELD_RATIO: f64 = 0.05;
/// Fewest complete turns in a sample.
pub const MIN_TURNS: usize = 4;
/// A descent needs at least this share of its complete turns to touch
/// another turn (one ends where the next starts): the unit is a repeat of
/// the family's monomer, not one copy of a fragment of it plus spacer (a
/// 269-bp piece of the 498-bp *A. thaliana* 5S rDNA unit gives one turn per
/// unit, each followed by spacer).
pub const MIN_CHAINED: f64 = 0.5;

/// Share of complete turns that share a boundary with another turn.
fn chained_share(a: &WrapAlignment) -> f64 {
    let t = &a.turns;
    if t.is_empty() {
        return 0.0;
    }
    let n = (0..t.len())
        .filter(|&k| (k > 0 && t[k - 1].end == t[k].start) || (k + 1 < t.len() && t[k].end == t[k + 1].start))
        .count();
    n as f64 / t.len() as f64
}
/// Below this aligned share (and with at least 2 inserts) an array is
/// `composite`: units of monomer blocks and non-monomer sequence.
pub const COMPOSITE_COVERAGE: f64 = 0.6;

/// A family that explains an array at a finer level than its own leaves.
#[derive(Debug, Clone, PartialEq)]
pub struct Descent {
    pub template_idx: usize,
    /// Most turn bases are on the reverse strand of `seq`.
    pub reverse: bool,
    /// Share of the sample in complete turns.
    pub turn_yield: f64,
}

/// Does family `t` explain `sample`? Two strands, own consensus learned
/// (one round), turn-yield test against the shuffled sample. Returns (turn
/// yield, mostly reverse).
fn explains(sample: &[u8], t: &PhaseTemplate, rounds: usize) -> Option<(f64, bool)> {
    let mix = t.all_variants();
    let f = fit_self_trained(sample, &mix, None, rounds, &DEFAULT_COSTS)?;
    if f.alignment.turns.len() < MIN_TURNS || chained_share(&f.alignment) < MIN_CHAINED {
        return None;
    }
    let (real, null) = turn_yield(sample, &f, &DEFAULT_COSTS)?;
    let y = real as f64 / sample.len() as f64;
    if y < MIN_TURN_YIELD || null as f64 > MAX_NULL_YIELD_RATIO * real as f64 {
        return None;
    }
    let rev: usize = f.alignment.turns.iter().filter(|x| f.reverse(x.cycle)).map(|x| x.end - x.start).sum();
    Some((y, rev * 2 > real))
}

/// Descent by the structure model: a family of length L with
/// 22 <= L <= P/1.8 (P = own leaf period), supported by >= 5 leaves (or
/// user-given), whose complete turns cover >= 25% of a sample of three own
/// periods, mostly follow one another ([`MIN_CHAINED`]), and are (almost)
/// absent from the shuffled sample. P need not be a
/// multiple of L: a unit of k monomers plus non-monomer sequence (a
/// composite unit) qualifies. The shortest qualifying family wins.
pub fn find_descent_structured(seq: &str, leaf_period: usize, set: &TemplateSet) -> Option<Descent> {
    let max_len = leaf_period * 10 / 18;
    if max_len < 22 || set.is_empty() {
        return None;
    }
    let keep = |t: &PhaseTemplate| {
        let l = t.len();
        l >= 22 && l <= max_len && support_of(t).map_or(true, |n| n >= DESCENT_MIN_SUPPORT)
    };
    let cands = shortlist(seq, set, keep, 3);
    let w = seq.len().min(3 * leaf_period + 2 * max_len).min(20_000);
    let sample = &seq.as_bytes()[..w];
    let mut best: Option<(usize, Descent)> = None;
    for i in cands {
        let t = &set.templates[i];
        let Some((y, reverse)) = explains(sample, t, 1) else { continue };
        let d = Descent { template_idx: i, reverse, turn_yield: y };
        let better = match &best {
            None => true,
            Some((l, b)) => t.len() < *l || (t.len() == *l && y > b.turn_yield),
        };
        if better {
            best = Some((t.len(), d));
        }
    }
    best.map(|b| b.1)
}

/// Sample of a long array for the routing tests: the whole array up to
/// [`LEARN_WINDOW`], else three 20-kb windows (start, middle, end) joined.
fn routing_sample(seq: &[u8]) -> Vec<u8> {
    if seq.len() <= LEARN_WINDOW {
        return seq.to_vec();
    }
    let w = LEARN_WINDOW / 3;
    let mid = (seq.len() - w) / 2;
    let mut out = Vec::with_capacity(3 * w);
    for a in [0, mid, seq.len() - w] {
        out.extend_from_slice(&seq[a..a + w]);
    }
    out
}

/// A short-period array (own leaf < `min_period`) that holds a long repeat:
/// a family of length >= `min_period` (supported, see
/// [`find_descent_structured`]) whose two-strand alignment gives at least
/// [`MIN_TURNS`] complete turns on a sample of the array ([`routing_sample`]),
/// mostly following one another ([`MIN_CHAINED`]), and (almost) none on the
/// sample shuffled. The family cuts its monomers;
/// the rest stays spacer, cut by the array's own short period. Of the four
/// families sharing most 11-mers, the shortest qualifying one wins. Returns
/// (template index, reverse, share of the sample in turns).
pub fn find_mixed(seq: &str, min_period: usize, set: &TemplateSet) -> Option<(usize, bool, f64)> {
    let keep = |t: &PhaseTemplate| t.len() >= min_period && support_of(t).map_or(true, |n| n >= DESCENT_MIN_SUPPORT);
    // Shared 11-mers only (no 7-mer fallback): most short-period arrays hold
    // no long repeat, and every array shares 7-mers with some template.
    let cands: Vec<usize> = set.ranked_where(seq, &keep).iter().filter(|m| m.score >= MIXED_MIN_SCORE).take(4).map(|m| m.template_idx).collect();
    if cands.is_empty() {
        return None;
    }
    let sample = routing_sample(seq.as_bytes());
    let null = shuffled(&sample);
    // (template length, turn bases, idx, reverse): the shortest qualifying
    // family wins, as in descent (a dimer template of the same monomer shares
    // more 11-mers and gives as many turn bases).
    let mut best: Option<(usize, usize, usize, bool)> = None;
    for i in cands {
        let t = &set.templates[i];
        let mix = t.all_variants();
        let a = match wrap_align_two_strands(&sample, &mix, &DEFAULT_COSTS) {
            Some(a) if a.turns.len() >= MIN_TURNS && chained_share(&a) >= MIN_CHAINED => a,
            _ => continue,
        };
        let real = turn_bases(&a);
        let Some(n) = wrap_align_two_strands(&null, &mix, &DEFAULT_COSTS) else { continue };
        if real < MIN_TURNS * t.len() || turn_bases(&n) as f64 > MAX_NULL_YIELD_RATIO * real as f64 {
            continue;
        }
        let rev: usize = a.turns.iter().filter(|x| x.cycle >= mix.len()).map(|x| x.end - x.start).sum();
        if best.map_or(true, |b| t.len() < b.0 || (t.len() == b.0 && real > b.1)) {
            best = Some((t.len(), real, i, rev * 2 > real));
        }
    }
    best.map(|b| (b.2, b.3, b.1 as f64 / sample.len() as f64))
}

/// Fewest share of a short-period array's 11-mers in a long family for the
/// mixed test to run.
pub const MIXED_MIN_SCORE: f64 = 0.01;

/// Above this share in turns a short-period array is the long repeat
/// itself (its own decomposition found a spurious short period), not mixed.
pub const MIXED_MAX_YIELD: f64 = 0.8;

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
    fn learned_type_far_from_template_length_is_dropped() {
        // Ten identical 20-bp turns: their consensus is 20 bp, far from the
        // 113-bp template, and must not become a cycle (EM collapse).
        let unit = b"ACGTTGCAAGCTTAGGCATC";
        let s: Vec<u8> = unit.iter().cycle().take(200).copied().collect();
        let turns: Vec<crate::periodic::Turn> = (0..10).map(|k| crate::periodic::Turn { start: 20 * k, end: 20 * k + 20, cycle: 0, edits: 0 }).collect();
        let a = WrapAlignment { cuts: (1..10).map(|k| 20 * k).collect(), turn_variant: vec![0; 9], turns, segments: Vec::new(), cost: 0 };
        assert!(learn_types(&s, &a, 1, None, 113).is_empty());
        assert_eq!(learn_types(&s, &a, 1, None, 20).len(), 1, "a 20-bp template keeps its 20-bp type");
    }

    #[test]
    fn descent_needs_repeats_of_the_monomer_not_a_fragment_of_the_unit() {
        let mut rng = Rng(31);
        // A 498-bp unit, 30 copies 3% apart; the family is 269 bp of it
        // (A. thaliana 5S rDNA and fam26): one turn per unit, then spacer.
        let unit = rng.seq(498);
        let mut s = Vec::new();
        for _ in 0..30 {
            s.extend(rng.mutate(&unit, 3));
        }
        let frag = String::from_utf8(unit[10..279].to_vec()).unwrap();
        let set = TemplateSet::new(vec![PhaseTemplate::new("frag", &frag, "support=50").unwrap()]).unwrap();
        // Own leaf of two units (996 bp): the sample holds 8 units, so 8 turns.
        assert_eq!(find_descent_structured(&String::from_utf8(s).unwrap(), 996, &set), None);
        // A 4-monomer HOR of one 113-bp family (types 30% apart), 30 copies:
        // the family monomer is a descent.
        let m = rng.seq(113);
        let types: Vec<Vec<u8>> = (0..4).map(|_| rng.mutate(&m, 30)).collect();
        let mut h = Vec::new();
        for _ in 0..30 {
            for ty in &types {
                h.extend(rng.mutate(ty, 3));
            }
        }
        let set = TemplateSet::new(vec![PhaseTemplate::new("mono", &String::from_utf8(m).unwrap(), "support=50").unwrap()]).unwrap();
        let d = find_descent_structured(&String::from_utf8(h).unwrap(), 452, &set).expect("HOR of the family monomer must descend");
        assert_eq!(d.template_idx, 0);
        assert!(!d.reverse);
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

    #[test]
    fn reanchor_snaps_shifted_variant_consensus_back_to_template_zero() {
        let mut rng = Rng(44);
        let t = rng.seq(113);
        // Diverge ~22% (identity ~0.78 >= MIN_ARRAY_IDENTITY) and shift by 19 bp,
        // reproducing an indel-shifted initial turn consensus on alignable fields.
        let v_true = rng.mutate(&t, 22);
        let mut shifted = v_true.clone();
        shifted.rotate_left(19);
        let rot = reanchor_to_template(&mut shifted, &t);
        assert_eq!(rot, 113 - 19, "expected rotation {} to restore position 0, got {}", 113 - 19, rot);
        assert_eq!(shifted, v_true, "re-anchored consensus must start at template position 0");
    }
}
