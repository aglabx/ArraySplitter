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
    /// Complete turns (cut to cut, no spacer inside), in order.
    pub turns: Vec<Turn>,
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
const FROM_SWITCH: u8 = 4; // boundary node reached from the other strand's node

/// Cost of passing from one strand's boundary node to the other's (an
/// inversion at a monomer boundary), in hundredths of an edit. Below
/// [`SPACER_OPEN`]: otherwise the path switches strands through a 1-bp
/// spacer and the turns on both sides of the switch are lost.
pub const STRAND_SWITCH: u32 = 600;

/// Prices of the model, in hundredths of an edit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Costs {
    /// Per base in the spacer (background) state.
    pub spacer_base: u32,
    /// Entering the spacer state from an aligned position.
    pub spacer_open: u32,
    /// Boundary node of one group to the boundary node of another.
    pub group_switch: u32,
}

/// The prices of [`wrap_align`] / [`wrap_align_mix`].
pub const DEFAULT_COSTS: Costs = Costs { spacer_base: SPACER_BASE, spacer_open: SPACER_OPEN, group_switch: STRAND_SWITCH };

/// One cycle of the model: a phased template variant and the group (strand)
/// whose boundary node it starts and ends at.
#[derive(Debug, Clone, Copy)]
pub struct Cycle<'a> {
    pub seq: &'a [u8],
    pub group: usize,
}

/// One complete turn of the path: from one boundary crossing to the next,
/// without a spacer in between.
#[derive(Debug, Clone, PartialEq)]
pub struct Turn {
    pub start: usize,
    pub end: usize,
    /// Index of the cycle (variant) the turn went around.
    pub cycle: usize,
    /// Edits along the turn (hundredths).
    pub edits: u32,
}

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
    let cycles: Vec<Cycle> = variants.iter().map(|v| Cycle { seq: v, group: 0 }).collect();
    wrap_align_model(seq, &cycles, &DEFAULT_COSTS)
}

/// Both strands: the variants and their reverse complements, each strand with
/// its own boundary node; passing between the nodes costs
/// `costs.group_switch` (an inversion at a monomer boundary; an inversion
/// elsewhere goes through the spacer). Cycle `v` is variant `v` on the given
/// strand, cycle `variants.len() + v` its reverse complement, so
/// `turn_variant[k] >= variants.len()` marks a turn on the other strand.
/// Cuts on the reverse strand are the same template boundary 0.
pub fn wrap_align_two_strands(seq: &[u8], variants: &[&[u8]], costs: &Costs) -> Option<WrapAlignment> {
    let rc: Vec<Vec<u8>> = variants.iter().map(|v| crate::sequence::get_revcomp(&String::from_utf8_lossy(v)).into_bytes()).collect();
    let mut cycles: Vec<Cycle> = variants.iter().map(|v| Cycle { seq: v, group: 0 }).collect();
    cycles.extend(rc.iter().map(|v| Cycle { seq: v.as_slice(), group: 1 }));
    wrap_align_model(seq, &cycles, costs)
}

/// The general model: cycles grouped by boundary node (group `g` has node
/// `g`; groups are numbered from 0 without holes), a spacer state, and
/// switches between boundary nodes.
pub fn wrap_align_model(seq: &[u8], cycles: &[Cycle], costs: &Costs) -> Option<WrapAlignment> {
    let n = seq.len();
    if n == 0 || cycles.is_empty() || cycles.iter().any(|c| c.seq.len() < 2 || c.seq.len() > MAX_TEMPLATE) {
        return None;
    }
    let groups = cycles.iter().map(|c| c.group).max().unwrap() + 1;
    if (0..groups).any(|g| !cycles.iter().any(|c| c.group == g)) || (groups > 1 && costs.group_switch == 0) {
        return None;
    }
    let total: usize = cycles.iter().map(|c| c.seq.len()).sum();
    if n > chunk_len(total) {
        return Some(wrap_align_chunked(seq, cycles, costs));
    }
    // States 0..groups: boundary nodes. Cycle c, boundary j (1..L_c-1):
    // base[c] + j - 1.
    let mut base = Vec::with_capacity(cycles.len());
    let mut s_total = groups;
    for c in cycles {
        base.push(s_total);
        s_total += c.seq.len() - 1;
    }
    let mut cyc_of = vec![usize::MAX; s_total];
    let mut j_of = vec![0usize; s_total];
    for (ci, c) in cycles.iter().enumerate() {
        for j in 1..c.seq.len() {
            cyc_of[base[ci] + j - 1] = ci;
            j_of[base[ci] + j - 1] = j;
        }
    }
    let last = |ci: usize| base[ci] + cycles[ci].seq.len() - 2; // boundary L_c - 1
    let inf = u32::MAX / 4;
    const TB_STRIP: usize = 256;
    let n_strips = (n + TB_STRIP - 1) / TB_STRIP;
    let mut checkpoints: Vec<(Vec<u32>, u32)> = Vec::with_capacity(n_strips);

    let mut prev = vec![0u32; s_total];
    let mut cur = vec![inf; s_total];
    let mut x_prev: u32 = 0;
    let mut x_from: Vec<u32> = vec![u32::MAX; n + 1];
    let cost = |a: u8, b: u8| if a == b { 0 } else { MISMATCH };
    let mut snapshot = vec![0u32; groups];
    let mut changed = vec![false; groups];

    // Forward pass: cost-only sweep storing 256-row checkpoints (~22 KB each)
    // instead of a dense (n + 1) * s_total (~200-340 MB) traceback matrix.
    for i in 1..=n {
        if (i - 1) % TB_STRIP == 0 {
            checkpoints.push((prev.clone(), x_prev));
        }
        let b = seq[i - 1];
        let vbest = prev.iter().copied().min().unwrap_or(0);
        let stay = x_prev + costs.spacer_base;
        let open = vbest + costs.spacer_open + costs.spacer_base;
        let x_cur = if stay <= open {
            x_from[i] = u32::MAX;
            stay
        } else {
            let sbest = prev.iter().position(|&v| v == vbest).unwrap_or(0);
            x_from[i] = sbest as u32;
            open
        };
        for g in 0..groups {
            let mut best = prev[g] + GAP;
            for (ci, c) in cycles.iter().enumerate() {
                if c.group != g {
                    continue;
                }
                let d = prev[last(ci)] + cost(b, c.seq[c.seq.len() - 1]);
                if d < best {
                    best = d;
                }
            }
            if x_cur < best {
                best = x_cur;
            }
            cur[g] = best;
        }
        if groups > 1 {
            snapshot.copy_from_slice(&cur[..groups]);
            for g in 0..groups {
                for h in 0..groups {
                    if h != g && snapshot[h] + costs.group_switch < cur[g] {
                        cur[g] = snapshot[h] + costs.group_switch;
                    }
                }
            }
        }
        for (ci, c) in cycles.iter().enumerate() {
            let k0 = base[ci];
            let cseq = c.seq;
            // Peel j = 1 (pred = c.group) so j = 2..L has contiguous pred = k - 1.
            {
                let d = prev[c.group] + cost(b, cseq[0]);
                let u = prev[k0] + GAP;
                let l = cur[c.group] + GAP;
                cur[k0] = d.min(u).min(x_cur).min(l);
            }
            if cseq.len() > 2 {
                let mut prev_cur = cur[k0];
                let tail_len = cseq.len() - 2;
                let prev_diag = &prev[k0..k0 + tail_len];
                let prev_up = &prev[k0 + 1..k0 + 1 + tail_len];
                let cseq_tail = &cseq[1..1 + tail_len];
                let cur_tail = &mut cur[k0 + 1..k0 + 1 + tail_len];
                // Phase A: loop-independent vertical/diagonal/spacer proposal (SIMD auto-vectorized).
                for idx in 0..tail_len {
                    let d = prev_diag[idx] + if cseq_tail[idx] == b { 0 } else { MISMATCH };
                    let u = prev_up[idx] + GAP;
                    cur_tail[idx] = d.min(u).min(x_cur);
                }
                // Phase B: tropical +GAP forward ramp across L1-resident cur_tail.
                for v in cur_tail.iter_mut() {
                    let l = prev_cur + GAP;
                    if l < *v {
                        *v = l;
                    }
                    prev_cur = *v;
                }
            }
        }
        changed.iter_mut().for_each(|x| *x = false);
        for (ci, c) in cycles.iter().enumerate() {
            let l = cur[last(ci)] + GAP;
            if l < cur[c.group] {
                cur[c.group] = l;
                changed[c.group] = true;
            }
        }
        if changed.iter().any(|&x| x) {
            if groups > 1 {
                snapshot.copy_from_slice(&cur[..groups]);
                for g in 0..groups {
                    for h in 0..groups {
                        if h != g && snapshot[h] + costs.group_switch < cur[g] {
                            cur[g] = snapshot[h] + costs.group_switch;
                            changed[g] = true;
                        }
                    }
                }
            }
            for (ci, c) in cycles.iter().enumerate() {
                if !changed[c.group] {
                    continue;
                }
                for j in 1..c.seq.len() {
                    let k = base[ci] + j - 1;
                    let pred = if j == 1 { c.group } else { k - 1 };
                    let l = cur[pred] + GAP;
                    if l < cur[k] {
                        cur[k] = l;
                    } else if j > 1 {
                        break;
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

    // Reusable L2-resident 256-row traceback strip (<= ~1.5 MB instead of 340 MB);
    // spacer stretches are walked via `x_from` without recomputing any strip.
    let mut strip_tb = vec![FROM_SPACER; (TB_STRIP + 1) * s_total];
    let mut strip_zsrc = vec![0u16; (TB_STRIP + 1) * groups];
    let mut loaded_strip = usize::MAX;
    let mut sp_prev = vec![0u32; s_total];
    let mut sp_cur = vec![inf; s_total];

    let mut cuts: Vec<(usize, usize)> = Vec::new();
    let mut turns: Vec<Turn> = Vec::new();
    let mut open_turn: Option<(usize, usize)> = None;
    let mut turn_edits: u32 = 0;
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
                open_turn = None;
                turn_edits = 0;
            }
            continue;
        }
        let s_idx = (i - 1) / TB_STRIP;
        if loaded_strip != s_idx {
            let s_start = s_idx * TB_STRIP;
            let s_end = (s_start + TB_STRIP).min(n);
            sp_prev.copy_from_slice(&checkpoints[s_idx].0);
            let mut sx_prev = checkpoints[s_idx].1;
            for r_abs in (s_start + 1)..=s_end {
                let r_loc = r_abs - s_start;
                let b = seq[r_abs - 1];
                let vbest = sp_prev.iter().copied().min().unwrap_or(0);
                let stay = sx_prev + costs.spacer_base;
                let open = vbest + costs.spacer_open + costs.spacer_base;
                let sx_cur = stay.min(open);
                let row = r_loc * s_total;
                let zrow = r_loc * groups;
                for g in 0..groups {
                    let mut best = (sp_prev[g] + GAP, FROM_UP, 0u16);
                    for (ci, c) in cycles.iter().enumerate() {
                        if c.group != g {
                            continue;
                        }
                        let d = sp_prev[last(ci)] + cost(b, c.seq[c.seq.len() - 1]);
                        if d < best.0 || (d == best.0 && best.1 != FROM_DIAG) {
                            best = (d, FROM_DIAG, ci as u16);
                        }
                    }
                    if sx_cur < best.0 {
                        best = (sx_cur, FROM_SPACER, 0);
                    }
                    sp_cur[g] = best.0;
                    strip_tb[row + g] = best.1;
                    strip_zsrc[zrow + g] = best.2;
                }
                let relax = |cur: &mut [u32], tb: &mut [u8], zsrc: &mut [u16], snapshot: &mut [u32], changed: &mut [bool]| {
                    snapshot.copy_from_slice(&cur[..groups]);
                    for g in 0..groups {
                        for h in 0..groups {
                            if h != g && snapshot[h] + costs.group_switch < cur[g] {
                                cur[g] = snapshot[h] + costs.group_switch;
                                tb[row + g] = FROM_SWITCH;
                                zsrc[zrow + g] = h as u16;
                                changed[g] = true;
                            }
                        }
                    }
                };
                if groups > 1 {
                    relax(&mut sp_cur, &mut strip_tb, &mut strip_zsrc, &mut snapshot, &mut changed);
                }
                for (ci, c) in cycles.iter().enumerate() {
                    for j in 1..c.seq.len() {
                        let kk = base[ci] + j - 1;
                        let pred = if j == 1 { c.group } else { kk - 1 };
                        let d = sp_prev[pred] + cost(b, c.seq[j - 1]);
                        let u = sp_prev[kk] + GAP;
                        let (mut val, mut dir) = if d <= u && d <= sx_cur {
                            (d, FROM_DIAG)
                        } else if u <= sx_cur {
                            (u, FROM_UP)
                        } else {
                            (sx_cur, FROM_SPACER)
                        };
                        let l = sp_cur[pred] + GAP;
                        if l < val {
                            val = l;
                            dir = FROM_LEFT;
                        }
                        sp_cur[kk] = val;
                        strip_tb[row + kk] = dir;
                    }
                }
                changed.iter_mut().for_each(|x| *x = false);
                for (ci, c) in cycles.iter().enumerate() {
                    let l = sp_cur[last(ci)] + GAP;
                    if l < sp_cur[c.group] {
                        sp_cur[c.group] = l;
                        strip_tb[row + c.group] = FROM_LEFT;
                        strip_zsrc[zrow + c.group] = ci as u16;
                        changed[c.group] = true;
                    }
                }
                if changed.iter().any(|&x| x) {
                    if groups > 1 {
                        relax(&mut sp_cur, &mut strip_tb, &mut strip_zsrc, &mut snapshot, &mut changed);
                    }
                    for (ci, c) in cycles.iter().enumerate() {
                        if !changed[c.group] {
                            continue;
                        }
                        for j in 1..c.seq.len() {
                            let kk = base[ci] + j - 1;
                            let pred = if j == 1 { c.group } else { kk - 1 };
                            let l = sp_cur[pred] + GAP;
                            if l < sp_cur[kk] {
                                sp_cur[kk] = l;
                                strip_tb[row + kk] = FROM_LEFT;
                            } else if j > 1 {
                                break;
                            }
                        }
                    }
                }
                std::mem::swap(&mut sp_prev, &mut sp_cur);
                sx_prev = sx_cur;
            }
            loaded_strip = s_idx;
        }
        let r_loc = i - s_idx * TB_STRIP;
        let dir = strip_tb[r_loc * s_total + k];
        if dir == FROM_SPACER {
            segments_rev.push(Segment::Aligned { start: i, end: seg_end, edits });
            seg_end = i;
            spacer = true;
            edits = 0;
            continue;
        }
        let add = |e: u32, edits: &mut u32, turn_edits: &mut u32| {
            *edits += e;
            *turn_edits += e;
        };
        if k < groups {
            match dir {
                FROM_UP => {
                    add(GAP, &mut edits, &mut turn_edits);
                    i -= 1;
                }
                FROM_SWITCH => {
                    k = strip_zsrc[r_loc * groups + k] as usize;
                }
                _ => {
                    let ci = strip_zsrc[r_loc * groups + k] as usize;
                    let c = cycles[ci].seq;
                    cuts.push((i, ci));
                    if let Some((end, cyc)) = open_turn {
                        turns.push(Turn { start: i, end, cycle: cyc, edits: turn_edits });
                    }
                    open_turn = Some((i, ci));
                    turn_edits = 0;
                    if dir == FROM_DIAG {
                        add(cost(seq[i - 1], c[c.len() - 1]), &mut edits, &mut turn_edits);
                        i -= 1;
                    } else {
                        add(GAP, &mut edits, &mut turn_edits);
                    }
                    k = last(ci);
                }
            }
        } else {
            let (ci, j) = (cyc_of[k], j_of[k]);
            let pred = if j == 1 { cycles[ci].group } else { k - 1 };
            match dir {
                FROM_DIAG => {
                    add(cost(seq[i - 1], cycles[ci].seq[j - 1]), &mut edits, &mut turn_edits);
                    i -= 1;
                    k = pred;
                }
                FROM_UP => {
                    add(GAP, &mut edits, &mut turn_edits);
                    i -= 1;
                }
                _ => {
                    add(GAP, &mut edits, &mut turn_edits);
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
    turns.reverse();
    turns.retain(|t| t.end > t.start);
    Some(WrapAlignment {
        cuts: cuts.iter().map(|c| c.0).collect(),
        turn_variant: cuts.iter().map(|c| c.1).collect(),
        turns,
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

/// Long arrays in overlapping chunks; each chunk keeps the cuts, turns and
/// segments of its core (the overlap halves go to the neighbours).
fn wrap_align_chunked(seq: &[u8], cycles: &[Cycle], costs: &Costs) -> WrapAlignment {
    let n = seq.len();
    let total: usize = cycles.iter().map(|c| c.seq.len()).sum();
    let longest = cycles.iter().map(|c| c.seq.len()).max().unwrap_or(1);
    let overlap = overlap_len(longest);
    let chunk = chunk_len(total);
    let step = chunk - overlap;
    let mut cuts = Vec::new();
    let mut turn_variant = Vec::new();
    let mut turns: Vec<Turn> = Vec::new();
    let mut segments: Vec<Segment> = Vec::new();
    let mut cost = 0u64;
    let mut start = 0usize;
    while start < n {
        let end = (start + chunk).min(n);
        let core_lo = if start == 0 { 0 } else { start + overlap / 2 };
        let core_hi = if end == n { n } else { end - overlap / 2 };
        let a = wrap_align_model(&seq[start..end], cycles, costs).expect("non-empty chunk");
        cost += a.cost;
        let in_core = |c: usize| c >= core_lo && c < core_hi.max(core_lo + 1);
        for (c, v) in a.cuts.iter().zip(&a.turn_variant) {
            let c = c + start;
            if in_core(c) {
                cuts.push(c);
                turn_variant.push(*v);
            }
        }
        for t in a.turns {
            if in_core(t.start + start) {
                turns.push(Turn { start: t.start + start, end: t.end + start, ..t });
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
    turns.sort_by_key(|t| t.start);
    turns.dedup_by_key(|t| t.start);
    WrapAlignment {
        cuts: pairs.iter().map(|c| c.0).collect(),
        turn_variant: pairs.iter().map(|c| c.1).collect(),
        turns,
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

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|&b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect()
    }

    #[test]
    fn turns_report_cycle_and_edits() {
        let mut rng = Rng(11);
        let t = rng.seq(113);
        let mut s = Vec::new();
        for _ in 0..6 {
            s.extend_from_slice(&t);
        }
        let a = wrap_align(&s, &t).unwrap();
        // A cut at every boundary but position 0 (the path starts there; no crossing).
        assert_eq!(a.cuts, vec![113, 226, 339, 452, 565, 678]);
        assert_eq!(a.turns.len(), 5);
        for (k, tr) in a.turns.iter().enumerate() {
            assert_eq!((tr.start, tr.end, tr.cycle, tr.edits), (113 * (k + 1), 113 * (k + 2), 0, 0));
        }
    }

    #[test]
    fn inversion_inside_an_array_is_followed_on_the_other_strand() {
        // 20 monomers on the template strand, then 20 inverted (B1 of cat113).
        let mut rng = Rng(12);
        let t = rng.seq(113);
        let trc = rc(&t);
        let mut s = Vec::new();
        let mut starts = Vec::new();
        for _ in 0..20 {
            starts.push(s.len());
            s.extend(rng.diverge(&t, 150));
        }
        let inv = s.len();
        for _ in 0..20 {
            starts.push(s.len());
            s.extend(rng.diverge(&trc, 150));
        }
        let one = wrap_align(&s, &t).unwrap();
        assert!(one.spacer_bases() * 3 > s.len(), "one strand must leave the inverted half to the spacer: {}", one.spacer_bases());
        let two = wrap_align_two_strands(&s, &[&t], &DEFAULT_COSTS).unwrap();
        assert!(two.spacer_bases() * 20 < s.len(), "spacer {} of {}", two.spacer_bases(), s.len());
        let (hit, extra) = near(&two.cuts, &starts[1..], 3);
        assert!(hit + 1 >= starts.len() - 1 && extra <= 1, "hit {} of {}, extra {}", hit, starts.len() - 1, extra);
        // Turns before the inversion on cycle 0, after it on cycle 1 (the reverse complement).
        let wrong = two.turns.iter().filter(|tr| (tr.start >= inv) != (tr.cycle == 1)).count();
        assert!(wrong <= 1, "{} turns on the wrong strand of {}", wrong, two.turns.len());
    }

    #[test]
    fn composite_unit_with_both_strands_and_an_insert() {
        // Unit: m+ m+ m- [300 bp insert] m- m+, six copies (E3 of cat113).
        let mut rng = Rng(13);
        let t = rng.seq(113);
        let trc = rc(&t);
        let insert = rng.seq(300);
        let mut s = Vec::new();
        let mut truth: Vec<(usize, usize, bool)> = Vec::new(); // monomer start, end, reverse
        let mut inserts = Vec::new();
        for _ in 0..6 {
            for (k, rev) in [false, false, true, true, false].into_iter().enumerate() {
                if k == 3 {
                    let a = s.len();
                    s.extend(rng.diverge(&insert, 20));
                    inserts.push((a, s.len()));
                }
                let a = s.len();
                s.extend(rng.diverge(if rev { &trc } else { &t }, 150));
                truth.push((a, s.len(), rev));
            }
        }
        let a = wrap_align_two_strands(&s, &[&t], &DEFAULT_COSTS).unwrap();
        // Most of each insert is spacer. Part of it can be aligned as a
        // partial monomer next to the following monomer (in this test up to
        // 36%: random sequence
        // aligns at about the spacer price); the cut at that monomer's start
        // is still made, so the partial stays a leaf of its own.
        for &(i0, i1) in &inserts {
            let covered: usize = a.segments.iter().map(|g| match g {
                Segment::Spacer { start, end } => (*end).min(i1).saturating_sub((*start).max(i0)),
                _ => 0,
            }).sum();
            assert!(covered * 2 >= i1 - i0, "insert {}-{} spacer {}", i0, i1, covered);
            assert!(a.cuts.iter().any(|&c| c.abs_diff(i1) <= 6), "no cut at the monomer after insert {}-{}: cuts {:?} segs {:?}", i0, i1, a.cuts.iter().filter(|&&c| c.abs_diff(i1) < 200).collect::<Vec<_>>(), a.segments.iter().filter(|g| matches!(g, Segment::Spacer { start, end } if end.abs_diff(i1) < 300 || start.abs_diff(i0) < 300)).collect::<Vec<_>>());
        }
        // Each monomer that is a complete turn is on its own strand.
        let mut matched = 0;
        for &(m0, m1, rev) in &truth {
            if let Some(tr) = a.turns.iter().find(|tr| tr.start.abs_diff(m0) <= 3 && tr.end.abs_diff(m1) <= 3) {
                assert_eq!(tr.cycle == 1, rev, "monomer {}-{} strand", m0, m1);
                matched += 1;
            }
        }
        assert!(matched * 10 >= truth.len() * 7, "{} of {} monomers are turns", matched, truth.len());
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
