//! Phase synchronisation across arrays (reads) of one repeat family.
//!
//! Setup: one HOR array built from three 178-bp monomer variants (A, B, C;
//! ~8% apart), 40 HOR copies. "Reads" are random windows of the array with
//! 1% substitutions; half of them are reverse-complemented. All coordinates
//! are recoverable because the simulation uses substitutions only.
//!
//! Without templates every read picks its own anchor k-mer, so leaf
//! boundaries land at different phases of the 178-bp monomer in different
//! reads. With a family template, every leaf must start at the template's
//! position 0 in every read.

use arraysplitter_rs::{
    decompose_array_autocorr, decompose_hors_to_base, get_revcomp, is_canonical_orientation,
    layout_from_template, AutocorrParams, PhaseTemplate, PhasedLayout, TemplateSet,
    DEFAULT_MIN_SUBMONOMER_LEN, DEFAULT_MIN_TEMPLATE_SCORE,
};
use std::collections::BTreeSet;

mod common;
use common::*;

/// Map a boundary `p` in the oriented sequence the pipeline cut back to the
/// source strand. `working_is_source_strand` is true when the cut sequence
/// reads in the same direction as the source array.
fn to_source(read: &Read, p: usize, working_is_source_strand: bool) -> usize {
    if working_is_source_strand {
        read.offset + p
    } else {
        read.offset + (read.seq.len() - p)
    }
}

/// Phases (source coordinate mod MONO) of every leaf boundary, for leaves cut
/// by the existing pipeline (own anchor per read).
fn own_anchor_leaf_phases(read: &Read) -> BTreeSet<usize> {
    let upper = read.seq.to_uppercase();
    let flipped = !is_canonical_orientation(&upper);
    let working = if flipped { get_revcomp(&upper) } else { upper };
    let params = AutocorrParams::default();
    let dec = decompose_array_autocorr(&working, false, 5000, &params);
    let hor_pieces: Vec<(usize, String)> = dec
        .monomers
        .iter()
        .enumerate()
        .filter(|(_, m)| m.len() * 10 >= dec.period * 7)
        .map(|(i, m)| (i, m.clone()))
        .collect();
    let rec = decompose_hors_to_base(&hor_pieces, DEFAULT_MIN_SUBMONOMER_LEN, &params);

    let mut piece_start = Vec::with_capacity(dec.monomers.len());
    let mut acc = 0usize;
    for m in &dec.monomers {
        piece_start.push(acc);
        acc += m.len();
    }
    // Leaves are emitted in order inside each top-level piece.
    let same_strand = read.reverse == flipped;
    let mut phases = BTreeSet::new();
    let mut cursor: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for leaf in &rec.base_monomers {
        let cur = cursor.entry(leaf.hor_idx).or_insert(piece_start[leaf.hor_idx]);
        let start = *cur;
        *cur += leaf.sequence.len();
        phases.insert(to_source(read, start, same_strand) % MONO);
    }
    phases
}

#[test]
fn own_anchor_phase_differs_between_reads_of_one_locus() {
    let (array, _a) = simulate_array();
    let reads = simulate_reads(&array, 12);
    let mut all_phases = BTreeSet::new();
    for r in &reads {
        let p = own_anchor_leaf_phases(r);
        eprintln!("read offset={} rev={} leaf phases={:?}", r.offset, r.reverse, p);
        all_phases.extend(p);
    }
    eprintln!("distinct leaf phases over all reads: {:?}", all_phases);
    assert!(
        all_phases.len() > 1,
        "precondition for the phase-sync tests: without templates the reads must disagree on phase"
    );
}

fn r_working(r: &Read, reverse: bool) -> String {
    let upper = r.seq.to_uppercase();
    if reverse { get_revcomp(&upper) } else { upper }
}

/// Cut one read the way `--templates` does: family/strand from the template,
/// own decomposition for HOR boundaries, then the template layout.
fn template_layout(read: &Read, set: &TemplateSet) -> (bool, PhasedLayout) {
    let upper = read.seq.to_uppercase();
    let m = set.assign(&upper).expect("read must match the family template");
    assert!(m.score >= DEFAULT_MIN_TEMPLATE_SCORE, "score {}", m.score);
    let working = if m.reverse { get_revcomp(&upper) } else { upper };
    let params = AutocorrParams::default();
    let dec = decompose_array_autocorr(&working, false, 5000, &params);
    let lay = layout_from_template(&working, &dec.monomers, dec.period, &set.templates[m.template_idx]);
    (m.reverse, lay)
}

#[test]
fn template_puts_every_leaf_of_every_read_at_one_phase() {
    let (array, a) = simulate_array();
    let shift = 40;
    let rotated = format!(
        "{}{}",
        std::str::from_utf8(&a[shift..]).unwrap(),
        std::str::from_utf8(&a[..shift]).unwrap()
    );
    let set = TemplateSet::new(vec![PhaseTemplate::new("cen", &rotated, "").unwrap()]).unwrap();
    let reads = simulate_reads(&array, 12);

    let mut all_phases = BTreeSet::new();
    let mut n_leaves = 0usize;
    for r in &reads {
        let (reverse, lay) = template_layout(r, &set);
        // Reads simulated on the reverse strand must be flipped back.
        assert_eq!(reverse, r.reverse, "strand of read at offset {}", r.offset);
        assert_eq!(lay.pieces.concat().len(), r.seq.len());
        // The read's own HOR period (a multiple of 178) is kept at the top level.
        assert!(lay.hor_snapped, "read at offset {} lost its HOR level", r.offset);
        assert!(lay.period >= 3 * MONO && lay.period % MONO == 0, "period {}", lay.period);

        let working_is_source = true;
        let mut piece_start = Vec::new();
        let mut acc = 0usize;
        for p in &lay.pieces {
            piece_start.push(acc);
            acc += p.len();
        }
        // HOR boundaries also sit at template position 0.
        for (i, s) in lay.sources.iter().enumerate() {
            if s == "template_hor" {
                all_phases.insert(to_source(r, piece_start[i], working_is_source) % MONO);
            }
        }
        for leaf in &lay.leaves {
            assert_eq!(leaf.source, "template");
            assert_eq!(leaf.seq.len(), MONO);
            assert_eq!(&r_working(r, reverse)[leaf.start..leaf.start + MONO], leaf.seq);
            all_phases.insert(to_source(r, leaf.start, working_is_source) % MONO);
            all_phases.insert(to_source(r, leaf.start + MONO, working_is_source) % MONO);
            n_leaves += 1;
        }
    }
    eprintln!("leaves={} distinct phases={:?}", n_leaves, all_phases);
    assert!(n_leaves > 12 * 40, "too few leaves: {}", n_leaves);
    assert_eq!(all_phases, BTreeSet::from([shift]));
}

#[test]
fn template_phase_survives_indels() {
    let (array, a) = simulate_array();
    let variants = simulate_variants();
    assert_eq!(variants[0], a);
    let shift = 40;
    let rotated = format!(
        "{}{}",
        std::str::from_utf8(&a[shift..]).unwrap(),
        std::str::from_utf8(&a[..shift]).unwrap()
    );
    let set = TemplateSet::new(vec![PhaseTemplate::new("cen", &rotated, "").unwrap()]).unwrap();
    let reads = simulate_noisy_reads(&array, 12, 10, 5, 5);
    let prefixes: Vec<&[u8]> = variants.iter().map(|v| &v[shift..shift + 20]).collect();

    let (mut n, mut good_start, mut good_len) = (0usize, 0usize, 0usize);
    for r in &reads {
        let (reverse, lay) = template_layout(r, &set);
        assert_eq!(reverse, r.reverse, "strand of read at offset {}", r.offset);
        for leaf in &lay.leaves {
            n += 1;
            let p = &leaf.seq.as_bytes()[..20.min(leaf.seq.len())];
            let d = prefixes
                .iter()
                .map(|q| triple_accel::levenshtein_exp(p, q))
                .min()
                .unwrap();
            if d <= 4 {
                good_start += 1;
            }
            if (leaf.seq.len() as isize - MONO as isize).abs() <= 3 {
                good_len += 1;
            }
        }
    }
    eprintln!("indel reads: leaves={} start_ok={} len_ok={}", n, good_start, good_len);
    assert!(n > 12 * 35, "too few leaves: {}", n);
    assert!(good_start * 100 >= n * 97, "{} of {} leaves start at template position 0", good_start, n);
    assert!(good_len * 100 >= n * 95, "{} of {} leaves are 178 +/- 3 bp", good_len, n);
}

#[test]
fn hor_units_start_at_the_same_monomer_in_every_read() {
    // HOR = A B C. The template comes from A, so every HOR unit of every read
    // must start with variant A (the HOR monomer closest to the template),
    // whichever monomer the read's own anchor put first.
    let (array, a) = simulate_array();
    let variants = simulate_variants();
    let shift = 40;
    let rot = |v: &[u8]| -> Vec<u8> { [&v[shift..], &v[..shift]].concat() };
    let rotated: Vec<Vec<u8>> = variants.iter().map(|v| rot(v)).collect();
    let set = TemplateSet::new(vec![PhaseTemplate::new("cen", std::str::from_utf8(&rot(&a)).unwrap(), "").unwrap()]).unwrap();
    let reads = simulate_reads(&array, 12);
    let hamming = |x: &[u8], y: &[u8]| x.iter().zip(y).filter(|(p, q)| p != q).count();

    let mut first_variant = std::collections::BTreeMap::new();
    for r in &reads {
        let (_, lay) = template_layout(r, &set);
        let mut start = 0usize;
        let mut per_read = Vec::new();
        for (piece, src) in lay.pieces.iter().zip(&lay.sources) {
            if src == "template_hor" {
                let head = &piece.as_bytes()[..MONO];
                let v = (0..3).min_by_key(|&i| hamming(head, &rotated[i])).unwrap();
                *first_variant.entry(v).or_insert(0usize) += 1;
                per_read.push((v, piece.len() / MONO));
            }
            start += piece.len();
        }
        assert_eq!(start, r.seq.len());
        eprintln!("read {} period {} HOR units (variant, monomers): {:?}", r.offset, lay.period, per_read);
    }
    eprintln!("first monomer variant of HOR units (0=A,1=B,2=C): {:?}", first_variant);
    assert_eq!(first_variant.keys().copied().collect::<Vec<_>>(), vec![0], "{:?}", first_variant);
}
