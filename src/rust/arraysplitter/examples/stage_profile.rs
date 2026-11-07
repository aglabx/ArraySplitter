//! Per-array, per-stage wall time of the decomposition, own-anchor and
//! template paths, to find where the default (phase sync) run spends time.
//!
//!   cargo run --release --example stage_profile -- <arrays.fa> <templates.fa> <out.tsv> [threads]
//!
//! Stages mirror `process_array` in main.rs:
//!   own     decompose_array_autocorr (period, anchor, multiplet split)
//!   top_ed  ed_tmpl / ed_prev / ed_next on top-level monomer pieces
//!   rec     decompose_hors_to_base (recursive descent + leaf metrics)
//!   assign  TemplateSet::assign
//!   layout  layout_from_template
//!   t_ed    top-level EDs on the template pieces
//!   t_leaf  recursive_result_from_leaves (leaf metrics)
//! Pass 1 of the default run = own + top_ed + rec; pass 2 = assign + own +
//! layout + t_ed + t_leaf.

use arraysplitter_rs::{
    decompose_array_autocorr, decompose_hors_to_base, get_revcomp, is_canonical_orientation,
    layout_from_template, read_fasta, recursive_result_from_leaves, AutocorrParams, TemplateSet,
    DEFAULT_MIN_SUBMONOMER_LEN, DEFAULT_MIN_TEMPLATE_SCORE,
};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

const MAX_ED_LEN: usize = 10000;

fn ed(a: &str, b: &str) -> u64 {
    if a.len() > MAX_ED_LEN || b.len() > MAX_ED_LEN {
        return 0;
    }
    triple_accel::levenshtein_exp(a.as_bytes(), b.as_bytes()) as u64
}

/// The three EDs per monomer piece that main.rs computes; returns a checksum
/// so the work cannot be optimised away.
fn top_eds(pieces: &[String], is_mono: &[bool]) -> u64 {
    let mut lens: Vec<(usize, usize)> =
        pieces.iter().enumerate().filter(|(i, _)| is_mono[*i]).map(|(i, p)| (i, p.len())).collect();
    lens.sort_by_key(|x| x.1);
    let tmpl = lens.get(lens.len() / 2).map(|x| x.0);
    let mut sum = 0u64;
    for i in 0..pieces.len() {
        if !is_mono[i] {
            continue;
        }
        if let Some(t) = tmpl {
            if t != i {
                sum += ed(&pieces[t], &pieces[i]);
            }
        }
        if i > 0 && is_mono[i - 1] {
            sum += ed(&pieces[i - 1], &pieces[i]);
        }
        if i + 1 < pieces.len() && is_mono[i + 1] {
            sum += ed(&pieces[i], &pieces[i + 1]);
        }
    }
    sum
}

fn ms(t: Instant) -> f64 {
    t.elapsed().as_secs_f64() * 1000.0
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: stage_profile <arrays.fa> <templates.fa> <out.tsv> [threads]");
        std::process::exit(2);
    }
    let records = read_fasta(&args[1]).expect("cannot read arrays");
    let set = TemplateSet::from_fasta(&args[2]).expect("cannot read templates");
    let threads: usize = args.get(4).map(|s| s.parse().unwrap()).unwrap_or(4);
    let params = AutocorrParams::default();

    let next = AtomicUsize::new(0);
    let rows: Mutex<Vec<(usize, String)>> = Mutex::new(Vec::new());
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= records.len() {
                    break;
                }
                let r = &records[i];
                let upper = r.sequence.to_uppercase();

                // Own-anchor path (pass 1, and --no-phase-sync).
                let working = if is_canonical_orientation(&upper) { upper.clone() } else { get_revcomp(&upper) };
                let t = Instant::now();
                let dec = decompose_array_autocorr(&working, false, 5000, &params);
                let t_own = ms(t);
                let n = dec.monomers.len();
                let is_mono: Vec<bool> = dec
                    .monomers
                    .iter()
                    .enumerate()
                    .map(|(j, m)| {
                        let src = dec.monomer_sources.get(j).map(|s| s.as_str()).unwrap_or("");
                        !(src.contains("flank")
                            || (m.len() * 10 < dec.period * 7 && (j == 0 || j + 1 == n)))
                    })
                    .collect();
                let t = Instant::now();
                let ck1 = top_eds(&dec.monomers, &is_mono);
                let t_top_ed = ms(t);
                let hor: Vec<(usize, String)> = dec
                    .monomers
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| is_mono[*j])
                    .map(|(j, m)| (j, m.clone()))
                    .collect();
                let t = Instant::now();
                let rec = decompose_hors_to_base(&hor, DEFAULT_MIN_SUBMONOMER_LEN, &params);
                let t_rec = ms(t);

                // Template path (pass 2).
                let t = Instant::now();
                let m = set.assign(&upper);
                let t_assign = ms(t);
                let (mut t_own2, mut t_layout, mut t_ed2, mut t_leaf, mut n_tleaves) = (0.0, 0.0, 0.0, 0.0, 0usize);
                let mut ck2 = 0u64;
                if let Some(m) = m.filter(|m| m.score >= DEFAULT_MIN_TEMPLATE_SCORE) {
                    let w2 = if m.reverse { get_revcomp(&upper) } else { upper.clone() };
                    let t = Instant::now();
                    let dec2 = decompose_array_autocorr(&w2, false, 5000, &params);
                    t_own2 = ms(t);
                    let t = Instant::now();
                    let lay = layout_from_template(&w2, &dec2.monomers, dec2.period, &set.templates[m.template_idx]);
                    t_layout = ms(t);
                    let mono2: Vec<bool> = lay.sources.iter().map(|s| !s.contains("flank")).collect();
                    let t = Instant::now();
                    ck2 = top_eds(&lay.pieces, &mono2);
                    t_ed2 = ms(t);
                    let t = Instant::now();
                    let lr = recursive_result_from_leaves(&lay.leaves, set.templates[m.template_idx].len());
                    t_leaf = ms(t);
                    n_tleaves = lr.base_monomers.len();
                }
                let row = format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{}",
                    r.id, r.sequence.len(), dec.period, n, rec.base_monomers.len(), n_tleaves,
                    t_own, t_top_ed, t_rec, t_assign, t_own2, t_layout, t_ed2, t_leaf, ck1 ^ ck2
                );
                rows.lock().unwrap().push((i, row));
            });
        }
    });
    let mut rows = rows.into_inner().unwrap();
    rows.sort_by_key(|x| x.0);
    let mut f = std::fs::File::create(&args[3]).expect("cannot create output");
    writeln!(f, "array_id\tlength\tperiod\tn_pieces\tn_leaves_own\tn_leaves_tmpl\tt_own\tt_top_ed\tt_rec\tt_assign\tt_own2\tt_layout\tt_ed2\tt_leaf\tchecksum").unwrap();
    for (_, r) in rows {
        writeln!(f, "{}", r).unwrap();
    }
}
