//! Turns of the two-strand periodic alignment of one array to one family, for
//! calibrating the background against reference monomer calls: one TSV line
//! per turn of the array (`real`) and of the same array shuffled (`null`).
//!
//!   cargo run --release --example turn_probe -- <arrays.fa> <array_id_prefix> <templates.fa> <family_id> [spacer_base=45] [max_len=60000] [rounds=0] [hor_period=0]
//!
//! With rounds > 0 the array's own monomer types are learned from its turns
//! (`structure::fit_self_trained`; hor_period > 0 groups them by HOR offset).
//!
//! Columns: kind, array_id, start, end, len, strand (+/-, forward FASTA
//! coordinates), cycle, edits (hundredths), rate (edits per base).

use arraysplitter_rs::{
    periodic::{Costs, Segment, DEFAULT_COSTS},
    read_fasta,
    structure::fit_self_trained,
    TemplateSet,
};

fn shuffled(s: &[u8]) -> Vec<u8> {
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

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 5 {
        eprintln!("usage: turn_probe <arrays.fa> <array_id_prefix> <templates.fa> <family_id> [spacer_base] [max_len]");
        std::process::exit(2);
    }
    let recs = read_fasta(&a[1]).expect("arrays");
    let r = recs.iter().find(|r| r.id.starts_with(&a[2])).unwrap_or_else(|| panic!("array id prefix {} not found", a[2]));
    let set = TemplateSet::from_fasta(&a[3]).expect("templates");
    let t = set.templates.iter().find(|t| t.id == a[4]).unwrap_or_else(|| panic!("family {} not in templates", a[4]));
    let spacer_base: u32 = a.get(5).map(|x| x.parse().expect("spacer_base")).unwrap_or(DEFAULT_COSTS.spacer_base);
    let max_len: usize = a.get(6).map(|x| x.parse().expect("max_len")).unwrap_or(60_000);
    let rounds: usize = a.get(7).map(|x| x.parse().expect("rounds")).unwrap_or(0);
    let hor: usize = a.get(8).map(|x| x.parse().expect("hor_period")).unwrap_or(0);
    let costs = Costs { spacer_base, ..DEFAULT_COSTS };
    let seq = r.sequence.to_uppercase();
    let s = &seq.as_bytes()[..seq.len().min(max_len)];
    let id = r.id.split('|').take(2).collect::<Vec<_>>().join("|");
    let variants = t.all_variants();
    for (kind, x) in [("real", s.to_vec()), ("null", shuffled(s))] {
        let f = fit_self_trained(&x, &variants, if hor > 0 { Some(hor) } else { None }, rounds, &costs).expect("alignment");
        let w = &f.alignment;
        let nv = f.variants.len();
        for tr in &w.turns {
            let strand = if f.reverse(tr.cycle) { '-' } else { '+' };
            let len = tr.end - tr.start;
            println!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}", kind, id, tr.start, tr.end, len, strand, tr.cycle, tr.edits, tr.edits as f64 / 100.0 / len as f64);
        }
        let spacer: usize = w.segments.iter().map(|g| match g { Segment::Spacer { start, end } => end - start, _ => 0 }).sum();
        eprintln!("{} {} len {} template {} ({} bp, {} variants, {} learned in {} rounds) turns {} spacer {:.3}", kind, id, x.len(), t.id, t.len(), f.n_given, nv - f.n_given, f.rounds, w.turns.len(), spacer as f64 / x.len() as f64);
    }
}
