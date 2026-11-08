//! Wall time of the structure model's routing tests per array, against the
//! v1.11 descent, to find what the default run spends on them.
//!
//!   cargo run --release --example structure_profile -- <arrays.fa> <templates.fa> <own.summary.tsv> <out.tsv> [min_period=50]
//!
//! `own.summary.tsv` is a `--no-phase-sync` summary of the same input: its
//! mono_period is the own leaf period the router sees. Per array (canonical
//! strand): leaf < min_period -> find_mixed; else find_descent (v1.11) and
//! find_descent_structured. Columns: array_id, length, leaf_period, test,
//! seconds, result.

use arraysplitter_rs::{
    get_revcomp, is_canonical_orientation,
    phase_msa::find_descent,
    read_fasta,
    structure::{find_descent_structured, find_mixed},
    TemplateSet,
};
use std::collections::HashMap;
use std::io::Write;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 5 {
        eprintln!("usage: structure_profile <arrays.fa> <templates.fa> <own.summary.tsv> <out.tsv> [min_period]");
        std::process::exit(2);
    }
    let recs = read_fasta(&a[1]).expect("arrays");
    let set = TemplateSet::from_fasta(&a[2]).expect("templates");
    let min_period: usize = a.get(5).map(|x| x.parse().expect("min_period")).unwrap_or(50);
    let text = std::fs::read_to_string(&a[3]).expect("summary");
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().expect("empty summary").split('\t').collect();
    let col = |name: &str| head.iter().position(|h| *h == name).unwrap_or_else(|| panic!("no column {}", name));
    let (ci, cp) = (col("array_id"), col("mono_period"));
    let leaf: HashMap<String, usize> = lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .map(|f| (f[ci].to_string(), f[cp].parse().unwrap_or(0)))
        .collect();
    let mut out = std::fs::File::create(&a[4]).expect("out");
    writeln!(out, "array_id\tlength\tleaf_period\ttest\tseconds\tresult").unwrap();
    let mut total: HashMap<&str, f64> = HashMap::new();
    for r in &recs {
        let up = r.sequence.to_uppercase();
        let canon = if is_canonical_orientation(&up) { up } else { get_revcomp(&up) };
        let p = *leaf.get(&r.id).unwrap_or_else(|| panic!("{} not in summary", r.id));
        if p == 0 || p >= canon.len() {
            continue;
        }
        let mut row = |test: &'static str, f: &mut dyn FnMut() -> String| {
            let t = Instant::now();
            let res = f();
            let s = t.elapsed().as_secs_f64();
            *total.entry(test).or_insert(0.0) += s;
            writeln!(out, "{}\t{}\t{}\t{}\t{:.3}\t{}", r.id, canon.len(), p, test, s, res).unwrap();
        };
        if p < min_period {
            row("find_mixed", &mut || format!("{:?}", find_mixed(&canon, min_period, &set)));
        } else {
            row("find_descent_v111", &mut || format!("{:?}", find_descent(&canon, p, &set)));
            row("find_descent_structured", &mut || format!("{:?}", find_descent_structured(&canon, p, &set).map(|d| (d.template_idx, d.turn_yield))));
        }
    }
    let mut t: Vec<_> = total.into_iter().collect();
    t.sort_by(|x, y| x.0.cmp(y.0));
    for (k, v) in t {
        eprintln!("{} {:.1} s", k, v);
    }
}
