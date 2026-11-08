//! Print the descent criteria for one array and every template of a family
//! file: multiplicity, support, aligned coverage and identity on a sample
//! window, and the cost against the same window shuffled.
//!
//!   cargo run --release --example descent_probe -- <arrays.fa> <array_id_prefix> <templates.fa> <leaf_period>

use arraysplitter_rs::{get_revcomp, periodic::wrap_align, read_fasta, TemplateSet};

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
        eprintln!("usage: descent_probe <arrays.fa> <array_id_prefix> <templates.fa> <leaf_period>");
        std::process::exit(2);
    }
    let recs = read_fasta(&a[1]).expect("arrays");
    let r = recs.iter().find(|r| r.id.starts_with(&a[2])).expect("array id prefix not found");
    let set = TemplateSet::from_fasta(&a[3]).expect("templates");
    let p: usize = a[4].parse().unwrap();
    let up = r.sequence.to_uppercase();
    let canon = if arraysplitter_rs::is_canonical_orientation(&up) { up.clone() } else { get_revcomp(&up) };
    let max_len = p * 10 / 18;
    let w = canon.len().min(3 * p + 2 * max_len).min(20_000);
    let fwd = &canon.as_bytes()[..w];
    let rc = get_revcomp(&canon);
    let rev = &rc.as_bytes()[..w];
    let null = shuffled(fwd);
    println!("array {} len {} leaf_period {} window {}", r.id, canon.len(), p, w);
    println!("tmpl    len   k  unit_dev  support  strand  cov    ident  real   null   gain");
    for t in &set.templates {
        let l = t.len();
        if l < 22 || l > max_len {
            continue;
        }
        let k = ((p as f64) / (l as f64)).round().max(1.0);
        let dev = ((p as f64 / k) - l as f64).abs() / l as f64;
        let sup = t.description.split_whitespace().find_map(|x| x.strip_prefix("support=")).unwrap_or("-");
        let best = [("+", fwd), ("-", rev)]
            .into_iter()
            .filter_map(|(s, q)| wrap_align(q, t.seq.as_bytes()).map(|x| (s, x)))
            .min_by_key(|(_, x)| x.cost);
        if let Some((s, x)) = best {
            let cov = 1.0 - x.spacer_bases() as f64 / w as f64;
            let real = x.cost as f64 / 100.0 / w as f64;
            let n = wrap_align(&null, t.seq.as_bytes()).map(|n| n.cost as f64 / 100.0 / w as f64).unwrap_or(f64::NAN);
            println!("{:<7} {:>4} {:>3}  {:>7.3}  {:>7}  {:>6}  {:.3}  {:.3}  {:.3}  {:.3}  {:.3}", t.id, l, k, dev, sup, s, cov, x.aligned_identity(), real, n, n - real);
            if !t.variants.is_empty() {
                let mix = t.all_variants();
                let q = if s == "+" { fwd } else { rev };
                if let Some(m) = arraysplitter_rs::periodic::wrap_align_mix(q, &mix) {
                    let mcov = 1.0 - m.spacer_bases() as f64 / w as f64;
                    let mreal = m.cost as f64 / 100.0 / w as f64;
                    let mn = arraysplitter_rs::periodic::wrap_align_mix(&null, &mix).map(|n| n.cost as f64 / 100.0 / w as f64).unwrap_or(f64::NAN);
                    println!("  + mixture of {} variants: cov {:.3}  ident {:.3}  real {:.3}  null {:.3}  gain {:.3}", mix.len(), mcov, m.aligned_identity(), mreal, mn, mn - mreal);
                }
            }
        }
    }
}
