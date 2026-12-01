//! End-to-end checks of `--templates` and `--phase-sync` through the binary:
//! output columns and values, leaf phase in monomers.tsv, the unmatched-array
//! surface, and errors on bad template files.

mod common;
use common::*;

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const SHIFT: usize = 40;
const N_READS: usize = 12;

fn workdir(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    if d.exists() {
        fs::remove_dir_all(&d).unwrap();
    }
    fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_arraysplitter"))
        .args(args)
        .output()
        .expect("failed to start arraysplitter")
}

/// Reads r00..r11 from the simulated HOR array plus one unrelated sequence.
fn write_inputs(dir: &Path) -> (PathBuf, Vec<u8>, String) {
    let (array, a) = simulate_array();
    let reads = simulate_reads(&array, N_READS);
    let mut fa = String::new();
    for (i, r) in reads.iter().enumerate() {
        fa.push_str(&format!(">r{:02}\n{}\n", i, r.seq));
    }
    let mut rng = Rng(7);
    let unrelated: String = (0..3000).map(|_| rng.base() as char).collect();
    fa.push_str(&format!(">unrelated\n{}\n", unrelated));
    let path = dir.join("reads.fa");
    fs::write(&path, fa).unwrap();
    let rotated = format!(
        "{}{}",
        std::str::from_utf8(&a[SHIFT..]).unwrap(),
        std::str::from_utf8(&a[..SHIFT]).unwrap()
    );
    (path, array, rotated)
}

fn read_tsv(path: &Path) -> Vec<HashMap<String, String>> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {}", path.display(), e));
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            assert_eq!(cols.len(), header.len(), "ragged row in {}: {}", path.display(), l);
            header.iter().zip(cols).map(|(h, c)| (h.to_string(), c.to_string())).collect()
        })
        .collect()
}

fn hamming(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

/// Smallest Hamming distance of `leaf` to the array at positions ≡ phase (mod 178).
fn best_at_phase(leaf: &[u8], array: &[u8], phase: usize) -> usize {
    (0..)
        .map(|j| phase + j * MONO)
        .take_while(|&p| p + leaf.len() <= array.len())
        .map(|p| hamming(leaf, &array[p..p + leaf.len()]))
        .min()
        .unwrap()
}

/// Leaves of the reads (not the unrelated array) from monomers.tsv.
fn read_leaves(prefix: &Path) -> Vec<(String, String)> {
    read_tsv(&prefix.with_extension("monomers.tsv"))
        .into_iter()
        .filter(|r| r["type"] == "base_monomer" && r["array_id"].starts_with('r'))
        .map(|r| (r["array_id"].clone(), r["sequence"].clone()))
        .collect()
}

#[test]
fn cli_templates_cut_every_read_at_template_zero_and_flag_unmatched() {
    let dir = workdir("cli_templates");
    let (reads, array, rotated) = write_inputs(&dir);
    let tmpl = dir.join("tmpl.fa");
    fs::write(&tmpl, format!(">cen178 test family\n{}\n", rotated.to_lowercase())).unwrap();
    let prefix = dir.join("out");
    let out = run(&[
        "-i", reads.to_str().unwrap(),
        "-o", prefix.to_str().unwrap(),
        "-t", "2",
        "--templates", tmpl.to_str().unwrap(),
    ]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{}", stderr);
    assert!(stderr.contains("Templates: 1 families"), "{}", stderr);
    assert!(
        stderr.contains("1 of 13 arrays matched no template and were cut at their own anchor"),
        "{}",
        stderr
    );

    let summary = read_tsv(&prefix.with_extension("summary.tsv"));
    assert_eq!(summary.len(), N_READS + 1);
    for row in &summary {
        if row["array_id"] == "unrelated" {
            assert_eq!(row["family_id"], "-");
            assert_eq!(row["phase_source"], "no_template_match");
            let score: f64 = row["template_score"].parse().unwrap();
            assert!(score < 0.05, "{}", score);
            continue;
        }
        let i: usize = row["array_id"][1..].parse().unwrap();
        assert_eq!(row["family_id"], "cen178", "{:?}", row);
        assert_eq!(row["phase_source"], "template_hor", "{:?}", row);
        assert!(row["template_score"].parse::<f64>().unwrap() > 0.3, "{:?}", row);
        assert_eq!(row["cut_sequence"], &rotated.to_uppercase()[..11]);
        // Odd reads were simulated on the reverse strand.
        assert_eq!(row["orientation"], if i % 2 == 1 { "rev" } else { "fwd" }, "{:?}", row);
        assert_eq!(row["status"], "ok");
    }

    let leaves = read_leaves(&prefix);
    assert!(leaves.len() > N_READS * 30, "only {} leaves", leaves.len());
    for (id, seq) in &leaves {
        assert_eq!(seq.len(), MONO, "{} leaf length", id);
        // 1% copy + 1% read substitutions: a leaf at the right phase is within
        // ~12 mismatches; a leaf one or more bp off is ~75% different.
        let d = best_at_phase(seq.as_bytes(), &array, SHIFT);
        assert!(d <= 12, "{} leaf is not at template position 0 (best Hamming {})", id, d);
    }

    let fasta = fs::read_to_string(prefix.with_extension("decomposed.fasta")).unwrap();
    assert!(fasta.contains(" family=cen178 phase=template_hor"), "{}", &fasta[..300]);
    assert!(fasta.contains(">unrelated ") && fasta.contains(" family=- phase=no_template_match"));
}

#[test]
fn cli_default_phase_sync_builds_one_family_and_reruns_identically_from_its_templates() {
    let dir = workdir("cli_phase_sync");
    let (reads, array, _rotated) = write_inputs(&dir);
    let prefix = dir.join("auto");
    // No flags: phase sync is the default.
    let out = run(&["-i", reads.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "-t", "2"]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{}", stderr);

    let tpath = prefix.with_extension("templates.fasta");
    let templates = fs::read_to_string(&tpath).unwrap();
    let headers: Vec<&str> = templates.lines().filter(|l| l.starts_with('>')).collect();
    assert_eq!(headers.len(), 1, "expected one family:\n{}", templates);
    assert!(headers[0].starts_with(">fam1 seed=r"), "{}", headers[0]);

    let summary = read_tsv(&prefix.with_extension("summary.tsv"));
    for row in summary.iter().filter(|r| r["array_id"] != "unrelated") {
        assert_eq!(row["family_id"], "fam1", "{:?}", row);
        assert_eq!(row["phase_source"], "template_hor", "{:?}", row);
    }

    // All leaves of all reads share one strand and phase. The auto template
    // comes from one read's working strand, which may be the reverse of the
    // simulated array, so take strand and phase from the first leaf.
    let rc_array = arraysplitter_rs::get_revcomp(std::str::from_utf8(&array).unwrap()).into_bytes();
    let leaves = read_leaves(&prefix);
    let first = leaves[0].1.as_bytes();
    let (strand, phase) = [&array, &rc_array]
        .iter()
        .enumerate()
        .flat_map(|(si, a)| (0..MONO).map(move |p| (best_at_phase(first, a, p), si, p)))
        .min()
        .map(|(_, si, p)| (si, p))
        .unwrap();
    let target = if strand == 0 { &array } else { &rc_array };
    for (id, seq) in &leaves {
        assert_eq!(seq.len(), MONO, "{} leaf length", id);
        let d = best_at_phase(seq.as_bytes(), target, phase);
        assert!(d <= 12, "{} leaf is off the shared strand/phase {}/{} (best Hamming {})", id, strand, phase, d);
    }

    // Reusing the written templates reproduces the run byte for byte.
    let prefix2 = dir.join("reuse");
    let out2 = run(&[
        "-i", reads.to_str().unwrap(),
        "-o", prefix2.to_str().unwrap(),
        "-t", "3",
        "--templates", tpath.to_str().unwrap(),
    ]);
    assert!(out2.status.success(), "{}", String::from_utf8_lossy(&out2.stderr));
    for ext in ["summary.tsv", "monomers.tsv", "hors.tsv", "decomposed.fasta", "lengths"] {
        assert_eq!(
            fs::read(prefix.with_extension(ext)).unwrap(),
            fs::read(prefix2.with_extension(ext)).unwrap(),
            "{} differs between --phase-sync and --templates <its templates>",
            ext
        );
    }
}

#[test]
fn cli_rejects_bad_templates_and_conflicting_flags() {
    let dir = workdir("cli_bad_templates");
    let (reads, _array, rotated) = write_inputs(&dir);
    let prefix = dir.join("out");

    let bad = dir.join("iupac.fa");
    fs::write(&bad, format!(">cen\n{}R{}\n", &rotated[..50], &rotated[51..])).unwrap();
    let out = run(&["-i", reads.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "--templates", bad.to_str().unwrap()]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(2), "{}", stderr);
    assert!(stderr.contains("template 'cen' has non-ACGT character 'R' at position 50"), "{}", stderr);
    assert!(!prefix.with_extension("summary.tsv").exists(), "no output may be written on a bad template file");

    let empty = dir.join("empty.fa");
    fs::write(&empty, "").unwrap();
    let out = run(&["-i", reads.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "--templates", empty.to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("has no FASTA records"));

    let missing = dir.join("missing.fa");
    let out = run(&["-i", reads.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "--templates", missing.to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("cannot read templates file"));

    let out = run(&[
        "-i", reads.to_str().unwrap(), "-o", prefix.to_str().unwrap(),
        "--templates", bad.to_str().unwrap(), "--phase-sync",
    ]);
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("cannot be used with"));
}

#[test]
fn cli_no_phase_sync_keeps_own_anchors_and_explicit_flag_still_parses() {
    let dir = workdir("cli_no_phase_sync");
    let (reads, _array, _rotated) = write_inputs(&dir);
    let prefix = dir.join("own");
    let out = run(&["-i", reads.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "-t", "2", "--no-phase-sync"]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(!prefix.with_extension("templates.fasta").exists());
    for row in read_tsv(&prefix.with_extension("summary.tsv")) {
        assert_eq!((row["family_id"].as_str(), row["phase_source"].as_str(), row["template_score"].as_str()),
                   ("-", "own_anchor", "-"), "{:?}", row);
    }
    let fasta = fs::read_to_string(prefix.with_extension("decomposed.fasta")).unwrap();
    assert!(!fasta.contains(" family="), "own-anchor headers must not carry family tags");
    // Own-anchor leaves come from the recursive descent, not from a template.
    let sources: std::collections::BTreeSet<String> = read_tsv(&prefix.with_extension("monomers.tsv"))
        .into_iter()
        .filter(|r| r["type"] == "base_monomer")
        .map(|r| r["source"].clone())
        .collect();
    assert!(sources.iter().all(|s| !s.starts_with("template")), "{:?}", sources);

    // The old explicit flag is accepted and equals the default.
    let p_flag = dir.join("flag");
    let p_dflt = dir.join("dflt");
    for (p, extra) in [(&p_flag, Some("--phase-sync")), (&p_dflt, None)] {
        let mut args = vec!["-i", reads.to_str().unwrap(), "-o", p.to_str().unwrap(), "-t", "2"];
        args.extend(extra);
        let o = run(&args);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    }
    assert_eq!(
        fs::read(p_flag.with_extension("monomers.tsv")).unwrap(),
        fs::read(p_dflt.with_extension("monomers.tsv")).unwrap()
    );

    let out = run(&["-i", reads.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "--phase-sync", "--no-phase-sync"]);
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("cannot be used with"));
}

#[test]
fn cli_default_on_short_period_input_runs_and_flags_every_array() {
    let dir = workdir("cli_short_period");
    let fa = dir.join("telo.fa");
    fs::write(&fa, format!(">telo1\n{}\n>telo2\n{}\n", "TTAGGG".repeat(800), "CCCTAA".repeat(500))).unwrap();
    let prefix = dir.join("out");
    let out = run(&["-i", fa.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "-t", "2"]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{}", stderr);
    assert!(stderr.contains("phase sync built no family"), "{}", stderr);
    assert!(stderr.contains("Phase experts: 2 short_period"), "{}", stderr);
    let summary = read_tsv(&prefix.with_extension("summary.tsv"));
    assert_eq!(summary.len(), 2);
    for row in &summary {
        // Short-period repeats are routed to their own anchor, not phased.
        assert_eq!(row["phase_source"], "short_period", "{:?}", row);
        assert_eq!(row["phase_expert"], "short_period", "{:?}", row);
        assert_eq!(row["hor_period"], "6", "{:?}", row);
    }
    assert_eq!(fs::read_to_string(prefix.with_extension("templates.fasta")).unwrap(), "");
}

#[test]
fn cli_template_must_match_the_arrays_own_monomer_period() {
    // Reads of a 178-bp monomer HOR (A B C). Templates: the 178-bp monomer
    // and the 534-bp trimer A+B+C. The trimer shares more 11-mers with the
    // reads (it holds all three variants), but cutting 178-bp monomers on a
    // 534-bp lattice gives HOR units as leaves. Every read must be assigned
    // to the monomer template.
    let dir = workdir("cli_period_gate");
    let (reads, _array, rotated) = write_inputs(&dir);
    let [a, b, c] = simulate_variants();
    let trimer: String = [a, b, c].iter().map(|v| String::from_utf8(v.clone()).unwrap()).collect();
    // The monomer template comes from another locus (a substitution every
    // 14 bp), so the exact trimer scores higher on these reads.
    let mut mono: Vec<u8> = rotated.clone().into_bytes();
    for i in (5..mono.len()).step_by(14) {
        mono[i] = if mono[i] == b'A' { b'C' } else { b'A' };
    }
    let mono = String::from_utf8(mono).unwrap();
    let tmpl = dir.join("tmpl.fa");
    fs::write(&tmpl, format!(">trimer\n{}\n>mono\n{}\n", trimer, mono)).unwrap();
    let prefix = dir.join("out");
    let out = run(&["-i", reads.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "-t", "2", "--templates", tmpl.to_str().unwrap()]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    for row in read_tsv(&prefix.with_extension("summary.tsv")) {
        if row["array_id"] == "unrelated" {
            continue;
        }
        assert_eq!(row["family_id"], "mono", "{:?}", row);
    }

    // Only the trimer: no template of the reads' period, and the summary says so.
    let tmpl2 = dir.join("trimer_only.fa");
    fs::write(&tmpl2, format!(">trimer\n{}\n", trimer)).unwrap();
    let prefix2 = dir.join("out2");
    let out = run(&["-i", reads.to_str().unwrap(), "-o", prefix2.to_str().unwrap(), "-t", "2", "--templates", tmpl2.to_str().unwrap()]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{}", stderr);
    assert!(stderr.contains("matched only templates of another period"), "{}", stderr);
    for row in read_tsv(&prefix2.with_extension("summary.tsv")) {
        if row["array_id"] == "unrelated" {
            continue;
        }
        assert_eq!(row["phase_source"], "no_template_of_period", "{:?}", row);
        assert_eq!(row["family_id"], "-", "{:?}", row);
    }
}


#[test]
fn cli_hor_of_diverged_monomers_is_cut_into_family_monomers() {
    // A 13-monomer HOR of distinct variants (each ~30% from the family
    // monomer, with indels), 5 copies. Given the 113-bp family monomer as a
    // template, the array must be cut into ~113-bp monomers: by descent if
    // its own decomposition stops at the HOR, by the msa expert otherwise.
    let dir = workdir("cli_descent");
    let mut rng = Rng(77);
    let t: Vec<u8> = (0..113).map(|_| rng.base()).collect();
    let mutate = |rng: &mut Rng, s: &[u8], rate: usize| -> Vec<u8> {
        let mut out = Vec::new();
        for &b in s {
            let r = rng.below(1000);
            if r < rate / 3 { continue; }
            if r < 2 * rate / 3 { out.push(rng.base()); }
            if rng.below(1000) < rate / 3 { out.push(rng.base()); } else { out.push(b); }
        }
        out
    };
    let variants: Vec<Vec<u8>> = (0..13).map(|_| mutate(&mut rng, &t, 300)).collect();
    let mut arr = Vec::new();
    for _ in 0..5 {
        for v in &variants {
            arr.extend(mutate(&mut rng, v, 10));
        }
    }
    let fa = dir.join("hor.fa");
    fs::write(&fa, format!(">hor\n{}\n", String::from_utf8(arr).unwrap())).unwrap();
    let tmpl = dir.join("t.fa");
    fs::write(&tmpl, format!(">mono\n{}\n", String::from_utf8(t).unwrap())).unwrap();
    let prefix = dir.join("out");
    let out = run(&["-i", fa.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "-t", "1", "--templates", tmpl.to_str().unwrap()]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{}", stderr);
    let own = run(&["-i", fa.to_str().unwrap(), "-o", dir.join("own").to_str().unwrap(), "-t", "1", "--no-phase-sync"]);
    assert!(own.status.success());
    let own_row = &read_tsv(&dir.join("own").with_extension("summary.tsv"))[0];
    let row = &read_tsv(&prefix.with_extension("summary.tsv"))[0];
    let mp: usize = row["mono_period"].parse().unwrap();
    let n: usize = row["mono_n_monomers"].parse().unwrap();
    assert!((106..=120).contains(&mp), "mono_period {} ({:?})", mp, row);
    assert!(n >= 55, "only {} monomers ({:?})", n, row);
    let own_mp: usize = own_row["mono_period"].parse().unwrap();
    if own_mp > 200 {
        assert_eq!(row["phase_expert"], "descent", "own leaf period {} but expert {:?}", own_mp, row["phase_expert"]);
    }
    eprintln!("own mono_period {} -> {} via {} ({} monomers)", own_mp, mp, row["phase_expert"], n);
}

#[test]
fn cli_mixed_array_cuts_the_long_repeat_and_its_own_short_period() {
    // A read end of telomere-like 7-bp repeat (6 kb) followed by 15 copies of
    // a 178-bp monomer: the own period is the 7-mer, so v1.11 left the
    // monomers to the short-period expert. The structure model cuts the
    // monomers at the family template and the 7-mer stretch, a read-end
    // flank, by the array's own short period.
    let dir = workdir("cli_mixed");
    let mut rng = Rng(91);
    let t: Vec<u8> = (0..178).map(|_| rng.base()).collect();
    let mut arr: Vec<u8> = b"TTTAGGG".iter().cycle().take(6006).copied().collect();
    rng.mutate(&mut arr, 5);
    let tel_end = arr.len();
    for _ in 0..15 {
        let mut m = t.clone();
        rng.mutate(&mut m, 50);
        arr.extend(m);
    }
    let fa = dir.join("mixed.fa");
    fs::write(&fa, format!(">mixed\n{}\n", String::from_utf8(arr.clone()).unwrap())).unwrap();
    // A dimer template of the same monomer shares more 11-mers; the monomer
    // family must still win (A. thaliana CEN178 reads and the 355-bp family).
    let tmpl = dir.join("t.fa");
    let mut second = t.clone();
    rng.mutate(&mut second, 50);
    let (ts, t2) = (String::from_utf8(t).unwrap(), String::from_utf8(second).unwrap());
    fs::write(&tmpl, format!(">dimer\n{}{}\n>mono\n{}\n", ts, t2, ts)).unwrap();
    let prefix = dir.join("out");
    let out = run(&["-i", fa.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "-t", "1", "--templates", tmpl.to_str().unwrap()]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let row = &read_tsv(&prefix.with_extension("summary.tsv"))[0];
    assert_eq!(row["phase_expert"], "mixed", "{:?}", row);
    assert_eq!(row["family_id"], "mono", "the monomer family, not the dimer");
    assert!(row["structure"].split(',').any(|f| f == "mixed"), "structure {:?}", row["structure"]);
    let mp: usize = row["mono_period"].parse().unwrap();
    assert!((170..=186).contains(&mp), "mono_period {} must be the long repeat's", mp);
    let leaves: Vec<HashMap<String, String>> = read_tsv(&prefix.with_extension("monomers.tsv"))
        .into_iter()
        .filter(|r| r["type"] == "base_monomer")
        .collect();
    let len = |r: &HashMap<String, String>| r["length"].parse::<usize>().unwrap();
    let mono: Vec<usize> = leaves.iter().filter(|r| r["source"].starts_with("template")).map(len).collect();
    assert!(mono.iter().filter(|&&l| (170..=186).contains(&l)).count() >= 12, "family monomers {:?}", mono);
    let short: Vec<usize> = leaves.iter().filter(|r| r["source"] == "own_in_spacer").map(len).collect();
    assert!(short.iter().sum::<usize>() * 10 >= tel_end * 9, "own short pieces cover {} of the {}-bp 7-mer stretch", short.iter().sum::<usize>(), tel_end);
    assert!(short.iter().all(|&l| l <= 14), "own short pieces must be the 7-mer period: {:?}", &short[..short.len().min(20)]);
    // Leaves and flanks tile the array.
    let leaf_bp: usize = leaves.iter().map(len).sum();
    assert!(leaf_bp + 2 * 178 >= arr.len(), "leaves cover {} of {}", leaf_bp, arr.len());
}

#[test]
fn cli_micro_inversion_below_five_percent_cuts_both_strands_at_phase_zero() {
    let dir = workdir("cli_micro_inversion");
    let mut rng = Rng(105);
    let t: Vec<u8> = (0..178).map(|_| rng.base()).collect();
    let ts = String::from_utf8(t.clone()).unwrap();
    let trc = arraysplitter_rs::get_revcomp(&ts);

    let mut arr = String::with_capacity(60 * 178);
    for k in 0..60 {
        if k == 20 || k == 21 {
            let mut m = trc.clone().into_bytes();
            rng.mutate(&mut m, 20);
            arr.push_str(&String::from_utf8(m).unwrap());
        } else {
            let mut m = t.clone();
            rng.mutate(&mut m, 20);
            arr.push_str(&String::from_utf8(m).unwrap());
        }
    }
    let fa = dir.join("micro.fa");
    fs::write(&fa, format!(">fwd\n{}\n>rev\n{}\n", arr, arraysplitter_rs::get_revcomp(&arr))).unwrap();
    let tmpl = dir.join("t.fa");
    fs::write(&tmpl, format!(">cen\n{}\n", ts)).unwrap();

    let prefix = dir.join("out");
    let out = run(&["-i", fa.to_str().unwrap(), "-o", prefix.to_str().unwrap(), "-t", "2", "--templates", tmpl.to_str().unwrap()]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));

    let summary = read_tsv(&prefix.with_extension("summary.tsv"));
    assert_eq!(summary.len(), 2);
    for row in &summary {
        assert_eq!(row["phase_expert"], "kmer", "{:?}", row);
        assert_eq!(row["structure"], "inversion", "{:?}", row);
        assert_eq!(row["mono_n_monomers"], "60", "{:?}", row);
    }
    let leaves: Vec<HashMap<String, String>> = read_tsv(&prefix.with_extension("monomers.tsv"))
        .into_iter()
        .filter(|r| r["array_id"] == "fwd" && r["type"] == "base_monomer")
        .collect();
    assert_eq!(leaves.len(), 60);
    assert_eq!(leaves.iter().filter(|r| r["source"] == "template").count(), 58);
    assert_eq!(leaves.iter().filter(|r| r["source"] == "template_rc").count(), 2);
}

#[test]
fn cli_lpt_spool_natural_order_and_duplicate_id_fallback() {
    let dir = workdir("cli_lpt_spool");
    let mut rng = Rng(209);
    let unit: Vec<u8> = (0..120).map(|_| rng.base()).collect();
    let make_arr = |rng: &mut Rng, copies: usize| -> String {
        let mut s = String::with_capacity(copies * 120);
        for _ in 0..copies {
            let mut m = unit.clone();
            rng.mutate(&mut m, 4);
            s.push_str(&String::from_utf8(m).unwrap());
        }
        s
    };

    // Out-of-order IDs of very different lengths (LPT runs chrW_big first, chr2 last,
    // while output must be sorted chr1 -> chr2 -> chr10 -> chrW_big).
    let fa_ord = dir.join("ord.fa");
    let a10 = make_arr(&mut rng, 25);
    let a2 = make_arr(&mut rng, 8);
    let aw = make_arr(&mut rng, 90);
    let a1 = make_arr(&mut rng, 15);
    fs::write(
        &fa_ord,
        format!(">chr10\n{}\n>chr2\n{}\n>chrW_big\n{}\n>chr1\n{}\n", a10, a2, aw, a1),
    )
    .unwrap();

    let p_ord = dir.join("out_ord");
    let out = run(&["-i", fa_ord.to_str().unwrap(), "-o", p_ord.to_str().unwrap(), "-t", "3"]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let ids: Vec<String> = read_tsv(&p_ord.with_extension("summary.tsv"))
        .into_iter()
        .map(|r| r["array_id"].clone())
        .collect();
    assert_eq!(ids, vec!["chr1", "chr2", "chr10", "chrW_big"]);

    // Numerically tied IDs (`chr01` vs `chr1`) trigger `needs_disk_sort` fallback cleanly.
    let fa_dup = dir.join("dup.fa");
    fs::write(&fa_dup, format!(">chr10\n{}\n>chr01\n{}\n>chr1\n{}\n", a10, a2, a1)).unwrap();
    let p_dup = dir.join("out_dup");
    let out2 = run(&["-i", fa_dup.to_str().unwrap(), "-o", p_dup.to_str().unwrap(), "-t", "2"]);
    assert!(out2.status.success(), "{}", String::from_utf8_lossy(&out2.stderr));
    let ids2: Vec<String> = read_tsv(&p_dup.with_extension("summary.tsv"))
        .into_iter()
        .map(|r| r["array_id"].clone())
        .collect();
    assert_eq!(ids2, vec!["chr01", "chr1", "chr10"]);
}
