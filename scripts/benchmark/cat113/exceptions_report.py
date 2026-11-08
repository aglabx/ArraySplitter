#!/usr/bin/env python3
"""Collect the cat113 fields that get no 108-116-bp unit, for a visual report.

For every field of every haplotype it records the nhmmer 113-bp calls (position, strand, length), and for the
failing fields also the ArraySplitter pieces (flanks and leaves, in array coordinates), a binned 11-mer dot plot
of a window and the strand pattern of the calls. Output: one JSON file.

  exceptions_report.py <run_dir/asplit_new> <fastan_dir> <reference_dir> <out.json> [prefix=d32k]
"""
import json
import sys
from collections import defaultdict

UNIT_LO, UNIT_HI = 108, 116
K = 11
BINS = 260
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    recs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        recs[name] = "".join(buf)
    return recs


def read_tsv(path):
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def array_region(array_id):
    # "A2|CM123155.1:61257136-61258699|1564bp|calls=11|calls_minus=11" -> (chrom, start0, end)
    loc = array_id.split("|")[1]
    chrom, rng = loc.rsplit(":", 1)
    a, b = rng.split("-")
    return chrom, int(a) - 1, int(b)


def calls_in(bed, chrom, s, e):
    out = []
    for c, a, b, strand in bed.get(chrom, []):
        if a >= s and b <= e:
            out.append({"start": a - s, "end": b - s, "strand": strand})
    return out


def pieces(array_id, length, orient, hors, monos):
    """Flanks and leaves in forward array coordinates. Raises if they do not tile the array."""
    flanks = [r for r in hors if r["type"] == "flank"]
    left = [r for r in flanks if "left" in r["source"]]
    right = [r for r in flanks if "right" in r["source"]]
    other = [r for r in flanks if r not in left and r not in right]
    if other:
        raise ValueError(f"{array_id}: flank without side: {[r['source'] for r in other]}")
    leaves = sorted((r for r in monos if r["type"] == "base_monomer"), key=lambda r: int(r["idx"]))
    seq = [("flank", r["source"], int(r["length"]), None) for r in left]
    seq += [("leaf", r["source"], int(r["length"]), r["ed_tmpl"]) for r in leaves]
    seq += [("flank", r["source"], int(r["length"]), None) for r in right]
    total = sum(p[2] for p in seq)
    if total != length:
        raise ValueError(f"{array_id}: pieces cover {total} of {length} bp")
    out, pos = [], 0
    for kind, src, ln, ed in seq:
        a, b = pos, pos + ln
        if orient == "rev":  # pieces run along the reverse complement
            a, b = length - b, length - a
        out.append({"kind": kind, "source": src, "start": a, "end": b, "ed": None if ed in (None, "NA") else int(float(ed))})
        pos += ln
    out.sort(key=lambda p: p["start"])
    return out


def dotplot(seq, bins=BINS):
    """Binned counts of shared 11-mers: same strand (+) and reverse complement (-)."""
    n = len(seq)
    step = max(1, -(-n // bins))
    nb = -(-n // step)
    idx = defaultdict(list)
    for i in range(n - K + 1):
        idx[seq[i:i + K]].append(i)
    fwd = defaultdict(int)
    rev = defaultdict(int)
    for i in range(n - K + 1):
        w = seq[i:i + K]
        for j in idx.get(w, ()):
            if j != i:
                fwd[(i // step, j // step)] += 1
        for j in idx.get(revcomp(w), ()):
            rev[(i // step, j // step)] += 1
    return {"step": step, "n": nb, "len": n,
            "fwd": [[a, b, c] for (a, b), c in fwd.items()],
            "rev": [[a, b, c] for (a, b), c in rev.items()]}


def strand_runs(calls):
    runs = []
    for c in calls:
        if runs and runs[-1][0] == c["strand"]:
            runs[-1][1] += 1
        else:
            runs.append([c["strand"], 1])
    return runs


def main():
    run, fastan, ref, out = sys.argv[1:5]
    prefix = sys.argv[5] if len(sys.argv) > 5 else "d32k"
    report = {"fields": [], "exceptions": []}
    for hap in ("pat", "mat"):
        seqs = read_fasta(f"{fastan}/{hap}.fa")
        bed = defaultdict(list)
        with open(f"{ref}/calls_{hap}.bed") as f:
            for line in f:
                c, a, b, name = line.split()[:4]
                bed[c].append((c, int(a), int(b), name.rsplit(":", 1)[1]))
        summary = read_tsv(f"{run}/{hap}_{prefix}.summary.tsv")
        hors = defaultdict(list)
        for r in read_tsv(f"{run}/{hap}_{prefix}.hors.tsv"):
            hors[r["array_id"]].append(r)
        monos = defaultdict(list)
        for r in read_tsv(f"{run}/{hap}_{prefix}.monomers.tsv"):
            monos[r["array_id"]].append(r)
        for s in summary:
            aid = s["array_id"]
            if aid not in seqs:
                raise KeyError(f"{hap}: {aid} not in {hap}.fa")
            seq = seqs[aid].upper()
            chrom, a, b = array_region(aid)
            if b - a != len(seq):
                raise ValueError(f"{aid}: header span {b - a} != sequence {len(seq)}")
            calls = calls_in(bed, chrom, a, b)
            called = sum(c["end"] - c["start"] for c in calls)
            switches = sum(1 for x, y in zip(calls, calls[1:]) if x["strand"] != y["strand"])
            mono = int(s["mono_period"]) if s["mono_period"].isdigit() else 0
            ok = UNIT_LO <= mono <= UNIT_HI
            row = {"hap": hap, "id": aid, "field": aid.split("|")[0], "len": len(seq), "calls": len(calls),
                   "called_frac": round(called / len(seq), 3), "strand_switches": switches,
                   "minus": sum(c["strand"] == "-" for c in calls),
                   "hor_period": s["hor_period"], "mono_period": mono, "n_mono": s["mono_n_monomers"],
                   "expert": s["phase_expert"], "phase_source": s["phase_source"], "family": s["family_id"],
                   "homogeneity": s["homogeneity"], "period_classes": s["period_classes"], "ok": ok}
            report["fields"].append(row)
            if ok:
                continue
            ps = pieces(aid, len(seq), s["orientation"], hors[aid], monos[aid])
            hp = int(s["hor_period"]) if s["hor_period"].isdigit() else 0
            # Window: the whole array when short, else three HOR units (at least 4 kb) from the middle.
            span = max(3 * hp, 4000) if hp > 0 else 4000
            if len(seq) <= max(span, 8000):
                w0, w1 = 0, len(seq)
            else:
                mid = len(seq) // 2
                w0 = next((p["start"] for p in ps if p["kind"] == "leaf" and p["start"] >= mid), mid)
                w1 = min(len(seq), w0 + span)
            wcalls = [c for c in calls if c["start"] >= w0 and c["end"] <= w1]
            ex = dict(row)
            ex.update({"window": [w0, w1], "calls_window": wcalls, "strand_runs": strand_runs(calls),
                       "call_lengths": sorted(c["end"] - c["start"] for c in calls),
                       "pieces_window": [p for p in ps if p["end"] > w0 and p["start"] < w1],
                       "leaf_lengths": sorted(p["end"] - p["start"] for p in ps if p["kind"] == "leaf"),
                       "dotplot": dotplot(seq[w0:w1])})
            report["exceptions"].append(ex)
            print(f"{hap} {aid[:40]} len={len(seq)} calls={len(calls)} called={row['called_frac']} "
                  f"switches={switches} mono={mono} window={w0}-{w1}", file=sys.stderr)
    with open(out, "w") as f:
        json.dump(report, f, separators=(",", ":"))


if __name__ == "__main__":
    main()
