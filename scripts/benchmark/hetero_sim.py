#!/usr/bin/env python3
"""
Synthetic benchmark for heterogeneous higher-order repeats (HORs), structural
HOR copy perturbations (slot deletions, duplications, truncated terminal copies),
and local strand micro-inversions on the dihedral phase lattice (S^1 x| Z_2).

Usage:
    python3 hetero_sim.py <arraysplitter_bin> <work_dir>
"""
import bisect
import collections
import csv
import hashlib
import os
import random
import subprocess
import sys

BASES = "ACGT"
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def edit_distance(a: str, b: str) -> int:
    n, m = len(a), len(b)
    prev = list(range(m + 1))
    curr = [0] * (m + 1)
    for i in range(1, n + 1):
        curr[0] = i
        ai = a[i - 1]
        for j in range(1, m + 1):
            cost = 0 if ai == b[j - 1] else 1
            v = prev[j] + 1
            ins = curr[j - 1] + 1
            diag = prev[j - 1] + cost
            if ins < v:
                v = ins
            if diag < v:
                v = diag
            curr[j] = v
        prev, curr = curr, prev
    return prev[m]


def mutate_seq(seq: str, rng: random.Random, sub_rate: float, indel_rate: float, site_weights=None) -> str:
    out = []
    i = 0
    n = len(seq)
    while i < n:
        w = site_weights[i] if (site_weights is not None and i < len(site_weights)) else 1.0
        r = rng.random()
        if r < indel_rate * w * 0.5 and n > 30:
            step = 2 if rng.random() < 0.3 else 1
            i += step
            continue
        if r < indel_rate * w:
            ins_len = 2 if rng.random() < 0.3 else 1
            for _ in range(ins_len):
                out.append(BASES[rng.randrange(4)])
        b = seq[i]
        p_sub = min(0.75, sub_rate * w)
        if rng.random() < p_sub:
            choices = [x for x in BASES if x != b]
            out.append(choices[rng.randrange(3)])
        else:
            out.append(b)
        i += 1
    return "".join(out)


def random_nonhomopoly_dna(length: int, rng: random.Random) -> str:
    out = []
    for _ in range(length):
        while True:
            b = BASES[rng.randrange(4)]
            if len(out) >= 3 and out[-1] == b and out[-2] == b and out[-3] == b:
                continue
            out.append(b)
            break
    s = "".join(out)
    if s.count("A") <= s.count("T"):
        s = rc(s)
    return s


def make_site_weights(length: int, rng: random.Random, conserved_boxes: bool) -> list:
    if not conserved_boxes:
        return [1.0] * length
    # Realistic centromeric monomer rate profile (cf. cat 113-bp logo, Figure 2C):
    # three moderately conserved 9-bp stems (0.18x mutation rate) amidst hypervariable loops (1.28x),
    # normalised to mean weight 1.0 so overall ~46% pairwise divergence is preserved.
    raw = [1.28] * length
    for start in (8, 46, 86):
        for j in range(start, min(length, start + 9)):
            raw[j] = 0.18
    mean_w = sum(raw) / len(raw)
    return [x / mean_w for x in raw]


def make_hetero_slots(
    rng: random.Random,
    p_base: int,
    m_slots: int,
    slot_sub: float,
    slot_indel: float,
    conserved_boxes: bool = True,
):
    anc = random_nonhomopoly_dna(p_base, rng)
    weights = make_site_weights(p_base, rng, conserved_boxes)
    slots = []
    for _ in range(m_slots):
        while True:
            s = mutate_seq(anc, rng, slot_sub, slot_indel, weights)
            if int(0.93 * p_base) <= len(s) <= int(1.07 * p_base):
                slots.append(s)
                break
    adj_divs = []
    for k in range(m_slots):
        s1, s2 = slots[k], slots[(k + 1) % m_slots]
        adj_divs.append(edit_distance(s1, s2) / max(len(s1), len(s2)))
    adj_divs.sort()
    return anc, slots, adj_divs[len(adj_divs) // 2]


def build_hetero_fixture(
    fid: str,
    seed: int,
    m_slots: int,
    n_copies: int,
    slot_sub: float = 0.31,
    slot_indel: float = 0.03,
    copy_sub: float = 0.01,
    copy_indel: float = 0.003,
    conserved_boxes: bool = True,
    del_frac: float = 0.0,
    dup_frac: float = 0.0,
    trunc_flanks: bool = False,
):
    rng = random.Random(seed)
    anc, slots, med_div = make_hetero_slots(rng, 113, m_slots, slot_sub, slot_indel, conserved_boxes)
    pieces = []
    truth_monomers = []  # (start, end, copy_id, slot_id, strand, is_perturbed_copy)
    pos = 0

    if trunc_flanks:
        flank_l = random_nonhomopoly_dna(450, rng)
        pieces.append(flank_l)
        pos += len(flank_l)
        for s_idx in range(m_slots - 11, m_slots):
            m_seq = mutate_seq(slots[s_idx], rng, copy_sub, copy_indel)
            pieces.append(m_seq)
            truth_monomers.append((pos, pos + len(m_seq), -1, s_idx, "+", True))
            pos += len(m_seq)

    del_slot = m_slots // 2
    dup_slot = m_slots // 3
    for c in range(n_copies):
        is_del = del_frac > 0 and (2 <= c < n_copies - 2) and ((c * 7) % int(round(1.0 / del_frac)) == 0)
        is_dup = dup_frac > 0 and (2 <= c < n_copies - 2) and ((c * 7) % int(round(1.0 / dup_frac)) == 0)
        pert = is_del or is_dup
        for s_idx in range(m_slots):
            if is_del and s_idx == del_slot:
                continue
            reps = 2 if (is_dup and s_idx == dup_slot) else 1
            for _ in range(reps):
                m_seq = mutate_seq(slots[s_idx], rng, copy_sub, copy_indel)
                pieces.append(m_seq)
                truth_monomers.append((pos, pos + len(m_seq), c, s_idx, "+", pert))
                pos += len(m_seq)

    if trunc_flanks:
        for s_idx in range(13):
            m_seq = mutate_seq(slots[s_idx], rng, copy_sub, copy_indel)
            pieces.append(m_seq)
            truth_monomers.append((pos, pos + len(m_seq), n_copies, s_idx, "+", True))
            pos += len(m_seq)
        flank_r = random_nonhomopoly_dna(450, rng)
        pieces.append(flank_r)
        pos += len(flank_r)

    seq = "".join(pieces)
    hor_len = sum(len(x) for x in slots)
    return {
        "id": fid,
        "seq": seq,
        "truth": truth_monomers,
        "m_slots": m_slots,
        "p_mono": 113,
        "p_hor": hor_len,
        "med_adj_div": med_div,
        "anc": anc,
        "slots": slots,
    }


def build_hom_inversion_fixture(fid: str, seed: int, n_total: int = 800, n_inv: int = 20):
    rng = random.Random(seed)
    mono = random_nonhomopoly_dna(191, rng)
    while mono.count("A") < mono.count("T") + 12:
        mono = random_nonhomopoly_dna(191, rng)
    pieces = []
    truth = []
    pos = 0
    inv_start_idx = n_total // 2
    inv_end_idx = inv_start_idx + n_inv
    bp1 = bp2 = 0
    for i in range(n_total):
        if i == inv_start_idx:
            bp1 = pos
        if i == inv_end_idx:
            bp2 = pos
        m_seq = mutate_seq(mono, rng, 0.025, 0.002)
        strand = "-" if (inv_start_idx <= i < inv_end_idx) else "+"
        if strand == "-":
            m_seq = rc(m_seq)
        pieces.append(m_seq)
        truth.append((pos, pos + len(m_seq), i, 0, strand, False))
        pos += len(m_seq)
    return {
        "id": fid,
        "seq": "".join(pieces),
        "truth": truth,
        "m_slots": 1,
        "p_mono": 191,
        "p_hor": 191,
        "med_adj_div": 0.05,
        "bp": (bp1, bp2),
        "template": mono,
    }


def build_het_family_trio(seed: int):
    """Three arrays of one 113-bp heterogeneous satellite family (modelling cat fields across chromosomes):
      1. monomer_field: 250 diverged monomers without HOR (seeds the family consensus in pass 1, like cat monomer fields)
      2. hor12_fwd: 35 copies of a 12-mer heterogeneous HOR (~46% adjacent divergence)
      3. hor12_inv_spacer: 12 forward HORs + 6 inverted minus-strand HORs + 210-bp non-monomer spacer + 12 forward HORs
    """
    rng = random.Random(seed)
    anc, slots, med_div = make_hetero_slots(rng, 113, 12, 0.30, 0.03, conserved_boxes=True)

    # 1. Monomer-only field (diverged ~18% around ancestral backbone)
    pm, tm, pos = [], [], 0
    for i in range(250):
        m = mutate_seq(anc, rng, 0.14, 0.01)
        pm.append(m)
        tm.append((pos, pos + len(m), i, 0, "+", False))
        pos += len(m)

    # 2. Clean 12-mer heterogeneous HOR array
    pa, ta, pos = [], [], 0
    for c in range(35):
        for s_idx in range(12):
            m = mutate_seq(slots[s_idx], rng, 0.01, 0.003)
            pa.append(m)
            ta.append((pos, pos + len(m), c, s_idx, "+", False))
            pos += len(m)

    # 3. 12-mer heterogeneous HOR array with 6-HOR minus-strand inversion + 210-bp non-monomer insert
    pb, tb, pos = [], [], 0
    for c in range(12):
        for s_idx in range(12):
            m = mutate_seq(slots[s_idx], rng, 0.01, 0.003)
            pb.append(m)
            tb.append((pos, pos + len(m), c, s_idx, "+", False))
            pos += len(m)
    bp_s = pos
    for c in range(12, 18):
        for s_idx in reversed(range(12)):
            m = rc(mutate_seq(slots[s_idx], rng, 0.01, 0.003))
            pb.append(m)
            tb.append((pos, pos + len(m), c, s_idx, "-", False))
            pos += len(m)
    bp_e = pos
    spacer = random_nonhomopoly_dna(210, rng)
    pb.append(spacer)
    pos += len(spacer)
    for c in range(18, 30):
        for s_idx in range(12):
            m = mutate_seq(slots[s_idx], rng, 0.01, 0.003)
            pb.append(m)
            tb.append((pos, pos + len(m), c, s_idx, "+", False))
            pos += len(m)

    hor_len = sum(len(x) for x in slots)
    return [
        {"id": f"het_fam_mono_s{seed}", "class": "het_fam_mono_seed", "seq": "".join(pm), "truth": tm, "m_slots": 1, "p_mono": 113, "p_hor": 113, "med_adj_div": 0.25},
        {"id": f"het_fam_12mer_fwd_s{seed}", "class": "het_fam_12mer_fwd", "seq": "".join(pa), "truth": ta, "m_slots": 12, "p_mono": 113, "p_hor": hor_len, "med_adj_div": med_div},
        {"id": f"het_fam_12mer_inv_spacer_s{seed}", "class": "het_fam_12mer_inv_spacer", "seq": "".join(pb), "truth": tb, "m_slots": 12, "p_mono": 113, "p_hor": hor_len, "med_adj_div": med_div, "bp": (bp_s, bp_e)},
    ]


def place_monomers(seq: str, orient: str, top_lengths, hors_rows, mono_rows):
    L = len(seq)
    o = seq if orient == "fwd" else rc(seq)
    assert sum(top_lengths) == L, f"lengths sum {sum(top_lengths)} != {L}"
    units = sorted((int(r["idx"]), int(r["length"])) for r in hors_rows if r["level"] == "1" and r["type"] == "monomer")
    ul = [l for _, l in units]
    k = next((k for k in range(len(top_lengths) - len(ul) + 1) if top_lengths[k : k + len(ul)] == ul), None)
    if k is None:
        return []
    pos = sum(top_lengths[:k])
    win = {}
    for idx, l in units:
        win[(1, idx)] = [pos, pos + l, pos]
        pos += l
    for r in hors_rows:
        lev = r["level"]
        if lev in ("1", "-", "NA", "") or r["type"] != "monomer":
            continue
        par = win.get((int(lev) - 1, int(r["parent_idx"])))
        if par is None:
            continue
        p = o.find(r["sequence"], par[2], par[1])
        if p >= 0:
            win[(int(lev), int(r["idx"]))] = [p, p + len(r["sequence"]), p]
            par[2] = p + len(r["sequence"])

    placed = []
    slot_in_parent = collections.Counter()
    for r in mono_rows:
        plev = int(r["parent_level"])
        pidx = int(r["parent_idx"])
        r_ord = slot_in_parent[(plev, pidx)]
        slot_in_parent[(plev, pidx)] += 1
        par = win.get((plev, pidx))
        p = o.find(r["sequence"], par[2], par[1]) if par else -1
        if p < 0:
            continue
        par[2] = p + len(r["sequence"])
        src = r.get("source", "")
        is_rc = "rc" in src or src.endswith(":-")
        if orient == "fwd":
            s, e = p, p + len(r["sequence"])
            st = "-" if is_rc else "+"
        else:
            s, e = L - p - len(r["sequence"]), L - p
            st = "+" if is_rc else "-"
        placed.append((s, e, pidx, r_ord, st, src))
    return sorted(placed, key=lambda x: x[0])


def score_fixture(fx, summ_row, top_lengths, hors_rows, mono_rows, tol: int = 5):
    seq = fx["seq"]
    truth = fx["truth"]
    P = fx["p_mono"]
    M = fx["m_slots"]
    if summ_row["status"] == "no_period":
        return {"mono_ok": 0, "hor_ok": 0, "f1": 0.0, "slot_acc": None, "pert_rec": None, "inv_rec": None, "inv_prec": None, "bp_err": None, "offset": 0}

    rep_m = int(summ_row["mono_period"])
    rep_h = int(summ_row["hor_period"])
    mono_ok = int(abs(rep_m - P) <= max(2, 0.05 * P))
    hor_ok = int(abs(rep_h - fx["p_hor"]) <= max(5, 0.05 * fx["p_hor"]))

    placed = place_monomers(seq, summ_row["orientation"], top_lengths, hors_rows, mono_rows)
    if not placed or not truth or not mono_ok:
        return {"mono_ok": mono_ok, "hor_ok": hor_ok, "f1": 0.0, "slot_acc": None, "pert_rec": None, "inv_rec": None, "inv_prec": None, "bp_err": None, "offset": 0}

    true_starts = [t[0] for t in truth]
    best_off = 0
    best_hits = -1
    for off in range(-P // 2, P // 2 + 1):
        hits = 0
        for s, e, _, _, st, _ in placed:
            # On minus strand, circular template offset delta shifts coordinates by -delta!
            shift = off if st == "+" else -off
            q = s + shift
            idx = bisect.bisect_left(true_starts, q - tol)
            while idx < len(true_starts) and true_starts[idx] <= q + tol:
                if abs((e + shift) - truth[idx][1]) <= tol:
                    hits += 1
                    break
                idx += 1
        if hits > best_hits:
            best_hits = hits
            best_off = off

    used_t = set()
    matched_pairs = []
    for p_item in placed:
        shift = best_off if p_item[4] == "+" else -best_off
        s, e = p_item[0] + shift, p_item[1] + shift
        idx = bisect.bisect_left(true_starts, s - tol)
        best_j = None
        best_err = 10**9
        while idx < len(true_starts) and true_starts[idx] <= s + tol:
            if idx not in used_t:
                err = abs(s - truth[idx][0]) + abs(e - truth[idx][1])
                if abs(e - truth[idx][1]) <= tol and err < best_err:
                    best_err = err
                    best_j = idx
            idx += 1
        if best_j is not None:
            used_t.add(best_j)
            matched_pairs.append((p_item, truth[best_j]))

    prec = len(matched_pairs) / len(placed)
    rec = len(matched_pairs) / len(truth)
    f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0

    # Slot consistency across intact M-monomer HOR copies (strictly None if no M-monomer HOR copies were split)
    parent_counts = collections.Counter(p[2] for p in placed)
    full_pairs = [(p, t) for (p, t) in matched_pairs if M > 1 and parent_counts[p[2]] == M and t[4] == "+" and not t[5]]
    slot_acc = None
    if full_pairs:
        slot_votes = collections.Counter((t[3] - p[3]) % M for p, t in full_pairs)
        best_ds = slot_votes.most_common(1)[0][0]
        slot_acc = sum(1 for p, t in full_pairs if (p[3] + best_ds) % M == t[3]) / len(full_pairs)

    # Recall on monomers inside perturbed copies (deleted/duplicated/truncated copies)
    pert_truth = [i for i, t in enumerate(truth) if t[5]]
    pert_rec = (sum(1 for i in pert_truth if i in used_t) / len(pert_truth)) if pert_truth else None

    minus_true = [i for i, t in enumerate(truth) if t[4] == "-"]
    inv_rec = inv_prec = bp_err = None
    if minus_true:
        minus_pred = [p for p in placed if p[4] == "-"]
        m_hits = 0
        for t in (truth[i] for i in minus_true):
            for p in minus_pred:
                ov = max(0, min(t[1], p[1]) - max(t[0], p[0]))
                if ov >= 0.5 * (t[1] - t[0]):
                    m_hits += 1
                    break
        inv_rec = m_hits / len(minus_true)
        inv_prec = (m_hits / len(minus_pred)) if minus_pred else 0.0
        if minus_pred and "bp" in fx:
            pred_bp1 = min(p[0] for p in minus_pred) - best_off
            pred_bp2 = max(p[1] for p in minus_pred) - best_off
            bp_err = max(abs(pred_bp1 - fx["bp"][0]), abs(pred_bp2 - fx["bp"][1]))

    return {
        "mono_ok": mono_ok,
        "hor_ok": hor_ok,
        "f1": f1,
        "slot_acc": slot_acc,
        "pert_rec": pert_rec,
        "inv_rec": inv_rec,
        "inv_prec": inv_prec,
        "bp_err": bp_err,
        "offset": best_off,
    }


def read_outputs(prefix: str):
    summ = {r["array_id"]: r for r in csv.DictReader(open(prefix + ".summary.tsv"), delimiter="\t")}
    hors = collections.defaultdict(list)
    for r in csv.DictReader(open(prefix + ".hors.tsv"), delimiter="\t"):
        hors[r["array_id"]].append(r)
    monos = collections.defaultdict(list)
    for r in csv.DictReader(open(prefix + ".monomers.tsv"), delimiter="\t"):
        if r["type"] == "base_monomer" and r["parent_idx"] not in ("-", "NA", ""):
            monos[r["array_id"]].append(r)
    lengths = {}
    cur = None
    for line in open(prefix + ".lengths"):
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:].split()[0]
        elif cur is not None:
            lengths[cur] = [int(x) for x in line.split()]
    return summ, hors, monos, lengths


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: hetero_sim.py <arraysplitter_bin> <work_dir>")
    bin_path, work = sys.argv[1], sys.argv[2]
    os.makedirs(work, exist_ok=True)

    configs = [
        ("het_12mer_motif46", lambda sd: build_hetero_fixture(f"het_12mer_m_{sd}", sd, 12, 40, 0.31, 0.03, 0.01, 0.003, True)),
        ("het_31mer_motif46", lambda sd: build_hetero_fixture(f"het_31mer_m_{sd}", sd, 31, 35, 0.31, 0.03, 0.01, 0.003, True)),
        ("het_65mer_motif46", lambda sd: build_hetero_fixture(f"het_65mer_m_{sd}", sd, 65, 30, 0.31, 0.03, 0.01, 0.003, True)),
        ("het_31mer_slot_del", lambda sd: build_hetero_fixture(f"het_31mer_del_{sd}", sd, 31, 35, 0.31, 0.03, 0.01, 0.003, True, del_frac=0.25)),
        ("het_31mer_slot_dup", lambda sd: build_hetero_fixture(f"het_31mer_dup_{sd}", sd, 31, 35, 0.31, 0.03, 0.01, 0.003, True, dup_frac=0.25)),
        ("het_31mer_trunc_flanks", lambda sd: build_hetero_fixture(f"het_31mer_tr_{sd}", sd, 31, 35, 0.31, 0.03, 0.01, 0.003, True, trunc_flanks=True)),
        ("het_31mer_hor5pct", lambda sd: build_hetero_fixture(f"het_31mer_h5_{sd}", sd, 31, 35, 0.31, 0.03, 0.05, 0.01, True)),
        # Adversarial uniform-rate (no conserved stems anywhere along the monomer)
        ("het_12mer_unif45", lambda sd: build_hetero_fixture(f"het_12mer_u_{sd}", sd, 12, 40, 0.29, 0.03, 0.01, 0.003, False)),
        ("het_31mer_unif45", lambda sd: build_hetero_fixture(f"het_31mer_u_{sd}", sd, 31, 35, 0.29, 0.03, 0.01, 0.003, False)),
        ("het_65mer_unif45", lambda sd: build_hetero_fixture(f"het_65mer_u_{sd}", sd, 65, 30, 0.29, 0.03, 0.01, 0.003, False)),
    ]

    fixtures = []
    for cname, fn in configs:
        c_salt = int(hashlib.md5(cname.encode()).hexdigest()[:8], 16) % 997
        for s in (101, 202, 303):
            fx = fn(s + c_salt)
            fx["class"] = cname
            fixtures.append(fx)

    rng_c = random.Random(4242)
    m483 = random_nonhomopoly_dna(483, rng_c)
    seq_483 = "".join(mutate_seq(m483, rng_c, 0.02, 0.002) for _ in range(250))
    fixtures.append({"id": "ctrl_483_hom", "class": "ctrl_483", "seq": seq_483, "truth": [], "m_slots": 1, "p_mono": 483, "p_hor": 483, "med_adj_div": 0.04})
    fixtures.append({"id": "ctrl_random_50kb", "class": "ctrl_random", "seq": random_nonhomopoly_dna(50000, rng_c), "truth": [], "m_slots": 0, "p_mono": -1, "p_hor": -1, "med_adj_div": 0.75})

    fa_het = os.path.join(work, "hetero_panel.fa")
    with open(fa_het, "w") as f:
        for fx in fixtures:
            f.write(f">{fx['id']}\n{fx['seq']}\n")

    out_het = os.path.join(work, "hetero_own")
    subprocess.run([bin_path, "-i", fa_het, "-o", out_het, "-t", "4", "--max-period", "32000", "--no-phase-sync"], check=True)
    summ, hors, monos, lengths = read_outputs(out_het)

    print("## HETEROGENEOUS_HOR_BENCHMARK (per-array --no-phase-sync, D=32000)")
    print("class\tn\tmed_adj_div\tmono_ok\thor_ok\tmean_F1_5bp\tslot_acc_on_split\tperturbed_copy_recall")
    by_cls = collections.defaultdict(list)
    for fx in fixtures:
        if fx["class"].startswith("ctrl_"):
            sr = summ[fx["id"]]
            print(f"# control {fx['id']}: status={sr['status']} hor={sr['hor_period']} mono={sr['mono_period']}")
            continue
        res = score_fixture(fx, summ[fx["id"]], lengths[fx["id"]], hors[fx["id"]], monos[fx["id"]])
        res["med_adj_div"] = fx["med_adj_div"]
        by_cls[fx["class"]].append(res)

    for cname, _ in configs:
        rs = by_cls[cname]
        n = len(rs)
        m_div = sum(r["med_adj_div"] for r in rs) / n
        m_ok = sum(r["mono_ok"] for r in rs)
        h_ok = sum(r["hor_ok"] for r in rs)
        f1 = sum(r["f1"] for r in rs) / n
        sa_vals = [r["slot_acc"] for r in rs if r["slot_acc"] is not None]
        sa_str = f"{100 * sum(sa_vals) / len(sa_vals):.2f}% ({len(sa_vals)}/{n})" if sa_vals else "n/a (0/3)"
        pr_vals = [r["pert_rec"] for r in rs if r["pert_rec"] is not None]
        pr_str = f"{100 * sum(pr_vals) / len(pr_vals):.1f}%" if pr_vals else "-"
        print(f"{cname}\t{n}\t{100*m_div:.1f}%\t{m_ok}/{n}\t{h_ok}/{n}\t{f1:.3f}\t{sa_str}\t{pr_str}")

    # 2. Dihedral strand micro-inversion & cross-array heterogeneous family sync
    inv_fixtures = []
    tmpl_fa = os.path.join(work, "hom_templates.fa")
    with open(tmpl_fa, "w") as tf:
        for s in (501, 502, 503):
            fx = build_hom_inversion_fixture(f"hom_inv20_s{s}", s, n_total=800, n_inv=20)
            fx["class"] = "hom_191_micro_inv20"
            inv_fixtures.append(fx)
            tf.write(f">tmpl_s{s}\n{fx['template']}\n")
    for s in (601, 602, 603):
        inv_fixtures.extend(build_het_family_trio(s))

    fa_inv = os.path.join(work, "inversion_panel.fa")
    with open(fa_inv, "w") as f:
        for fx in inv_fixtures:
            f.write(f">{fx['id']}\n{fx['seq']}\n")

    out_inv = os.path.join(work, "inversion_sync")
    subprocess.run([bin_path, "-i", fa_inv, "-o", out_inv, "-t", "4", "--max-period", "32000"], check=True)
    summ_i, hors_i, monos_i, lengths_i = read_outputs(out_inv)

    print("\n## DIHEDRAL_INVERSION_SYNC_BENCHMARK (default synchronised mode, D=32000)")
    print("id\tclass\tmono_ok\thor_ok\tstructure\tf1_5bp\tslot_acc\tinv_recall\tinv_precision\tbp_err_bp")
    for fx in inv_fixtures:
        sr = summ_i[fx["id"]]
        res = score_fixture(fx, sr, lengths_i[fx["id"]], hors_i[fx["id"]], monos_i[fx["id"]])
        sa_s = "-" if res["slot_acc"] is None else f"{100*res['slot_acc']:.2f}%"
        irec = "-" if res["inv_rec"] is None else f"{100 * res['inv_rec']:.1f}%"
        iprec = "-" if res["inv_prec"] is None else f"{100 * res['inv_prec']:.1f}%"
        bperr = "-" if res["bp_err"] is None else str(res["bp_err"])
        print(
            f"{fx['id']}\t{fx['class']}\t{res['mono_ok']}\t{res['hor_ok']}\t{sr.get('structure', '-')}\t"
            f"{res['f1']:.3f}\t{sa_s}\t{irec}\t{iprec}\t{bperr}"
        )


if __name__ == "__main__":
    main()
