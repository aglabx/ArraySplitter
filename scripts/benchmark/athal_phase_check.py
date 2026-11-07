#!/usr/bin/env python3
"""Phase check of an ArraySplitter run with family templates (A. thaliana reads).

    athal_phase_check.py PREFIX OUT.json [--min-arrays 100]

Reads PREFIX.summary.tsv, PREFIX.monomers.tsv, PREFIX.hors.tsv and
PREFIX.templates.fasta (or the --templates file named with --templates-fasta).

Reports:
  * families: for every family with >= --min-arrays arrays, the offset of its
    position 0 against the largest family of compatible length (0.8-1.25x),
    as the most common cyclic offset of shared unique 11-mers on the better
    strand. Families of one satellite should all be at offset 0.
  * phase_source counts and template_score quantiles.
  * bp in leaves, in template_gap leaves, and in top-level flank pieces.
Every family without a compatible reference or without shared 11-mers is
listed with offset null and a reason, not dropped.
"""
import argparse
import collections
import csv
import json
import sys

K = 11
csv.field_size_limit(10**9)
COMP = str.maketrans('ACGT', 'TGCA')


def revcomp(s):
    return s.translate(COMP)[::-1]


def unique_circular_kmers(seq):
    c = seq + seq[:K - 1]
    pos = {}
    seen = collections.Counter()
    for i in range(len(seq)):
        k = c[i:i + K]
        seen[k] += 1
        pos[k] = i
    return {k: p for k, p in pos.items() if seen[k] == 1}


def offset_to(ref, seq):
    """(offset, shared, strand): position of ref's position 0 in seq."""
    rk = unique_circular_kmers(ref)
    best = None
    for strand, s in (('+', seq), ('-', revcomp(seq))):
        sk = unique_circular_kmers(s)
        votes = collections.Counter()
        for k, pc in sk.items():
            pp = rk.get(k)
            if pp is not None:
                votes[(pc - pp) % len(s)] += 1
        shared = sum(votes.values())
        if shared and (best is None or shared > best[1]):
            off, n = min(votes.items(), key=lambda x: (-x[1], x[0]))
            best = (off, shared, strand, n)
    return best


def read_fasta(path):
    recs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]
            recs[name] = ''
        elif name:
            recs[name] += line.upper()
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('prefix')
    ap.add_argument('out')
    ap.add_argument('--templates-fasta')
    ap.add_argument('--min-arrays', type=int, default=100)
    a = ap.parse_args()

    templates = read_fasta(a.templates_fasta or a.prefix + '.templates.fasta')
    summary = list(csv.DictReader(open(a.prefix + '.summary.tsv'), delimiter='\t'))
    fam_n = collections.Counter(r['family_id'] for r in summary)
    phase = collections.Counter(r['phase_source'] for r in summary)
    scores = sorted(float(r['template_score']) for r in summary if r['template_score'] not in ('-', ''))

    big = [f for f, n in fam_n.most_common() if f != '-' and n >= a.min_arrays]
    missing = [f for f in big if f not in templates]
    if missing:
        sys.exit(f'families in summary.tsv missing from the templates file: {missing[:5]}')
    fams = []
    for f in big:
        L = len(templates[f])
        ref = next((g for g in big if 5 * L >= 4 * len(templates[g]) and 4 * L <= 5 * len(templates[g])), None)
        row = {'family': f, 'arrays': fam_n[f], 'length': L, 'reference': ref}
        if ref is None:
            row.update(offset=None, reason='no family of compatible length')
        else:
            r = offset_to(templates[ref], templates[f])
            if r is None:
                row.update(offset=None, reason='no shared 11-mer with reference')
            else:
                off, shared, strand, top = r
                signed = off if off <= L // 2 else off - L
                row.update(offset=signed, strand=strand, shared_kmers=shared, votes_for_offset=top)
        fams.append(row)

    leaves_bp = gap_bp = n_leaves = n_gap = 0
    with open(a.prefix + '.monomers.tsv') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['type'] not in ('base_monomer', 'monomer'):
                continue
            L = int(r['length'])
            leaves_bp += L
            n_leaves += 1
            if r['source'] == 'template_gap':
                gap_bp += L
                n_gap += 1
    flank_bp = 0
    with open(a.prefix + '.hors.tsv') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['type'] == 'flank':
                flank_bp += int(r['length'])
    total_bp = sum(int(r['array_length']) for r in summary)

    q = lambda p: scores[int(p * (len(scores) - 1))] if scores else None
    by_offset = collections.Counter()
    for r in fams:
        by_offset['null' if r['offset'] is None else str(r['offset'])] += r['arrays']
    out = {
        'prefix': a.prefix,
        'arrays': len(summary),
        'total_bp': total_bp,
        'phase_source': dict(phase),
        'template_score_quantiles': {'p05': q(.05), 'p50': q(.5), 'p95': q(.95)},
        'leaves': n_leaves, 'leaves_bp': leaves_bp,
        'template_gap_leaves': n_gap, 'template_gap_bp': gap_bp,
        'template_gap_bp_fraction_of_leaves': gap_bp / leaves_bp if leaves_bp else None,
        'flank_bp': flank_bp, 'flank_bp_fraction_of_input': flank_bp / total_bp,
        'families_checked': len(fams),
        'arrays_by_offset_to_reference': dict(by_offset),
        'families': fams,
    }
    json.dump(out, open(a.out, 'w'), indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != 'families'}, indent=2))
    print('family   arrays  len  ref     offset strand shared')
    for r in fams[:15]:
        print(f"{r['family']:<8} {r['arrays']:>6} {r['length']:>4}  {str(r['reference']):<7} {str(r['offset']):>6} "
              f"{r.get('strand', '')!s:>6} {r.get('shared_kmers', r.get('reason', ''))}")


if __name__ == '__main__':
    main()
