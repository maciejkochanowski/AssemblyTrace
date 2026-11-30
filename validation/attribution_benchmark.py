#!/usr/bin/env python3
"""Attribution of files to versions on a real genome, with negative controls.

Three versions differing by substitutions only (equal names and lengths, so
headers cannot tell them apart) and files made against each (variant calls,
indexed BAM with MD tags), plus negative controls: files made against a fourth
version that is not in the project, and a VCF concatenated from two versions.
The project is scanned and every file's attribution compared with the version
it was made from.

usage: attribution_benchmark.py genome.fa --out DIR [--replicates 3] [--bases 400000] [--threads 1]
"""
from __future__ import annotations

import argparse
import csv
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from assemblytrace.core import _contigs                                     # noqa: E402


def write_fasta(path, seqs: dict, width=80):
    with open(path, 'w', encoding='ascii', newline='\n') as fh:
        for n, s in seqs.items():
            fh.write(f'>{n}\n')
            for i in range(0, len(s), width):
                fh.write(s[i:i + width] + '\n')


def _snv_version(base, n, rng):
    out = {}
    for c, s in base.items():
        x = list(s)
        for p in rng.sample(range(500, len(s) - 500), max(1, n * len(s) // sum(map(len, base.values())))):
            x[p] = rng.choice([b for b in 'ACGT' if b != x[p]])
        out[c] = ''.join(x)
    return out


def _vcf(path, seqs, records, rng):
    with open(path, 'w') as fh:
        fh.write('##fileformat=VCFv4.2\n' + ''.join(f'##contig=<ID={c},length={len(s)}>\n' for c, s in seqs.items()))
        fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for c, p in sorted(records):
            ref = seqs[c][p - 1]
            fh.write(f'{c}\t{p}\t.\t{ref}\t{rng.choice([b for b in "ACGT" if b != ref])}\t50\tPASS\t.\n')


def _bam(path, seqs, n_reads, rng, length=150):
    import pysam
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': c, 'LN': len(s)} for c, s in seqs.items()]}
    names = list(seqs)
    recs = []
    for i in range(n_reads):
        c = rng.choice(names)
        s = seqs[c]
        st = rng.randrange(0, len(s) - length)
        recs.append((names.index(c), st, f'r{i}'))
    recs.sort()
    tmp = str(path) + '.unsorted.bam'
    with pysam.AlignmentFile(tmp, 'wb', header=header) as out:
        for tid, st, name in recs:
            s = seqs[names[tid]][st:st + length]
            a = pysam.AlignedSegment(out.header)
            a.query_name = name; a.query_sequence = s; a.flag = 0; a.reference_id = tid; a.reference_start = st
            a.mapping_quality = 60; a.cigar = [(0, length)]; a.query_qualities = pysam.qualitystring_to_array('I' * length)
            a.set_tag('MD', str(length)); a.set_tag('NM', 0)
            out.write(a)
    pysam.sort('-o', str(path), tmp)
    Path(tmp).unlink()
    pysam.index(str(path))


def main_attribution(a):
    from assemblytrace.project import run_project
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    G = {h.split()[0]: s.upper() for h, s in _contigs(a.genome)}
    G = {c: s[:a.bases] for c, s in list(G.items())[:1]}
    rows = []
    for rep in range(a.replicates):
        rng = random.Random(f'attribution-{rep}')
        v = {'v1': G}
        v['v2'] = _snv_version(v['v1'], 400, rng)
        v['v3'] = _snv_version(v['v2'], 300, rng)
        v['vx'] = _snv_version(v['v3'], 300, rng)          # never kept in the project: a negative control
        P = out / f'project_{rep}'
        (P / 'assembly').mkdir(parents=True, exist_ok=True); (P / 'calls').mkdir(exist_ok=True); (P / 'aln').mkdir(exist_ok=True)
        for k in ('v1', 'v2', 'v3'):
            write_fasta(P / 'assembly' / f'{k}.fasta', v[k])
        changed = defaultdict(set)
        for x, y in (('v1', 'v2'), ('v2', 'v3'), ('v3', 'vx')):
            for c in v[x]:
                for i, (p, q) in enumerate(zip(v[x][c], v[y][c])):
                    if p != q:
                        changed[c].add(i + 1)

        def informative(k, sites):
            # the file holds a site where its version differs from every other kept version
            others = [o for o in ('v1', 'v2', 'v3') if o != k]
            return all(any(v[k][c][p - 1] != v[o][c][p - 1] for c, p in sites) for o in others)
        truth, info = {}, {}
        for k in ('v1', 'v2', 'v3', 'vx'):
            for n_rec in (5, 50, 500):
                c = next(iter(v[k]))
                pos = rng.sample(sorted(changed[c]), min(n_rec // 2, len(changed[c]))) + \
                    rng.sample(range(1000, len(v[k][c]) - 1000), n_rec - min(n_rec // 2, len(changed[c])))
                name = f'calls/{k}_{n_rec}.vcf'
                _vcf(P / name, v[k], [(c, p) for p in pos], rng)
                truth[name] = k; info[name] = informative(k, [(c, p) for p in pos])
            name = f'aln/{k}.bam'
            _bam(P / name, v[k], 3000, rng)
            truth[name] = k; info[name] = True
        mix = [(next(iter(v['v1'])), p) for p in rng.sample(sorted(changed[next(iter(v['v1']))]), 200)]
        with open(P / 'calls' / 'mixed.vcf', 'w') as fh:
            c0 = next(iter(v['v1']))
            fh.write('##fileformat=VCFv4.2\n' + f'##contig=<ID={c0},length={len(v["v1"][c0])}>\n')
            fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
            for j, (c, p) in enumerate(sorted(mix)):
                src = v['v1'] if j % 2 else v['v3']
                ref = src[c][p - 1]
                fh.write(f'{c}\t{p}\t.\t{ref}\t{"A" if ref != "A" else "C"}\t50\tPASS\t.\n')
        truth['calls/mixed.vcf'] = 'mixed'; info['calls/mixed.vcf'] = True
        res = run_project(P, out / f'audit_{rep}', quiet=True, threads=a.threads)
        ids = {}
        for ver in res['graph']['versions']:
            for f in ver.get('files', []):
                ids[ver['id']] = Path(f).stem
        for r in res['attributions']:
            if r['relpath'] not in truth:
                continue
            at = r['attribution']
            best = at.get('best')
            got = ids.get(best, best) if isinstance(best, str) else None
            want = truth[r['relpath']]
            if want in ('vx', 'mixed'):
                ok = got is None
            else:
                ok = got == want
            rows.append({'replicate': rep, 'file': r['relpath'], 'made_from': want, 'informative': info[r['relpath']],
                         'status': at.get('status'), 'attributed_to': got,
                         'log10_bayes_factor': at.get('log10_bayes_factor'), 'correct': ok})
    with (out / 'attribution_benchmark.tsv').open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)
    by = defaultdict(lambda: [0, 0])
    for r in rows:
        key = ('negative_control' if r['made_from'] in ('vx', 'mixed') else 'kept_version', Path(r['file']).suffix,
               'informative' if r['informative'] else 'uninformative')
        by[key][0] += 1; by[key][1] += r['correct']
    print(json.dumps({':'.join(k): f'{v[1]}/{v[0]}' for k, v in sorted(by.items())}))
    print(json.dumps({f'{"negative" if k[0] else "kept"}:{k[1]}': v
                      for k, v in sorted(Counter((r['made_from'] in ('vx', 'mixed'), r['status']) for r in rows).items())}))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('genome'); ap.add_argument('--out', required=True)
    ap.add_argument('--replicates', type=int, default=3); ap.add_argument('--bases', type=int, default=400_000)
    ap.add_argument('--threads', type=int, default=1)
    main_attribution(ap.parse_args(argv))


if __name__ == '__main__':
    main()
