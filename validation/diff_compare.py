#!/usr/bin/env python3
"""The diff of two versions against independent tools (protocol section 5, diff).

For versions A and B: AssemblyTrace's events, minimap2 (asm5, --cs) with
paftools.js call, and MUMmer dnadiff. The changes of each VCF-producing method
are applied to A with bcftools consensus and every contig is compared with B
(the method's events are complete and correct exactly when B is rebuilt); the
records of AssemblyTrace and minimap2 are normalised with bcftools norm and
compared; dnadiff's report gives its SNP and indel counts.

usage: diff_compare.py --a A.fa --b B.fa --label NAME --out DIR [--threads 8] [--no-dnadiff]
"""
from __future__ import annotations

import argparse
import gzip
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from assemblytrace.core import load                                        # noqa: E402
from assemblytrace.curation import changes_vcf                               # noqa: E402


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, text=True, capture_output=True, **kw)


def rebuilt(a_fa, vcf_gz, B, work, tag, crosswalk=None):
    out = work / f'{tag}.consensus.fa'
    sh(f'bcftools consensus -f {a_fa} {vcf_gz} > {out} 2> {work}/{tag}.consensus.log')
    C = load(str(out))
    back = {m: n for n, m in (crosswalk or {}).items()}       # B contig -> the A contig it was diffed from
    same = sum(1 for c, s in B.items() if C.get(back.get(c, c)) == s)
    out.unlink()
    return {'contigs': len(B), 'identical': same}


def keys(vcf_gz):
    k = set()
    with gzip.open(vcf_gz, 'rt') as fh:
        for line in fh:
            if not line.startswith('#'):
                f = line.split('\t', 6)
                for alt in f[4].split(','):
                    k.add((f[0], int(f[1]), f[3].upper(), alt.upper()))
    return k


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--a', required=True); p.add_argument('--b', required=True)
    p.add_argument('--label', required=True); p.add_argument('--out', required=True)
    p.add_argument('--threads', type=int, default=8); p.add_argument('--no-dnadiff', action='store_true')
    a = p.parse_args(argv)
    work = Path(a.out) / a.label.replace(' ', '_'); work.mkdir(parents=True, exist_ok=True)
    A, B = load(a.a), load(a.b)
    a_fa = work / 'a.fa'
    with open(a_fa, 'w') as fh:
        for c, s in A.items():
            fh.write(f'>{c}\n{s}\n')
    sh(f'samtools faidx {a_fa}')
    row = {'label': a.label, 'a_bp': sum(map(len, A.values())), 'b_bp': sum(map(len, B.values()))}
    # AssemblyTrace
    sh(f'{sys.executable} -m assemblytrace diff {a.a} {a.b} --no-kmers --output {work}/ours.json')
    d = json.loads((work / 'ours.json').read_text())
    ours_a, A_ours = a_fa, A
    frames = d.get('frames') or {}
    if frames:                                   # events of turned, merged or split contigs are on their frames
        from assemblytrace.segments import frame_seq
        in_frames = {b[0] for fr in frames.values() for b in fr['blocks']}
        A_ours = {c: s for c, s in A.items() if c not in in_frames}
        A_ours.update({fid: frame_seq(fr, A) for fid, fr in frames.items()})
        ours_a = work / 'a_frames.fa'
        with open(ours_a, 'w') as fh:
            for c, s in A_ours.items():
                fh.write(f'>{c}\n{s}\n')
        sh(f'samtools faidx {ours_a}')
    (work / 'ours.vcf').write_text(changes_vcf(d['events'], A_ours, reference=a.a))
    sh(f'bcftools sort -Oz -o {work}/ours.vcf.gz {work}/ours.vcf && bcftools index -f {work}/ours.vcf.gz')
    walked = dict(d.get('crosswalk') or {})
    walked.update({fid: fr['contig_b'] for fid, fr in frames.items()})
    row['ours'] = {'events': len(d['events']), 'unresolved': len(d.get('unresolved') or []),
                   'stretches': sum(1 for e in d['events'] if e.get('stretch')),
                   'inversions': sum(1 for e in d['events'] if e.get('inversion')),
                   'frames': len(frames),
                   'frames_of_several_contigs': sum(1 for fr in frames.values() if len({b[0] for b in fr['blocks']}) > 1),
                   'unmatched': [len(d.get('unmatched_a') or []), len(d.get('unmatched_b') or [])],
                   'rebuild': rebuilt(ours_a, f'{work}/ours.vcf.gz', B, work, 'ours', walked)}
    # minimap2 + paftools
    sh(f'minimap2 -t {a.threads} -cx asm5 --cs {a_fa} {a.b} 2> /dev/null | sort -k6,6 -k8,8n > {work}/mm.paf')
    sh(f'paftools.js call -f {a_fa} -L 1000 -l 1000 {work}/mm.paf 2> /dev/null | bcftools sort -Oz -o {work}/mm.vcf.gz '
       f'&& bcftools index -f {work}/mm.vcf.gz')
    n_mm = int(sh(f'bcftools view -H {work}/mm.vcf.gz | wc -l').stdout)
    row['minimap2'] = {'records': n_mm, 'rebuild': rebuilt(a_fa, f'{work}/mm.vcf.gz', B, work, 'mm')}
    # normalised records
    for t, ref in (('ours', ours_a), ('mm', a_fa)):
        sh(f'bcftools norm -f {ref} -m -any {work}/{t}.vcf.gz -Oz -o {work}/{t}.norm.vcf.gz 2> /dev/null')
    ko, km = keys(work / 'ours.norm.vcf.gz'), keys(work / 'mm.norm.vcf.gz')
    row['normalised'] = {'ours': len(ko), 'minimap2': len(km), 'identical': len(ko & km),
                         'ours_only': len(ko - km), 'minimap2_only': len(km - ko)}
    # dnadiff
    if not a.no_dnadiff:
        sh(f'cd {work} && dnadiff -p dd {a_fa} {Path(a.b).resolve()}')
        rep = {}
        for line in open(work / 'dd.report'):
            f = line.split()
            if f and f[0] in ('TotalSNPs', 'TotalIndels', 'AvgIdentity') and len(f) >= 2:
                rep.setdefault(f[0], f[1])
        row['dnadiff'] = rep
    (work / 'row.json').write_text(json.dumps(row) + '\n')
    print(json.dumps(row))


if __name__ == '__main__':
    main()
