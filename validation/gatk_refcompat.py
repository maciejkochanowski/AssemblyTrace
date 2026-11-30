#!/usr/bin/env python3
"""GATK CheckReferenceCompatibility on the BAM and VCF files of an attribution project, scored like attribution_real.py.

Every listed version is offered as a candidate reference (with a sequence dictionary and an index made in a
work directory); a version is counted as matched when GATK reports a status beginning with COMPATIBLE. For a
file made from a listed version: unique (only the true version matched), covering (several, the true one
among them), wrong (matched, the true one not among them), none. For a file made from the withheld version:
matched (some listed version reported compatible) or none.

usage: gatk_refcompat.py PROJECT_DIR --gatk PATH --samtools PATH --out row.json
"""
import argparse
import csv
import json
import shutil
import subprocess
from collections import Counter
from pathlib import Path


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('project'); p.add_argument('--gatk', required=True); p.add_argument('--samtools', default='samtools')
    p.add_argument('--out', required=True)
    a = p.parse_args(argv)
    P = Path(a.project)
    work = P / 'gatk_work'; work.mkdir(exist_ok=True)
    refs = {}
    for fa in sorted((P / 'project' / 'assembly').glob('*.fasta')):
        dst = work / fa.name
        if not dst.exists():
            shutil.copy(fa, dst)
            subprocess.run([a.samtools, 'faidx', str(dst)], check=True)
            subprocess.run([a.gatk, 'CreateSequenceDictionary', '-R', str(dst)], check=True, capture_output=True)
        refs[f'assembly/{fa.name}'] = dst
    truth = {r[0]: r[1] for r in csv.reader(open(P / 'truth.tsv'), delimiter='\t') if r}
    out, detail = Counter(), []
    for rel, made in truth.items():
        if not rel.endswith(('.bam', '.vcf')):
            continue
        f = P / 'project' / rel
        table = work / (Path(rel).name + '.refcompat.tsv')
        cmd = [a.gatk, 'CheckReferenceCompatibility', '-O', str(table)]
        for r in refs.values():
            cmd += ['-refcomp', str(r)]
        cmd += ['-I', str(f)] if rel.endswith('.bam') else ['-V', str(f)]
        run = subprocess.run(cmd, capture_output=True, text=True)
        matched = set()
        if table.exists():
            rows = list(csv.reader(open(table), delimiter='\t'))
            for row in rows:
                if len(row) >= 2 and row[1].startswith('COMPATIBLE'):
                    name = Path(row[0]).name
                    matched |= {k for k, v in refs.items() if v.name == name}
        if made == 'withheld':
            res = 'withheld_matched' if matched else 'withheld_none'
        elif not matched:
            res = 'none'
        elif matched == {made}:
            res = 'unique'
        elif made in matched:
            res = 'covering'
        else:
            res = 'wrong'
        out[res] += 1
        detail.append({'file': rel, 'made_from': made, 'matched': sorted(matched), 'result': res,
                       'error': None if run.returncode == 0 else run.stderr[-300:]})
    row = {'label': P.name, 'results': dict(out), 'detail': detail}
    Path(a.out).write_text(json.dumps(row) + '\n')
    print(json.dumps({'label': P.name, 'results': dict(out)}))


if __name__ == '__main__':
    main()
