#!/usr/bin/env python3
"""Score a project scan against the versions its files were really made from (protocol section 4.4).

truth.tsv: relpath, version file the artefact was made from (assembly/<name>.fasta, or 'withheld' for files
made from a version left out of the project). attribution.tsv and scan.json come from `assemblytrace scan`.
Each file is counted as correct (the best version is the true one; correct_tied_identical when the tool
is undecided only among versions of identical sequence, which no file can tell apart), undecided, no
evidence, wrong, or for withheld-version files as detected (matches no version or inconsistent with
every version), assigned to a listed version, or undecided.

usage: attribution_real.py --scan DIR --truth truth.tsv --label NAME --output row.json
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

DETECTED = ('matches_no_version', 'inconsistent_with_every_version')
CONFIDENT = ('decisive', 'very_strong', 'strong')
WEAK = ('substantial', 'weak')


def load_truth(path):
    """Read every truth row without silently replacing duplicate artefacts."""
    truth = {}
    with open(path, encoding='utf-8', newline='') as stream:
        for lineno, row in enumerate(csv.reader(stream, delimiter='\t'), 1):
            if not row:
                continue
            if len(row) != 2 or not all(value.strip() for value in row):
                raise ValueError(f'{path}:{lineno}: expected artefact path and source version')
            if row[0] in truth:
                raise ValueError(f'{path}:{lineno}: duplicate truth artefact {row[0]!r}')
            truth[row[0]] = row[1]
    return truth


def version_index(versions):
    """Validate version IDs and the file-to-version mapping used by scoring."""
    files, content = {}, {}
    for version in versions:
        vid = version['id']
        if not isinstance(vid, str) or not vid or vid in content:
            raise ValueError(f'Empty or duplicate version ID: {vid!r}')
        content[vid] = version.get('content_class')
        for path in version['files']:
            if path in files:
                raise ValueError(f'Duplicate assembly file mapping: {path!r}')
            files[path] = vid
    return files, content


def attribution_index(rows, content):
    """Validate candidate IDs, including rows not listed in the truth file."""
    attributions = {}
    for row in rows:
        path = row['relpath']
        if path in attributions:
            raise ValueError(f'Duplicate attribution artefact: {path!r}')
        best = row['attribution'].get('best')
        if best is None:
            candidates = []
        elif isinstance(best, str):
            candidates = [best]
        elif isinstance(best, list):
            candidates = best
        else:
            raise ValueError(f'Invalid best-version value for {path!r}: {best!r}')
        if any(not isinstance(candidate, str) or candidate not in content for candidate in candidates):
            raise ValueError(f'Unknown best-version ID for {path!r}: {best!r}')
        if len(set(candidates)) != len(candidates):
            raise ValueError(f'Duplicate best-version IDs for {path!r}: {best!r}')
        attributions[path] = row
    return attributions


def same_content(a, b, content):
    """A missing content class is not evidence that two versions are equal."""
    return a == b or (bool(content[a]) and content[a] == content[b])


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--scan', required=True); p.add_argument('--truth', required=True)
    p.add_argument('--label', default=''); p.add_argument('--output', required=True)
    a = p.parse_args(argv)
    scan = json.loads((Path(a.scan) / 'scan.json').read_text())
    vid, content = version_index(scan['graph']['versions'])
    truth = load_truth(a.truth)
    att = attribution_index(scan['attributions'], content)
    for rel, made_from in truth.items():
        if made_from != 'withheld' and made_from not in vid:
            raise ValueError(f'Truth for {rel!r} names an assembly absent from the version mapping: {made_from!r}')
    out = Counter()
    by_kind = defaultdict(Counter)
    detail = []
    for rel, made_from in truth.items():
        x = att.get(rel)
        kind = rel.rsplit('.', 1)[-1]
        if x is None:
            res = 'not_scanned'
            st, best = 'not_scanned', []
        else:
            st = x['attribution']['status']
            best = x['attribution'].get('best')
            best = best if isinstance(best, list) else ([best] if best else [])
            if made_from == 'withheld':
                res = 'withheld_detected' if st in DETECTED else ('withheld_assigned' if st in CONFIDENT else
                                                                  'withheld_assigned_weak' if st in WEAK else 'withheld_undecided')
            else:
                tv = vid[made_from]
                same = bool(best) and all(same_content(b, tv, content) for b in best)
                if st == 'no_evidence':
                    res = 'no_evidence'
                elif same:          # the true version, or a tie among versions of identical sequence
                    res = 'correct_tied_identical' if st == 'undecided' else \
                        'correct_confident' if st in CONFIDENT else 'correct_weak'
                elif st == 'undecided' and any(same_content(b, tv, content) for b in best):
                    res = 'undecided_covering_truth'     # the versions it cannot separate include the true one
                elif st == 'undecided' or not best:
                    res = 'undecided_missing_truth' if best else 'undecided'
                else:
                    res = 'wrong_confident' if st in CONFIDENT else 'wrong_weak'
        attribution = x['attribution'] if x else {}
        detail.append({'file': rel, 'made_from': made_from, 'status': st, 'best': best, 'result': res,
                       'basis': attribution.get('basis'), 'capped_from': attribution.get('capped_from')})
        out[res] += 1
        by_kind[kind][res] += 1
    row = {'label': a.label, 'scoring_protocol': '4.4-repair-20261111',
           'files': len(truth), 'results': dict(out), 'by_kind': {k: dict(v) for k, v in by_kind.items()},
           'detail': detail}
    Path(a.output).write_text(json.dumps(row) + '\n')
    print(json.dumps({k: row[k] for k in ('label', 'files', 'results')}))


if __name__ == '__main__':
    main()
