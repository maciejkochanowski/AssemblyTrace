#!/usr/bin/env python3
"""Score the lineage of a project scan against the versions each assembly was really made from.

truth: TSV of child file, parent file ('-' for a version made from reads); files are assembly paths
relative to the project, as in scan.json. For every version that is not a root of the truth, the tool's
claim is counted as correct (the parent it names is the true one), wrong (another version), or no claim;
a claim resting on the inherited layout may name an ancestor when the true parent is not in the project,
which counts as correct_ancestor. Versions with no claim are checked for whether the true parent is among
the candidates the tool lists. Roots are counted as found (no parent claimed) or given a parent (wrong).

usage: lineage_eval.py --scan DIR --truth truth.tsv --label NAME --output row.json
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--scan', required=True); p.add_argument('--truth', required=True)
    p.add_argument('--label', default=''); p.add_argument('--output', required=True)
    a = p.parse_args(argv)
    g = json.loads((Path(a.scan) / 'scan.json').read_text())['graph']
    vid = {f: v['id'] for v in g['versions'] for f in v['files']}
    by = {v['id']: v for v in g['versions']}
    truth = {r[0]: (None if r[1] == '-' else r[1]) for r in csv.reader(open(a.truth), delimiter='\t') if r}
    tparent = {vid[c]: (vid[p_] if p_ else None) for c, p_ in truth.items() if c in vid and (p_ is None or p_ in vid)}

    def t_ancestors(x):
        out = set()
        while tparent.get(x):
            x = tparent[x]; out.add(x)
        return out

    res, rows = Counter(), []
    for c, tp in tparent.items():
        v = by[c]
        claim, basis = v.get('parent'), v.get('lineage_basis')
        if tp is None:
            r = 'root_given_parent' if claim else 'root_found'
        elif claim is None:
            r = 'no_claim_candidates_cover' if tp in (v.get('parent_candidates') or []) else 'no_claim'
        elif claim == tp:
            r = 'correct'
        elif basis == 'layout' and claim in t_ancestors(c):
            r = 'correct_ancestor'
        else:
            r = 'wrong'
        res[r] += 1
        rows.append({'version': c, 'files': v['files'], 'true_parent': tp, 'claimed': claim, 'basis': basis,
                     'candidates': v.get('parent_candidates'), 'result': r})
    out = {'label': a.label, 'versions': len(tparent), 'results': dict(res), 'latest': g.get('latest'),
           'latest_status': g.get('latest_status'), 'detail': rows}
    Path(a.output).write_text(json.dumps(out) + '\n')
    print(json.dumps({k: out[k] for k in ('label', 'versions', 'results', 'latest_status')}))


if __name__ == '__main__':
    main()
