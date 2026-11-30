#!/usr/bin/env python3
"""Attribution with one kind of evidence left out, from the per-group results a scan stores (no rescan).

A scan keeps, for every file, each evidence group's log-likelihood per version, its item and observation
counts, the best version's inconsistent items and the fit test. The decision of attribute.Evidence.summary is
recomputed here from those with the named groups removed, and scored against the truth as attribution_real.py
does. With no group removed the recomputation must give the stored status and best version for every file;
the script checks this first.

usage: attribution_ablation.py --scan DIR --truth truth.tsv --label NAME --output rows.json
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from assemblytrace.attribute import (CAPPED_STATUS, CONFIDENT, CONFLICT_LOG10, CONTENT_GROUPS, FIT_MIN, FIT_P,  # noqa: E402
                                     MIN_CONTENT_OBSERVATIONS, STRONG_GROUPS, WHOLE_SEQUENCE_GROUPS, jeffreys, LN10)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from attribution_real import CONFIDENT as RC, DETECTED, WEAK  # noqa: E402

DROPS = {'none': (), 'ref_alleles': ('ref_alleles',), 'md_bases': ('md_bases',), 'proteins': ('proteins',),
         'digests_sequences': ('digests', 'sequences'), 'header': ('header',), 'coordinates': ('coordinates',),
         'cds_frame': ('cds_frame', 'cds_fit'), 'metrics_label': ('metrics', 'label'),
         'all_content': CONTENT_GROUPS, 'all_layout': ('header', 'coordinates', 'cds_frame', 'cds_fit', 'metrics', 'label')}


def _lse(xs):
    m = max(xs)
    return m if m == float('-inf') else m + math.log(sum(math.exp(x - m) for x in xs))


def decide(att, versions, content, drop):
    groups = {g: r for g, r in (att.get('groups') or {}).items() if g not in drop}
    if not groups:
        return 'no_evidence', None
    size = Counter(content[v] for v in versions)
    prior = {v: -math.log(len(size) * size[content[v]]) for v in versions}
    total = {v: sum(r['log_likelihood'][v] for r in groups.values()) for v in versions}
    post = {v: total[v] + prior[v] for v in versions}
    ranked = sorted(versions, key=lambda v: -post[v])
    best = ranked[0]
    lbf = (post[best] - post[ranked[1]]) / LN10 if len(ranked) > 1 else None
    ties = [v for v in ranked if abs(post[v] - post[best]) < 1e-5]
    strong = [g for g in groups if g in STRONG_GROUPS]
    misfit = [g for g, r in groups.items() if r['inconsistent_with_best'] >= FIT_MIN and r['fit_p'] < FIT_P]
    conflict = [g for g, r in groups.items() if (r['log10_bayes_factor'] or 0) >= CONFLICT_LOG10
                and content[r['best']] != content[best]]
    if strong and all(groups[g]['matching_no_version'] == groups[g]['items'] for g in strong):
        return 'matches_no_version', None
    if misfit:
        return 'inconsistent_with_every_version', None
    if conflict:
        return 'conflicting_evidence', None
    if len(ties) > 1:
        return 'undecided', ties
    status = jeffreys(lbf) if lbf is not None else 'decisive'
    content_obs = sum(r['observations'] for g, r in groups.items() if g in CONTENT_GROUPS)
    whole = any(g in WHOLE_SEQUENCE_GROUPS for g in groups)
    basis = ('content' if whole or content_obs >= MIN_CONTENT_OBSERVATIONS else 'content_sparse') \
        if any(g in CONTENT_GROUPS for g in groups) else 'layout_only'
    if status in CONFIDENT and basis != 'content':
        status = CAPPED_STATUS
    return status, best


def score(st, best, made_from, vid, content):
    best = best if isinstance(best, list) else ([best] if best else [])
    if made_from == 'withheld':
        return 'withheld_detected' if st in DETECTED else ('withheld_assigned' if st in RC else
                                                          'withheld_assigned_weak' if st in WEAK else 'withheld_undecided')
    tv = vid.get(made_from)
    same = bool(best) and all(content.get(b) == content.get(tv) for b in best)
    if st == 'no_evidence':
        return 'no_evidence'
    if same:
        return 'correct_tied_identical' if st == 'undecided' else 'correct_confident' if st in RC else 'correct_weak'
    if st == 'undecided' and any(content.get(b) == content.get(tv) for b in best):
        return 'undecided_covering_truth'
    if st == 'undecided' or not best:
        return 'undecided_missing_truth' if best else 'undecided'
    return 'wrong_confident' if st in RC else 'wrong_weak'


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--scan', required=True); p.add_argument('--truth', required=True)
    p.add_argument('--label', default=''); p.add_argument('--output', required=True)
    a = p.parse_args(argv)
    scan = json.loads((Path(a.scan) / 'scan.json').read_text())
    versions = [v['id'] for v in scan['graph']['versions']]
    content = {v['id']: v.get('content_class') or v['id'] for v in scan['graph']['versions']}
    vid = {f: v['id'] for v in scan['graph']['versions'] for f in v['files']}
    truth = {r[0]: r[1] for r in csv.reader(open(a.truth), delimiter='\t') if r}
    att = {x['relpath']: x for x in scan['attributions']}
    mismatch = 0
    out = {d: Counter() for d in DROPS}
    for rel, made_from in truth.items():
        x = att.get(rel)
        if x is None:
            continue
        A = x['attribution']
        if not A.get('groups'):
            for d in DROPS:
                out[d][score(A['status'], A.get('best'), made_from, vid, content)] += 1
            continue
        st0, b0 = decide(A, versions, content, ())
        b_stored = A.get('best')
        if st0 != A['status'] or (sorted(b0) if isinstance(b0, list) else b0) != (sorted(b_stored) if isinstance(b_stored, list) else b_stored):
            mismatch += 1
        for d, drop in DROPS.items():
            st, b = decide(A, versions, content, drop)
            out[d][score(st, b, made_from, vid, content)] += 1
    row = {'label': a.label, 'recompute_mismatch': mismatch, 'results': {d: dict(c) for d, c in out.items()}}
    Path(a.output).write_text(json.dumps(row) + '\n')
    print(json.dumps({'label': a.label, 'recompute_mismatch': mismatch}))


if __name__ == '__main__':
    main()
