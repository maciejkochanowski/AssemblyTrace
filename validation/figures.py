#!/usr/bin/env python3
"""Figures for the manuscript from scan outputs and benchmark tables.

usage: figures.py scan SCAN_JSON OUT_PREFIX     posterior of each version for every attributed file
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import LinearSegmentedColormap

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
                     'legend.fontsize': 8, 'figure.dpi': 150, 'savefig.dpi': 300})
GREENS = LinearSegmentedColormap.from_list('at', ['#ffffff', '#cfe6cf', '#4e9a4e', '#17531b'])
def _short(path, n=38):
    return path if len(path) <= n else '...' + path[-(n - 3):]


def fig_scan(scan_json, prefix):
    r = json.loads(Path(scan_json).read_text(encoding='utf-8'))
    versions = r['graph']['versions']
    vids = [v['id'] for v in versions]
    att = [a for a in r['attributions'] if a['attribution']['status'] != 'no_evidence'] or r['attributions']
    att = sorted(att, key=lambda a: (a['kind'], a['relpath']))
    fig, ax = plt.subplots(figsize=(7.2, 0.26 * len(att) + 1.6))
    mat = [[a['attribution']['posterior'].get(v, 0.0) for v in vids] for a in att]
    ax.imshow(mat, cmap=GREENS, vmin=0, vmax=1, aspect='auto')
    ax.set_xticks(range(len(vids)))
    labels = []
    for v in versions:
        f = Path(v['files'][0]).name
        labels.append(f'{v["id"]}\n{f if len(f) <= 18 else f[:16] + ".."}')
    ax.set_xticklabels(labels)
    ax.set_yticks(range(len(att)))
    ax.set_yticklabels([f'{_short(a["relpath"])}  ({a["kind"]})' for a in att])
    for i, a in enumerate(att):
        s = a['attribution']
        lbf = s.get('log10_bayes_factor')
        txt = s['status'] if lbf is None or not math.isfinite(lbf) else f'{s["status"]}, 10^{lbf:.0f}' if lbf >= 2 else f'{s["status"]}, {10**lbf:.1f}'
        for j, v in enumerate(vids):
            p = s['posterior'].get(v, 0.0)
            if p >= 0.5:
                ax.text(j, i, f'{p:.2f}', ha='center', va='center', color='white' if p > 0.75 else 'black', fontsize=7)
        ax.text(len(vids) - 0.45, i, txt, ha='left', va='center', fontsize=7, color='#333', clip_on=False)
    ax.set_xlim(-0.5, len(vids) - 0.5)
    ax.set_title('Posterior probability of each version per artefact', loc='left')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    fig.savefig(f'{prefix}.png', bbox_inches='tight'); fig.savefig(f'{prefix}.pdf', bbox_inches='tight')
    print('wrote', f'{prefix}.png')


if __name__ == '__main__':
    if sys.argv[1] == 'scan':
        fig_scan(sys.argv[2], sys.argv[3])
