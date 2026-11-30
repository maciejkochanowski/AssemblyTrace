"""Single-file HTML report for a project scan. No external resources."""
from __future__ import annotations

import html
import json
from pathlib import Path

CSS = """
body{font:15px/1.45 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;color:#1b1b1b;max-width:1180px;margin:2rem auto;padding:0 1rem;background:#fff}
h1{font-size:1.6rem;margin:.2rem 0}h2{font-size:1.2rem;margin:2rem 0 .6rem;border-bottom:1px solid #ddd;padding-bottom:.3rem}
table{border-collapse:collapse;width:100%;font-size:.92rem}th,td{padding:.35rem .5rem;border-bottom:1px solid #e3e3e3;text-align:left;vertical-align:top}
th{background:#f4f4f4;position:sticky;top:0}td.num{text-align:right;font-variant-numeric:tabular-nums}
.verdict{display:inline-block;padding:.15rem .55rem;border-radius:4px;font-weight:600}
.pass{background:#dcefdc;color:#17531b}.review{background:#fff1cc;color:#6b4e00}.fail{background:#f9d7d7;color:#7a1414}
.decisive{color:#17531b;font-weight:600}.strong{color:#2b6a2f}.positive{color:#6b4e00}.weak,.undecided,.no_evidence{color:#7a1414}
.matrix td{text-align:center}.matrix td.best{background:#dcefdc;font-weight:600}.matrix td.miss{color:#bbb}
.muted{color:#666}.small{font-size:.85rem}.graph{margin:.5rem 0 1rem}svg text{font:12px system-ui}
code{background:#f4f4f4;padding:.05rem .3rem;border-radius:3px}
details summary{cursor:pointer;color:#2a5d9f}
"""


def _esc(x):
    return html.escape('' if x is None else str(x))


def _svg_graph(versions):
    """Horizontal lineage: nodes left to right, arrows from parent."""
    if not versions:
        return ''
    xs = {v['id']: 90 + i * 170 for i, v in enumerate(versions)}
    w = 90 + len(versions) * 170
    parts = [f'<svg class="graph" width="{w}" height="110" viewBox="0 0 {w} 110" role="img" aria-label="Version lineage">',
             '<defs><marker id="ah" markerWidth="8" markerHeight="8" refX="6" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="#555"/></marker></defs>']
    for v in versions:
        if v.get('parent') and v['parent'] in xs:
            x1, x2 = xs[v['parent']] + 55, xs[v['id']] - 55
            parts.append(f'<line x1="{x1}" y1="45" x2="{x2}" y2="45" stroke="#555" stroke-width="1.5" marker-end="url(#ah)"/>')
    for v in versions:
        x = xs[v['id']]
        label = Path(v['files'][0]).name
        if len(label) > 22:
            label = label[:20] + '..'
        parts.append(f'<rect x="{x-55}" y="25" width="110" height="40" rx="6" fill="#eef4fb" stroke="#2a5d9f"/>'
                     f'<text x="{x}" y="42" text-anchor="middle" font-weight="600">{_esc(v["id"])}</text>'
                     f'<text x="{x}" y="58" text-anchor="middle" class="small">{_esc(label)}</text>'
                     f'<text x="{x}" y="85" text-anchor="middle" fill="#666">{v["n_sequences"]} seq, {v["total_length"]/1e6:.2f} Mb</text>')
    parts.append('</svg>')
    return ''.join(parts)


def render(result: dict) -> str:
    versions = result['graph']['versions']
    vids = [v['id'] for v in versions]
    att = result['attributions']
    verdict = result['verdict']
    out = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
           '<title>AssemblyTrace scan</title><style>', CSS, '</style>',
           '<h1>AssemblyTrace scan</h1>',
           f'<p class="muted">{_esc(result["project"])} <span class="small">run {_esc(result["run_id"])}, {_esc(result["created_utc"])}</span></p>',
           f'<p>Verdict: <span class="verdict {verdict["status"]}">{_esc(verdict["status"])}</span> {_esc(verdict["summary"])}</p>']
    out.append('<h2>Assembly versions</h2>')
    out.append(_svg_graph(versions))
    out.append('<table><tr><th>Version</th><th>Files</th><th>Sequences</th><th>Total length</th><th>Derived from</th><th>seqcol digest</th></tr>')
    for v in versions:
        out.append(f'<tr><td><b>{_esc(v["id"])}</b></td><td>{"<br>".join(_esc(f) for f in v["files"])}</td>'
                   f'<td class="num">{v["n_sequences"]:,}</td><td class="num">{v["total_length"]:,}</td>'
                   f'<td>{_esc(v.get("parent") or "")}</td><td><code>{_esc(v["digest"])}</code></td></tr>')
    out.append('</table>')
    out.append('<h2>Differences between versions</h2>')
    out.append('<table><tr><th>Pair</th><th>Relation</th><th>Identical contigs</th><th>SNV</th><th>Insertions</th><th>Deletions</th><th>Complex</th><th>Indel bases</th><th>Replaced stretches</th><th>Unresolved</th></tr>')
    for p in result['graph']['pairs']:
        c = p['event_counts']
        out.append(f'<tr><td>{_esc(p["a"])} to {_esc(p["b"])}</td><td>{_esc(p["comparison"]["relation"]["kind"])}</td>'
                   f'<td class="num">{p["identical_contigs"]}/{p["contig_pairs"]}</td><td class="num">{c.get("SNV",0):,}</td>'
                   f'<td class="num">{c.get("INS",0):,}</td><td class="num">{c.get("DEL",0):,}</td><td class="num">{c.get("COMPLEX",0):,}</td>'
                   f'<td class="num">{p.get("indel_bases",0):,}</td><td class="num">{len(p.get("stretches", []))}</td>'
                   f'<td class="num">{len(p["unresolved"])}</td></tr>')
    out.append('</table>')
    if result.get('curation'):
        out.append('<p class="small muted">Change tracks, per lineage transition, in <code>curation/</code>: the changes as VCF in '
                   'the earlier version\'s coordinates (<code>bcftools consensus</code> applied to the earlier version gives the '
                   'later one) and BED tracks for both versions.</p>')
    out.extend(_control_sections(result.get('control') or {}, result))
    out.append('<h2>Attribution of artefacts to versions</h2>')
    out.append('<p class="small muted">Cells show posterior probabilities among the listed versions, from evidence grouped by the mechanism '
               'that produced it in each file (one header, the REF alleles, the MD tags, the proteins, one report). '
               'The prior gives each content class equal mass and divides that mass among its versions. '
               'Version selection and log10 BF use likelihoods, without prior odds; tied likelihoods stay undecided. '
               'log10 BF compares the leading version with the runner-up on Jeffreys\' scale: decisive at 2 or more, '
               'very strong at 1.5, strong at 1, substantial at 0.5. A file whose evidence no listed version explains is '
               'reported as inconsistent with every version; groups favouring different content classes, as conflicting evidence. '
               'These probabilities are conditional on the listed candidates and the model.</p>')
    out.append('<table class="matrix"><tr><th style="text-align:left">Artefact</th><th>Kind</th>' + ''.join(f'<th>{_esc(v)}</th>' for v in vids) + '<th>log10 BF</th><th>Evidence groups (items, discordant)</th><th>Status</th></tr>')
    for r in att:
        a = r['attribution']
        post = a.get('posterior', {})
        best = a.get('best')
        cells = []
        for v in vids:
            p = post.get(v)
            cls = 'best' if (best == v or (isinstance(best, list) and v in best)) else ('miss' if p is not None and p < 0.01 else '')
            cells.append(f'<td class="{cls}">{"" if p is None else f"{p:.3f}"}</td>')
        lbf = a.get('log10_bayes_factor')
        bf_txt = '' if lbf is None else f'{lbf:.1f}'
        ev = ', '.join(f'{k} {v}' + (f' (discordant {a["discordance"][k]:.1%})' if a.get('discordance', {}).get(k) else '') for k, v in sorted(a.get('evidence_counts', {}).items()))
        if a.get('closest'):
            c = a['closest']
            ev += f'; closest {c["version"]} ({c["group"]}: {c["inconsistent"]} of {c["items"]} items inconsistent)'
        if a.get('conflicting_groups'):
            ev += '; conflicting: ' + ', '.join(f'{g} favours {a["groups"][g]["best"]}' for g in a['conflicting_groups'])
        out.append(f'<tr><td style="text-align:left">{_esc(r["relpath"])}</td><td>{_esc(r["kind"])}</td>' + ''.join(cells)
                   + f'<td>{bf_txt}</td><td class="small">{_esc(ev)}</td><td class="{a["status"]}">{_esc(a["status"])}</td></tr>')
    out.append('</table>')
    out.extend(_content_class_section(versions, att))
    if verdict.get('findings'):
        out.append('<h2>Findings</h2><ul>')
        for f in verdict['findings']:
            out.append(f'<li>{_esc(f)}</li>')
        out.append('</ul>')
    out.append('<h2>Details</h2><details><summary>Evidence per artefact</summary><table><tr><th>Artefact</th><th>Detail</th></tr>')
    for r in att:
        out.append(f'<tr><td>{_esc(r["relpath"])}</td><td><code class="small">{_esc(json.dumps(r["detail"], ensure_ascii=False)[:1500])}</code></td></tr>')
    out.append('</table></details>')
    out.append('<p class="small muted">Files written beside this report: scan.json (complete results), attribution.tsv, events.tsv, prov.json (W3C PROV), assemblytrace-ro-crate-metadata.json (detached RO-Crate 1.2), assemblytrace.lock.json.</p>')
    out.append('</html>')
    return ''.join(out)


def _table(head, rows):
    return ('<table><tr>' + ''.join(f'<th>{_esc(h)}</th>' for h in head) + '</tr>'
            + ''.join('<tr>' + ''.join(f'<td>{_esc(c)}</td>' for c in r) + '</tr>' for r in rows) + '</table>')


def _content_class_section(versions, attributions):
    """Keep sequence-content resolution visible when renamed version IDs tie."""
    members = {}
    for v in versions:
        members.setdefault(v.get('content_class') or v['id'], []).append(v['id'])
    rows = []
    for row in attributions:
        result = row['attribution'].get('content_class_attribution')
        if not result or not result.get('posterior'):
            continue
        best = result.get('best')
        classes = best if isinstance(best, list) else [best] if best is not None else []
        lbf = result.get('log10_bayes_factor')
        rows.append((row['relpath'], ', '.join(classes),
                     '; '.join(f'{c}: {", ".join(members.get(c, []))}' for c in classes),
                     '; '.join(f'{c}: {result["posterior"][c]:.3f}' for c in classes),
                     '' if lbf is None else f'{lbf:.3f}', result['status']))
    if not rows:
        return []
    return ['<h2>Content-class resolution</h2>',
            '<p class="small muted">Renamed or reordered versions with identical sequence content belong to one class. '
            'A content class can be resolved even when evidence cannot distinguish its member versions. '
            'Class likelihoods average over members; class posteriors sum their probabilities. '
            'Class Bayes factors compare these marginal likelihoods, separately from the version contrasts above.</p>',
            _table(('Artefact', 'Content class', 'Member versions', 'Class posterior', 'Class log10 BF', 'Class status'), rows)]


def _control_sections(c, result):
    if not c:
        return []
    out = []
    summ = c.get('stage_summary', {})
    out.append('<h2>Inventory: every file by stage</h2>')
    rows = [(s.replace('_', ' '), sum(k.values()), ', '.join(f'{n} {kind}' for kind, n in sorted(k.items())))
            for s, k in sorted(summ.get('by_stage', {}).items())]
    out.append(_table(('Stage', 'Files', 'Kinds'), rows))
    if summ.get('unrecognised_extensions'):
        out.append('<p class="small">Unrecognised files by extension: ' + _esc(', '.join(
            f'{e} {n}' for e, n in sorted(summ['unrecognised_extensions'].items()))) + '. Full list: inventory.tsv.</p>')
    out.append('<h2>Integrity</h2>')
    issues = c.get('integrity', [])
    out.append(_table(('Severity', 'File', 'Problem', 'Detail'), [(i['severity'], i['file'], i['code'], i.get('detail', ''))
                                                                 for i in sorted(issues, key=lambda x: (x['severity'] != 'error', x['file']))])
               if issues else '<p>No damaged, empty, truncated, mis-checksummed or stale files.</p>')
    if c.get('reference_indexes'):
        out.append('<h2>Reference indexes</h2>')
        out.append(_table(('Index', 'FASTA beside it', 'FASTA version', 'Index describes', 'Status'),
                          [(r['index'], r.get('fasta') or '', r.get('fasta_version') or '', r.get('index_version') or '', r['status'])
                           for r in c['reference_indexes']]))
    rd = c.get('reads', {})
    if any(rd.get(k) for k in ('pairs', 'qc_reports', 'alignment_sources')):
        out.append('<h2>Raw reads</h2>')
        if rd.get('pairs'):
            out.append(_table(('Pair', 'Mate 1', 'Mate 2', 'Reads 1', 'Reads 2', 'Shared names', 'Status'),
                              [(p['pair'], p.get('mate1', ''), p.get('mate2', ''), p.get('reads1', ''), p.get('reads2', ''),
                                p.get('shared_names', ''), p['status']) for p in rd['pairs']]))
        if rd.get('qc_reports'):
            out.append(_table(('QC report', 'Reads reported', 'Reports on', 'Read files with that count', 'Status'),
                              [(q['report'], q['read_count'], q.get('reports_on') or '', ', '.join(q['matching_read_files']), q['status'])
                               for q in rd['qc_reports']]))
        if rd.get('alignment_sources'):
            out.append(_table(('Alignment', 'Reads come from', 'Explained', 'Status'),
                              [(s['alignment'], ', '.join(f'{x["reads"]} ({x["containment"]:.0%})' for x in s.get('sources', [])),
                                s.get('explained', ''), s['status']) for s in rd['alignment_sources']]))
    out.append(f'<h2>Declared versus observed provenance</h2><p class="small muted">{c.get("statements", 0)} recorded commands '
               '(scripts, logs, tool headers, Snakemake records) were matched to project files. A declared version is confirmed '
               'or contradicted by the content of the file it names.</p>')
    if c.get('claims'):
        out.append(_table(('File', 'Declared', 'Observed', 'Verdict', 'Recorded at'),
                          [(x['artefact'], ', '.join(x['declared']), f'{x["observed"] or ""} ({x["observed_status"] or "no evidence"})',
                            x['verdict'], '; '.join(x['where'][:3])) for x in c['claims']]))
    if c.get('lineage_claims'):
        out.append(_table(('Version', 'Recorded parent', 'Parent from the sequences', 'Verdict', 'Recorded at'),
                          [(e['child'], e['parent'], e.get('inferred_parent') or '', e['verdict'], e['where']) for e in c['lineage_claims']]))
    if c.get('copies'):
        out.append(_table(('Copy', 'Source', 'Status', 'Recorded at'), [(x['copy'], x['source'], x['status'], x['where']) for x in c['copies']]))
    if c.get('external_inputs'):
        out.append('<p class="small">Inputs named in workflow records but absent from the project: '
                   + _esc(', '.join(c['external_inputs'][:30])) + ('...' if len(c['external_inputs']) > 30 else '') + '</p>')
    j = c.get('joint', {})
    if j.get('chains'):
        out.append('<h2>Derivation chains</h2><p class="small muted">Files linked by recorded commands or shared identifiers '
                   'should come from one version. Each link is a factor that prefers both ends on the same version (5% chance '
                   'of a crossing); belief propagation gives every file its marginal version. A link whose ends are jointly more '
                   'than 95% likely to lie on different versions is a break; the data cannot say which end is stale. '
                   'Liftovers and commands reading several versions are not same-version links.</p>')
        out.append(_table(('Members', 'Version of each member (probability)'),
                          [(', '.join(ch['members']), '; '.join(f'{m} {v} ({ch["members_probability"][m]:.3f})'
                                                               for m, v in ch['members_versions'].items()))
                           for ch in j['chains']]))
        if j.get('breaks'):
            out.append(_table(('Link', 'Versions of its ends', 'P(different)', 'Level', 'Recorded at'),
                              [(' and '.join(b['files']), ' and '.join(b['versions']), f'{b["probability_different"]:.3f}',
                                b['level'].replace('_', ' '), b.get('where') or b['link']) for b in j['breaks']]))
        if j.get('inherited'):
            out.append(_table(('File without own evidence', 'Inherits', 'Probability', 'Through'),
                              [(f, x['version'], f'{x["probability"]:.3f}', ', '.join(x['via'][:4]))
                               for f, x in sorted(j['inherited'].items())]))
    st = c.get('stages', {})
    if st.get('matrix'):
        stages = sorted({s for v in st['matrix'].values() for s in v})
        out.append('<h2>Stages per version</h2><p class="small muted">Number of files of each stage attributed to each version.</p>')
        rows = [(v + (' (latest)' if v == result['graph'].get('latest') else ''),) + tuple(len(st['matrix'][v].get(s, [])) or '' for s in stages)
                for v in st['matrix']]
        out.append(_table(('Version',) + tuple(s.replace('_', ' ') for s in stages), rows))
    return out
