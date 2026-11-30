"""One-command project audit: versions, their differences, attribution of every file, provenance exports."""
from __future__ import annotations

import math

import csv
import io
import json
import sys
from pathlib import Path

from .scan import scan
from . import claims
from .versions import version_graph
from .attribute import attribute_all
from .core import load
from .curation import safe_name, curation_paths, write_curation
from .lift import transition
from .prov import prov_json, ro_crate, lockfile
from .report import render
from .io_safety import atomic_write_text, validate_output_paths
from .summary import OUTPUTS, SUMMARY_NAME, compact_summary, incomplete_summary
VERSION_BOUND = ('gff', 'protein', 'vcf', 'busco', 'quast', 'bed', 'agp')


def _log(msg):
    print(f'assemblytrace: {msg}', file=sys.stderr, flush=True)


def _same_content(graph, x, y):
    cls = {v['id']: v['content_class'] for v in graph['versions']}
    return cls.get(x) == cls.get(y)


def _pair(graph, x, y):
    return next(p for p in graph['pairs'] if {p['a'], p['b']} == {x, y})


def project_control(sc, graph, attributions, project, log):
    """Integrity, indexes, declared versus observed provenance, derivation chains, raw reads, stages."""
    from . import inventory, claims
    arts = sc['artefacts']
    same = lambda x, y: x is not None and y is not None and _same_content(graph, x, y)
    version_of_file = {f: v['id'] for v in graph['versions'] for f in v['files']}
    from .scan import Cache
    issues, duplicates = inventory.integrity(arts, project, sc.get('broken_links', []), cache=Cache(project))
    resolver = claims.Resolver([a['relpath'] for a in arts], project.name)
    statements = claims.collect_statements(arts, resolver)
    declared, lineage, links, copies = claims.derive(statements, arts, version_of_file, same)
    for r in attributions:                       # files linked through shared identifiers
        for key in ('protein', 'interproscan', 'cds'):
            g = (r.get('detail') or {}).get(key, {})
            if isinstance(g, dict) and g.get('gff'):
                links.append({'a': r['relpath'], 'b': g['gff'], 'kind': 'shared_identifiers', 'where': key})
    att = {r['relpath']: r['attribution'] for r in attributions}
    claim_rows = claims.compare_claims(declared, att, same)
    lineage_rows = claims.compare_lineage(lineage, graph['versions'], same)
    sha = {a['relpath']: a.get('sha256') for a in arts}
    copy_rows = []
    for c in copies:
        a_, b_ = sha.get(c['source']), sha.get(c['copy'])
        if a_ and b_:
            copy_rows.append({**c, 'status': 'identical' if a_ == b_ else 'differs'})
    joint = claims.joint_attribution(attributions, links, same)
    reads = claims.read_links(arts)
    indexes = inventory.stale_reference_indexes(arts, attributions, version_of_file, same, graph)
    stages = inventory.stage_matrix(arts, attributions, graph['versions'], graph.get('latest'), same, joint['inherited'])
    external = sorted({x for s in statements for x in s.get('external', [])})
    log(f'control: {len(issues)} integrity notes, {len(statements)} recorded commands, {len(claim_rows)} declared versions, '
        f'{len(links)} derivation links, {len(joint["breaks"])} chain breaks')
    return {'integrity': issues, 'duplicates': duplicates, 'statements': len(statements), 'claims': claim_rows,
            'lineage_claims': lineage_rows, 'copies': copy_rows, 'links': links, 'joint': joint, 'reads': reads,
            'reference_indexes': indexes, 'stages': stages, 'stage_summary': inventory.stage_summary(arts),
            'external_inputs': external}


STALE_LOG10 = 1.5          # log10 likelihood ratio of the file's version over the latest that makes it stale


def verdict(graph, attributions, control=None) -> dict:
    findings = []
    status = 'pass'
    control = control or {}
    errors = [i for i in control.get('integrity', []) if i['severity'] == 'error']
    if errors:
        status = 'fail'
        findings.append(f'{len(errors)} file integrity error(s): ' + '; '.join(f'{i["file"]} {i["code"]}' for i in errors[:8])
                        + (' ...' if len(errors) > 8 else '') + '.')
    for r in control.get('reference_indexes', []):
        if r['status'] == 'stale':
            status = 'fail'
            findings.append(f'{r["index"]} indexes {r["index_version"]}, but the FASTA beside it is {r["fasta_version"]}: '
                            'aligners using this index work on the old sequence.')
    for c in control.get('claims', []):
        if c['verdict'] == 'contradicted':
            status = 'fail'
            findings.append(f'{c["artefact"]}: the workflow record ({", ".join(c["where"][:2])}) says it was made from '
                            f'{", ".join(c["declared"])}, its content shows {c["observed"]} ({c["observed_status"]}).')
        elif c['verdict'] == 'contradicted_by_unlisted_reference':
            status = 'fail'
            findings.append(f'{c["artefact"]}: the workflow record ({", ".join(c["where"][:2])}) says it was made from '
                            f'{", ".join(c["declared"])}, but its content fits no version in the project ({c["observed_status"]}).')
        elif c['verdict'] in ('conflicting_declarations', 'conflicting_evidence'):
            status = 'review' if status == 'pass' else status
            what = 'workflow records name different versions' if c['verdict'] == 'conflicting_declarations' \
                else 'its evidence groups favour different versions'
            findings.append(f'{c["artefact"]}: {what} ({", ".join(c["declared"])} declared).')
    for e in control.get('lineage_claims', []):
        if e['verdict'] == 'differs':
            findings.append(f'{e["child"]} is recorded as made from {e["parent"]} ({e["where"]}), and elsewhere as made '
                            f'from {e["inferred_parent"]}; the first record read was used.')
    for c in control.get('copies', []):
        if c['status'] == 'differs':
            status = 'fail'
            findings.append(f'{c["copy"]} was recorded as a copy of {c["source"]} ({c["where"]}) but their contents differ.')
    for b in control.get('joint', {}).get('breaks', []):
        if b['level'] == 'break':
            status = 'fail'
        else:
            status = 'review' if status == 'pass' else status
        (fa, fb), (va, vb) = b['files'], b['versions']
        findings.append(f'Derivation link {"broken" if b["level"] == "break" else "possibly broken"} '
                        f'({b.get("where") or b["link"]}): {fa} is on {va} and {fb} on {vb} '
                        f'(probability {b["probability_different"]:.3f} that they lie on different versions); one of the two '
                        'was regenerated against another version without the other.')
    rd = control.get('reads', {})
    for p in rd.get('pairs', []):
        if p['status'] != 'consistent':
            status = 'fail' if p['status'] == 'inconsistent' else ('review' if status == 'pass' else status)
            findings.append(f'Paired read files {p["pair"]}: {p["status"].replace("_", " ")}.')
    for q in rd.get('qc_reports', []):
        if q['status'] != 'matches':
            status = 'review' if status == 'pass' else status
            findings.append(f'{q["report"]} reports {q["read_count"]:,} reads; {q["status"].replace("_", " ")}.')
    for s in rd.get('alignment_sources', []):
        if s.get('status') == 'reads_not_in_project':
            findings.append(f'{s["alignment"]}: its reads come from no read file in the project.')
    for s in control.get('stages', {}).get('stages_missing_latest', []):
        status = 'review' if status == 'pass' else status
        findings.append(f'Stage "{s["stage"].replace("_", " ")}" exists only for {", ".join(s["versions_with_files"])}, '
                        f'not for the latest version {s["latest"]}.')
    if control.get('external_inputs'):
        findings.append(f'{len(control["external_inputs"])} input file(s) named in workflow records are not in the project, e.g. '
                        + ', '.join(control['external_inputs'][:3]) + '.')
    versions = graph['versions']
    if not versions:
        return {'status': 'fail', 'summary': 'No assembly FASTA found in the project.', 'findings': [], 'latest_version': None}
    latest = graph.get('latest')
    if len(versions) > 1:
        basis = {'declared': 'declared as the release', 'recorded': 'the latest in the lineage the workflow records',
                 'ambiguous': 'taken as the latest, but this is ambiguous'}
        findings.append(f'{len(versions)} distinct assembly versions found across {sum(len(v["files"]) for v in versions)} FASTA files; '
                        f'{latest} is {basis.get(graph.get("latest_status"), "the latest")}.')
    if graph.get('latest_status') == 'ambiguous':
        status = 'review' if status == 'pass' else status
        findings.append(f'The latest version is ambiguous ({graph.get("latest_reason")}); declare it with --latest so '
                        'files are checked against the release.')
    for v in versions:
        if v.get('layout_check') == 'not_supported_by_layout':
            status = 'review' if status == 'pass' else status
            findings.append(f'{v["id"]}: the workflow records {v["parent"]} as its source, but {v["id"]} has contigs or '
                            f'header marks that {v["parent"]} lacks; check the record.')
        elif v.get('parent') is None and v.get('lineage_basis') is None and len(versions) > 1 and v.get('parent_candidates'):
            findings.append(f'{v["id"]}: its source is not recorded and the layout does not single one out (could be '
                            + ', '.join(v['parent_candidates']) + ').')
    for v in versions:
        if len(v['files']) > 1:
            findings.append(f'{v["id"]} is stored under {len(v["files"])} file names with identical content: ' + ', '.join(v['files']) + '.')
        if v.get('parent_relation') == 'same_sequence_content':
            findings.append(f'{v["id"]} has the same sequences as {v["parent"]} under different names or order.')
    for p in graph['pairs']:
        if p.get('stretches'):
            st = p['stretches']
            findings.append(f'{p["a"]} to {p["b"]}: {len(st)} stretch(es) differ beyond the local window '
                            f'({sum(x["length_a"] for x in st):,} bases replaced by {sum(x["length_b"] for x in st):,}), e.g. '
                            f'{st[0]["contig"]}:{st[0]["ref_pos"]:,}; each is one replacement event, the rest of the contig '
                            'is compared base by base.')
        if p['unresolved']:
            status = 'review' if status == 'pass' else status
            findings.append(f'{p["a"]} to {p["b"]}: {len(p["unresolved"])} contig(s) diverge beyond the local window; run paf-changes with a minimap2 alignment for these.')
    for r in attributions:
        a = r['attribution']
        if a['status'] in ('no_evidence', 'not_version_bound'):
            if a['status'] == 'no_evidence' and r['kind'] in VERSION_BOUND and len(versions) > 1:
                status = 'review' if status == 'pass' else status
                findings.append(f'{r["relpath"]}: no evidence distinguishes the versions for this file.')
            continue
        best = a['best']
        if a['status'] in ('matches_no_version', 'inconsistent_with_every_version', 'conflicting_evidence') \
                and r['kind'].split(':')[0] in VERSION_BOUND + ('bam', 'cram', 'sam', 'contig_table'):
            status = 'review' if status == 'pass' else status
            if a['status'] == 'conflicting_evidence':
                why = '; '.join(f'{g} favours {a["groups"][g]["best"]}' for g in a.get('conflicting_groups', []))
                findings.append(f'{r["relpath"]}: its evidence conflicts ({why}).')
            elif a.get('closest'):
                c = a['closest']
                findings.append(f'{r["relpath"]}: no version in the project explains it; closest {c["version"]}, with '
                                f'{c["inconsistent"]} of {c["items"]} {c["group"].replace("_", " ")} items inconsistent '
                                '(made from a version not kept, or mixed from several).')
            else:
                findings.append(f'{r["relpath"]}: it matches no version in the project (made from a reference not kept here).')
            continue
        if a['status'] in ('weak', 'undecided'):
            cands = best if isinstance(best, list) else [best]
            if len(cands) > 1 and all(_same_content(graph, cands[0], c) for c in cands):
                continue
            status = 'review' if status == 'pass' else status
            findings.append(f'{r["relpath"]}: attribution undecided ({a["status"]}).')
        elif isinstance(best, str) and latest and best != latest and not _same_content(graph, best, latest) \
                and r['kind'] in VERSION_BOUND + ('bam', 'cram', 'sam'):
            if r['kind'] in VERSION_BOUND:
                firm = graph.get('latest_status') in ('declared', 'recorded')
                # stale when the reference's own bases, as the file restates them, rule the latest version out: a
                # label capped for sparse evidence still says that the latest version does not fit
                ll = a.get('log_likelihood') or {}
                against = (ll[best] - ll[latest]) / math.log(10) if best in ll and latest in ll else 0.0
                stale = a['status'] in ('decisive', 'very_strong') or \
                    (a.get('basis') in ('content', 'content_sparse') and against >= STALE_LOG10)
                status = 'fail' if firm and stale else ('review' if status == 'pass' else status)
            findings.append(f'{r["relpath"]} belongs to {best} ({a["status"]}), not to the latest version {latest}.')
    summary = {'pass': 'Every file is intact, every version-bound file is attributable, and nothing contradicts the latest assembly or the workflow records.',
               'review': 'Some relations could not be settled from the evidence, or a stage lacks the latest version; see findings.',
               'fail': 'At least one file is damaged, stale or contradicts its declared or linked provenance; see findings.'}[status]
    return {'status': status, 'summary': summary, 'findings': findings, 'latest_version': latest}


def _finite(x):
    """JSON has no Infinity or NaN: such floats become null."""
    if isinstance(x, float):
        return x if x == x and x not in (float('inf'), float('-inf')) else None
    if isinstance(x, dict):
        return {k: _finite(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_finite(v) for v in x]
    return x


def _recorded_lineage(arts, project):
    """Lineage edges between assembly versions recorded by the workflow, before the version graph is built."""
    from .versions import group_versions
    vs = group_versions(arts)
    vof = {f: v['id'] for v in vs for f in v['files']}
    cls = {v['id']: v['content_class'] for v in vs}
    same = lambda a, b: cls.get(a) == cls.get(b)
    resolver = claims.Resolver([a['relpath'] for a in arts], Path(project).name)
    statements = claims.collect_statements(arts, resolver)
    _, lineage, _, _ = claims.derive(statements, arts, vof, same)
    return lineage


def run_project(project, out_dir, *, k=31, threads=4, full_hash=False, name=None, quiet=False, latest=None,
                license=None) -> dict:
    project = Path(project).resolve()
    out = Path(out_dir)
    outputs = [out / n for n in OUTPUTS]
    log = (lambda m: None) if quiet else _log
    log(f'scanning {project}')
    sc = scan(project, threads=threads, full_hash=full_hash, exclude=[out])
    inputs = [Path(a['path']) for a in sc['artefacts']]
    validate_output_paths(inputs, outputs)
    log(f'{len(sc["artefacts"])} files: ' + ', '.join(f'{v} {k_}' for k_, v in sorted(sc['counts'].items())))
    recorded = _recorded_lineage(sc['artefacts'], project)
    graph = version_graph(sc['artefacts'], k=k, with_kmers=False, recorded=[e for e in recorded if e['parent']],
                          origins=[e['child'] for e in recorded if not e['parent']], declared_latest=latest)
    log(f'{len(graph["versions"])} assembly version(s); {len(graph["pairs"])} pair(s) compared, '
        f'{sum(len(p["events"]) for p in graph["pairs"])} events; latest {graph.get("latest")}')
    attributions = attribute_all(sc, graph, log=lambda r: log(f'{r["relpath"]}: {r["attribution"]["status"]} {r["attribution"].get("best")}'))
    full = {v['id']: v for v in graph['full_versions']}
    curation = []                                 # change tracks of every lineage transition
    steps, seen, planned = [], set(), []
    mt = {v['id']: v.get('mtime', 0) for v in graph['full_versions']}
    for v in graph['versions']:
        if v.get('parent') and v.get('parent_relation') == 'sequence_change':
            steps.append((v['parent'], v['id']))
        elif v.get('parent') is None and v.get('lineage_basis') is None and v.get('nearest'):
            # source unknown: the changes to the most similar version, from the earlier file to the later one;
            # a comparison, not a claim about which came first
            x, y = sorted((v['nearest'], v['id']), key=lambda i: (mt.get(i, 0), int(i[1:]) if i[1:].isdigit() else 0))
            steps.append((x, y))
    for x, y in steps:
        if (x, y) in seen:
            continue
        seen.add((x, y))
        events, _, pre, post = transition(_pair(graph, x, y), x, y)
        if not events and not pre and not post:
            continue
        prefix = f'{safe_name(x)}_to_{safe_name(y)}.'
        outputs.extend(curation_paths(out / 'curation', prefix).values())
        planned.append((x, y, prefix, events, pre, post))
    # Discover every dynamic output before the first export is published. In
    # particular, resolving a curation directory symlink must not hide an input.
    validate_output_paths(inputs, outputs)
    # Invalidate the earlier completion marker before publishing any output.
    # Retain an explicit incomplete record on failure so census readers cannot
    # fall back to a mixed set of old and new legacy outputs. All destinations
    # have passed preflight; a safety rejection leaves previous outputs intact.
    pending = incomplete_summary(project)
    atomic_write_text(out / SUMMARY_NAME, json.dumps(pending, indent=1, allow_nan=False) + '\n')
    for x, y, prefix, events, pre, post in planned:
        curation += write_curation(out / 'curation', prefix, events,
                                   load(full[x]['representative']), a_path=full[x]['representative'], a_name=x, b_name=y,
                                   pre=pre, post=post)
    control = project_control(sc, graph, attributions, project, log)
    for a in sc['artefacts']:                    # bulky per-read data stays in the cache, not in the report
        a.pop('read_first_names', None)
        if a.get('reads'):
            a['reads'].pop('all_names', None)
    result = {'schema': 'assemblytrace.project.v1', 'run_id': pending['run_id'],
              'created_utc': pending['created_utc'],
              'project': str(project), 'source': pending['source'], 'k': k, 'scan': sc,
              'graph': {'versions': graph['versions'], 'latest': graph.get('latest'),
                        'latest_status': graph.get('latest_status'), 'latest_reason': graph.get('latest_reason'),
                        'pairs': [{kk: vv for kk, vv in p.items() if kk != 'panel'} for p in graph['pairs']]},
              'attributions': attributions, 'control': control}
    result['curation'] = [str(x.relative_to(out)) for x in curation]
    result['verdict'] = verdict(result['graph'], attributions, control)
    out.mkdir(parents=True, exist_ok=True)
    atomic_write_text(out / 'scan.json', json.dumps(_finite(result), indent=1, ensure_ascii=False, allow_nan=False) + '\n')
    atomic_write_text(out / 'report.html', render(result))
    atomic_write_text(out / 'attribution.tsv', attribution_tsv(result))
    atomic_write_text(out / 'events.tsv', events_tsv(result))
    atomic_write_text(out / 'inventory.tsv', inventory_tsv(result))
    atomic_write_text(out / 'claims.tsv', claims_tsv(control))
    atomic_write_text(out / 'prov.json', json.dumps(_finite(prov_json(sc, graph, attributions)), indent=1, allow_nan=False) + '\n')
    written = [out / n for n in OUTPUTS if n != 'assemblytrace-ro-crate-metadata.json']
    written += curation
    crate = ro_crate(sc, graph, attributions, name=name or project.name, project=project, license=license, outputs=written)
    atomic_write_text(out / 'assemblytrace-ro-crate-metadata.json', json.dumps(crate, indent=1, allow_nan=False) + '\n')
    atomic_write_text(out / 'assemblytrace.lock.json', json.dumps(lockfile(sc, graph, attributions), indent=1) + '\n')
    completed_outputs = [out / n for n in OUTPUTS if n != SUMMARY_NAME] + curation
    summary = compact_summary(result, out, completed_outputs)
    atomic_write_text(out / SUMMARY_NAME, json.dumps(_finite(summary), indent=1, ensure_ascii=False, allow_nan=False) + '\n')
    log(f'verdict {result["verdict"]["status"]}: {result["verdict"]["summary"]}')
    return result


def attribution_tsv(result) -> str:
    vids = [v['id'] for v in result['graph']['versions']]
    s = io.StringIO(newline='')
    w = csv.writer(s, delimiter='\t', lineterminator='\n')
    w.writerow(['artefact', 'kind', 'best_version', 'status', 'log10_bayes_factor'] + [f'posterior_{v}' for v in vids]
               + ['evidence', 'content_class', 'content_class_status', 'content_class_log10_bayes_factor'])
    for r in result['attributions']:
        a = r['attribution']
        best = a.get('best')
        lbf = a.get('log10_bayes_factor')
        content = a.get('content_class_attribution', {})
        content_best = content.get('best')
        content_lbf = content.get('log10_bayes_factor')
        w.writerow([r['relpath'], r['kind'], ','.join(best) if isinstance(best, list) else (best or ''), a['status'],
                    '' if lbf is None else f'{lbf:.3f}']
                   + [f'{a["posterior"].get(v, 0):.4f}' if a.get('posterior') else '' for v in vids]
                   + [';'.join(f'{k}={v}' for k, v in sorted(a.get('evidence_counts', {}).items())),
                      ','.join(content_best) if isinstance(content_best, list) else (content_best or ''),
                      content.get('status', ''), '' if content_lbf is None else f'{content_lbf:.3f}'])
    return s.getvalue()


def events_tsv(result) -> str:
    s = io.StringIO(newline='')
    w = csv.writer(s, delimiter='\t', lineterminator='\n')
    w.writerow(['from', 'to', 'contig', 'type', 'pos_from', 'pos_to', 'ref', 'alt', 'contig_to'])
    for p in result['graph']['pairs']:
        for e in p['events']:
            w.writerow([p['a'], p['b'], e['contig'], e['type'], e['ref_pos'], e['alt_pos'], e['ref'], e['alt'],
                        e.get('contig_b', e['contig'])])
    return s.getvalue()


def inventory_tsv(result) -> str:
    s = io.StringIO(newline='')
    w = csv.writer(s, delimiter='\t', lineterminator='\n')
    w.writerow(['file', 'stage', 'kind', 'size', 'sha256', 'integrity', 'version', 'status', 'link_target'])
    att = {}
    for r in result['attributions']:
        att.setdefault(r.get('file', r['relpath']), []).append(r['attribution'])
    vfile = {f: v['id'] for v in result['graph']['versions'] for f in v['files']}
    inh = result.get('control', {}).get('joint', {}).get('inherited', {})
    for a in sorted(result['scan']['artefacts'], key=lambda x: (x.get('stage', ''), x['relpath'])):
        rs = att.get(a['relpath'], [])
        if a['relpath'] in vfile:
            ver, st = vfile[a['relpath']], 'is_version'
        elif a['relpath'] in inh:
            ver, st = inh[a['relpath']]['version'], 'inherited_via_links'
        elif rs:
            ver = ';'.join(str(r.get('best') if not isinstance(r.get('best'), list) else ','.join(r['best'])) for r in rs)
            st = ';'.join(r['status'] for r in rs)
        else:
            ver, st = '', ''
        w.writerow([a['relpath'], a.get('stage', ''), a['kind'], a.get('size', ''), a.get('sha256') or '',
                    a.get('integrity', ''), ver, st, a.get('link_target') or ''])
    return s.getvalue()


def claims_tsv(control) -> str:
    s = io.StringIO(newline='')
    w = csv.writer(s, delimiter='\t', lineterminator='\n')
    w.writerow(['artefact', 'declared', 'observed', 'observed_status', 'verdict', 'recorded_at'])
    for c in control.get('claims', []):
        w.writerow([c['artefact'], ','.join(c['declared']), c['observed'] or '', c['observed_status'] or '', c['verdict'],
                    '; '.join(c['where'])])
    return s.getvalue()
