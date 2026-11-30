"""Standards-based exports: W3C PROV-JSON, a detached RO-Crate 1.2 and a lockfile.

The lockfile pins every artefact to its content (SHA-256, seqcol digest for
assemblies) and to the version it was attributed to. ``verify`` recomputes
the content of each pinned file and reports drift, which is what a release
pipeline or a continuous-integration job needs to fail on.
"""
from __future__ import annotations

import json
import os
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

from .core import _sha256
from . import seqcol

LOCK_SCHEMA = 'assemblytrace.lock.v1'


def _now():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _ent(relpath):
    return 'at:' + quote(relpath, safe='/._-')


AT_NS = 'https://github.com/maciejkochanowski/AssemblyTrace/prov#'


def _clean(d):
    """PROV-JSON attribute values are literals: no nulls, no nested objects."""
    out = {}
    for k, v in d.items():
        if v is None:
            continue
        if isinstance(v, dict):
            for kk, vv in v.items():
                if vv is not None:
                    out[f'{k}_{kk}'] = vv
        elif isinstance(v, (list, tuple)):
            out[k] = ', '.join(map(str, v))
        else:
            out[k] = v
    return out


def prov_json(scan_result, graph, attributions) -> dict:
    """W3C PROV-JSON (Member Submission) of the project.

    Files and assembly versions are entities; a file holding a version's
    sequences is a specialisation of that version (specializationOf). A version
    derived from its parent is a revision (wasDerivedFrom with prov:Revision)
    through an inferred transition activity. A file attributed to a version is
    derived from it, without an activity: the derivation was inferred by
    AssemblyTrace from content, not observed, and carries the status and the
    log10 Bayes factor as attributes. Every prefix used is declared.
    """
    versions = {v['id']: v for v in graph['versions']}
    entities, activities, derived, generated, used, special = {}, {}, {}, {}, {}, {}
    n = 0

    def rid():
        nonlocal n
        n += 1
        return f'_:r{n}'
    for a in scan_result['artefacts']:
        if a['kind'] == 'other':
            continue
        e = {'prov:type': f'at:{a["kind"]}', 'at:sha256': a.get('sha256'), 'at:size': a.get('size'),
             'prov:label': a['relpath']}
        if a['kind'] == 'assembly':
            e['at:seqcolDigest'] = a.get('seqcol_digest')
        entities[_ent(a['relpath'])] = _clean(e)
    for vid, v in versions.items():
        entities['at:version/' + vid] = _clean({'prov:type': 'at:AssemblyVersion', 'at:seqcolDigest': v['digest'],
                                                'prov:label': vid})
        for f in v['files']:
            special[rid()] = {'prov:specificEntity': _ent(f), 'prov:generalEntity': 'at:version/' + vid}
    pairs = {frozenset((p['a'], p['b'])): p for p in graph['pairs']}
    for child, version in versions.items():
        parent = version.get('parent')
        if parent is None:
            continue
        p = pairs.get(frozenset((parent, child)))
        kind = p['comparison']['relation']['kind'] if p else version.get('parent_relation')
        counts = dict(p['event_counts']) if p else {}
        if p and p['a'] != parent:
            kind = {'subset_of_b': 'superset_of_b', 'superset_of_b': 'subset_of_b'}.get(kind, kind)
            counts['INS'], counts['DEL'] = counts.get('DEL', 0), counts.get('INS', 0)
        act = f'at:transition/{parent}_to_{child}'
        activities[act] = _clean({'prov:type': 'at:InferredVersionTransition', 'at:relation': kind,
                                  'at:events': len(p['events']) if p else None, 'at:events_by_type': counts,
                                  'at:lineageBasis': version.get('lineage_basis')})
        derived[rid()] = {'prov:generatedEntity': 'at:version/' + child, 'prov:usedEntity': 'at:version/' + parent,
                          'prov:activity': act, 'prov:type': 'prov:Revision'}
        used[rid()] = {'prov:activity': act, 'prov:entity': 'at:version/' + parent}
        generated[rid()] = {'prov:activity': act, 'prov:entity': 'at:version/' + child}
    for r in attributions:
        best = r['attribution'].get('best')
        if isinstance(best, str) and _ent(r.get('file', r['relpath'])) in entities:
            derived[rid()] = _clean({'prov:generatedEntity': _ent(r.get('file', r['relpath'])),
                                     'prov:usedEntity': 'at:version/' + best, 'at:inferred': True,
                                     'at:side': r['relpath'].split('#', 1)[1] if '#' in r['relpath'] else None,
                                     'at:status': r['attribution']['status'],
                                     'at:log10BayesFactor': r['attribution'].get('log10_bayes_factor')})
    return {'prefix': {'at': AT_NS}, 'entity': entities, 'activity': activities,
            'wasDerivedFrom': derived, 'wasGeneratedBy': generated, 'used': used, 'specializationOf': special}


EDAM = {'assembly': 'format_1929', 'protein': 'format_1929', 'cds_fasta': 'format_1929', 'gff': 'format_1975',
        'vcf': 'format_3016', 'bcf': 'format_3020', 'bam': 'format_2572', 'cram': 'format_3462', 'sam': 'format_2573',
        'fastq': 'format_1930', 'bed': 'format_3003', 'gfa': 'format_3975', 'genbank': 'format_1936'}
BINARY = ('bam', 'cram', 'bcf', 'ubam', 'bigwig', 'raw_signal', 'mmi')
CRATE_NAME = 'assemblytrace-ro-crate-metadata.json'
TERMS = {
    'kind': 'File category recognised by AssemblyTrace (assembly, gff, bam, ...)',
    'seqcolDigest': 'GA4GH refget sequence-collection level-0 digest of an assembly FASTA',
    'version': 'Assembly version (distinct sequence collection) a FASTA file holds',
    'attributedTo': 'Assembly version a derived file was made from, inferred from its content',
    'attributionStatus': 'Strength of that inference on Jeffreys scale, or why it failed',
    'files': 'Files that hold the sequences of an assembly version',
    'derivedFrom': 'Parent version in the inferred or recorded lineage',
}


def ro_crate(scan_result, graph, attributions, *, name='Genome assembly project', project=None,
             license=None, outputs=()) -> dict:
    """Detached RO-Crate 1.2 metadata document for the project (Process Run Crate for the audit itself).

    The metadata file is written beside the audit, not into the project, so the
    crate is detached: the root data entity and every file are absolute file URIs.
    Assembly versions are contextual entities. No licence is asserted unless one
    is given. The audit run is a CreateAction whose instrument is AssemblyTrace,
    whose objects are the project files and whose results are the outputs.
    """
    from . import __version__
    att = {r['relpath']: r['attribution'] for r in attributions}
    versions = graph['versions']
    root_dir = Path(project or scan_result.get('project') or '.').resolve()
    uri = lambda rel: (root_dir / rel).as_uri()
    files = []
    for a in scan_result['artefacts']:
        if a['kind'] == 'other':
            continue
        enc = ['application/octet-stream' if a['kind'] in BINARY else 'text/plain']
        if a['kind'] in EDAM:
            enc.append({'@id': f'http://edamontology.org/{EDAM[a["kind"]]}'})
        f = {'@id': uri(a['relpath']), '@type': 'File', 'name': a['relpath'],
             'contentSize': str(a.get('size') or 0), 'encodingFormat': enc if len(enc) > 1 else enc[0],
             'sha256': a.get('sha256'), 'assemblytrace:kind': a['kind']}
        if a['kind'] == 'assembly':
            f['assemblytrace:seqcolDigest'] = a.get('seqcol_digest')
            vid = next((v['id'] for v in versions if v['digest'] == a.get('seqcol_digest')), None)
            if vid:
                f['assemblytrace:version'] = {'@id': '#' + vid}
        elif a['relpath'] in att and isinstance(att[a['relpath']].get('best'), str):
            f['assemblytrace:attributedTo'] = {'@id': '#' + att[a['relpath']]['best']}
            f['assemblytrace:attributionStatus'] = att[a['relpath']]['status']
        files.append({k: v for k, v in f.items() if v is not None})
    vnodes = []
    for v in versions:
        node = {'@id': '#' + v['id'], '@type': 'assemblytrace:AssemblyVersion', 'name': v['id'],
                'assemblytrace:seqcolDigest': v['digest'], 'assemblytrace:files': [{'@id': uri(f)} for f in v['files']]}
        if v.get('parent'):
            node['assemblytrace:derivedFrom'] = {'@id': '#' + v['parent']}
        vnodes.append(node)
    lic = {'@id': license, '@type': 'CreativeWork', 'name': license} if license else \
        {'@id': '#license-not-specified', '@type': 'CreativeWork', 'name': 'Licence not specified',
         'description': 'No licence was given when this crate was written; ask the owner of the data.'}
    root = {'@id': root_dir.as_uri() + '/', '@type': 'Dataset', 'name': name, 'datePublished': _now(),
            'description': 'Assembly versions, their derived artefacts and evidence-based attribution, recorded by AssemblyTrace.',
            'hasPart': [{'@id': f['@id']} for f in files], 'license': {'@id': lic['@id']},
            'mentions': [{'@id': '#audit'}]}
    tool = {'@id': 'https://github.com/maciejkochanowski/AssemblyTrace', '@type': 'SoftwareApplication',
            'name': 'AssemblyTrace', 'version': __version__}
    action = {'@id': '#audit', '@type': 'CreateAction', 'name': 'AssemblyTrace audit of the project',
              'instrument': {'@id': tool['@id']}, 'endTime': _now(),
              'object': [{'@id': f['@id']} for f in files],
              'result': [{'@id': Path(o).resolve().as_uri()} for o in outputs]}
    results = [{'@id': Path(o).resolve().as_uri(), '@type': 'File', 'name': Path(o).name} for o in outputs]
    meta = {'@id': CRATE_NAME, '@type': 'CreativeWork', 'about': {'@id': root['@id']},
            'conformsTo': [{'@id': 'https://w3id.org/ro/crate/1.2'}, {'@id': 'https://w3id.org/ro/wfrun/process/0.5'}]}
    terms = [{'@id': f'assemblytrace:{t}', '@type': 'rdf:Property', 'rdfs:label': t, 'rdfs:comment': c}
             for t, c in TERMS.items()]
    terms.append({'@id': 'assemblytrace:AssemblyVersion', '@type': 'rdfs:Class', 'rdfs:label': 'AssemblyVersion',
                  'rdfs:comment': 'One distinct sequence collection among the assembly FASTA files of a project'})
    context = ['https://w3id.org/ro/crate/1.2/context',
               {'assemblytrace': 'https://github.com/maciejkochanowski/AssemblyTrace/terms#',
                'sha256': 'http://schema.org/sha256'}]
    return {'@context': context, '@graph': [meta, root, lic, tool, action] + files + results + vnodes + terms}


def lockfile(scan_result, graph, attributions) -> dict:
    att = {r['relpath']: r['attribution'] for r in attributions}
    entries = []
    for a in sorted(scan_result['artefacts'], key=lambda x: x['relpath']):
        if a['kind'] == 'other':
            continue
        e = {'path': a['relpath'], 'kind': a['kind'], 'size': a.get('size'), 'sha256': a.get('sha256')}
        if a['kind'] == 'assembly':
            e['seqcol_digest'] = a.get('seqcol_digest')
            e['version'] = next((v['id'] for v in graph['versions'] if v['digest'] == a.get('seqcol_digest')), None)
        elif a['relpath'] in att:
            e['attributed_to'] = att[a['relpath']].get('best')
            e['attribution_status'] = att[a['relpath']].get('status')
        entries.append(e)
    return {'schema': LOCK_SCHEMA, 'created_utc': _now(),
            'versions': [{'id': v['id'], 'seqcol_digest': v['digest'], 'files': v['files'], 'parent': v.get('parent')}
                         for v in graph['versions']],
            'artefacts': entries}


def verify_lock(project, lock) -> dict:
    """Recompute every pinned file; report missing and changed files, new files and new assembly versions.

    A new assembly version (a FASTA whose seqcol digest no pinned version has)
    fails the check, as does any missing, changed, malformed or unreadable pinned
    file. Missing digests produce a partial check, never a pass. Other new files
    are listed for review; coverage refers to the pinned entries only.
    """
    from .scan import walk, classify
    project = Path(project)
    report = {'checked': 0, 'ok': 0, 'missing': [], 'changed': [], 'unverifiable': [], 'new_files': [], 'new_versions': []}
    pinned = {e['path'] for e in lock['artefacts']}
    known = {v['seqcol_digest'] for v in lock.get('versions', [])}
    files, _ = walk(project)
    for p in files:
        rel = str(p.relative_to(project)).replace('\\', '/')
        if rel in pinned or rel.endswith('assemblytrace.lock.json'):
            continue
        try:
            kind = classify(p, p.relative_to(project).parts)
        except (OSError, ValueError):
            kind = 'other'
        if kind == 'other':
            continue
        report['new_files'].append(rel)
        if kind == 'assembly':
            try:
                d = seqcol.level0(seqcol.level2(p))
            except ValueError:
                continue
            if d not in known:
                report['new_versions'].append({'path': rel, 'seqcol_digest': d})
    for e in lock['artefacts']:
        p = project / e['path']
        report['checked'] += 1
        if not p.is_file():
            report['missing'].append(e['path']); continue
        try:
            if e['kind'] == 'assembly' and e.get('seqcol_digest'):
                digest = seqcol.level0(seqcol.level2(p))
                if digest != e['seqcol_digest']:
                    report['changed'].append({'path': e['path'], 'expected': e['seqcol_digest'], 'observed': digest, 'what': 'seqcol'})
                    continue
            elif e.get('sha256'):
                digest = _sha256(p)
                if digest != e['sha256']:
                    report['changed'].append({'path': e['path'], 'expected': e['sha256'], 'observed': digest, 'what': 'sha256'})
                    continue
            else:
                if p.stat().st_size != e.get('size'):
                    report['changed'].append({'path': e['path'], 'what': 'size'}); continue
                report['unverifiable'].append({'path': e['path'], 'reason': 'no_digest_pinned'}); continue
        except (ValueError, OSError, EOFError) as exc:
            report['unverifiable'].append({'path': e['path'], 'reason': str(exc), 'error': True})
            continue
        report['ok'] += 1
    failures = report['missing'] or report['changed'] or report['new_versions'] or any(
        item.get('error') for item in report['unverifiable'])
    report['status'] = 'fail' if failures else ('partial' if report['unverifiable'] else 'pass')
    report['coverage'] = {'required': report['checked'], 'verified': report['ok'],
                          'fraction': report['ok'] / report['checked'] if report['checked'] else None}
    return report
