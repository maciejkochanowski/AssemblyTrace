"""Conservative release audit: compatibility is never provenance."""
import csv
import html
import hashlib
import re
import json
import io
import os
import shutil
import tempfile
import uuid
from datetime import datetime, timezone
from pathlib import Path
from .core import _contigs, _sha256
from .annotation import audit_annotation
from .provenance import resolve_manifest


def discover_project(project_dir, *, assembly=None, max_files=5000):
    """Conservative file discovery: ambiguity is an error, never a guess."""
    root=Path(project_dir).resolve(strict=True)
    if not root.is_dir():raise ValueError(f'Not a project directory: {root}')
    files=[]
    for p in root.rglob('*'):
        if p.is_symlink() or not p.is_file() or any(x.startswith('.') for x in p.relative_to(root).parts):
            continue
        files.append(p)
        if len(files)>max_files:raise ValueError('Too many files for automatic discovery; provide explicit paths')
    def pick(kind,predicate):
        choices=[p for p in files if predicate(p.name.lower())]
        if len(choices)>1:
            raise ValueError(f'Ambiguous {kind}: '+', '.join(str(x) for x in choices[:10]))
        return str(choices[0]) if choices else None
    is_assembly=lambda n:n.endswith(('.fasta','.fa','.fasta.gz','.fa.gz','.fasta.txt')) and not any(x in n for x in ('protein','cds','transcript'))
    result={
        'assembly':str(Path(assembly).resolve()) if assembly is not None else pick('assembly',is_assembly),
        'gff':pick('GFF3',lambda n:n.endswith(('.gff3','.gff3.gz','.gff'))),
        'faa':pick('FAA',lambda n:n.endswith(('.faa','.faa.gz'))),
        'quast':pick('QUAST',lambda n:'quast' in n and n.endswith(('.tsv','.txt')) and 'report' in n),
        'busco':pick('BUSCO',lambda n:('busco' in n or 'short_summary' in n) and n.endswith(('.json','.txt'))),
        'checksums':pick('checksums',lambda n:n in ('md5sums.txt','checksums.md5')),
    }
    if not result['assembly']:
        raise ValueError('No unambiguous assembly FASTA found; provide --assembly')
    return result


def _assembly_stats(path):
    names=set(); lengths=[]; issues=[]
    for header,seq in _contigs(path):
        name=header.split()[0]
        if name in names:
            issues.append({'severity':'error','code':'DUPLICATE_FASTA_ID','detail':name})
        names.add(name)
        lengths.append(len(seq))
    if not lengths: raise ValueError('Empty assembly FASTA')
    ordered=sorted(lengths,reverse=True);total=sum(ordered);cumulative=0;n50=0
    for n in ordered:
        cumulative+=n
        if cumulative*2>=total:
            n50=n;break
    return {'contigs':len(lengths),'total_bp':total,'n50':n50,'sha256':_sha256(path)},issues


def verify_checksums(manifest):
    """Verify GNU md5sum-style inventory; reject traversal and duplicates."""
    root=Path(manifest).resolve().parent
    entries=[];seen=set()
    with Path(manifest).open(encoding='utf-8') as fh:
        for line_no,line in enumerate(fh,1):
            s=line.rstrip('\n')
            if not s or s.startswith('#'):continue
            m=re.fullmatch(r'([a-fA-F0-9]{32}) [ *](.+)',s)
            if not m:raise ValueError(f'Invalid MD5SUMS line {line_no}')
            digest,filename=m.groups()
            if filename in seen:raise ValueError(f'Duplicate checksum entry: {filename}')
            seen.add(filename)
            path=(root/filename).resolve()
            if not path.is_relative_to(root):raise ValueError(f'Checksum path escapes deposit: {filename}')
            if not path.is_file():
                entries.append({'file':filename,'status':'missing'});continue
            h=hashlib.md5()
            with path.open('rb') as f:
                for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
            entries.append({'file':filename,'status':'verified' if h.hexdigest()==digest.lower() else 'mismatch'})
    return {'entries':entries,'empty':not bool(entries),'verified':sum(x['status']=='verified' for x in entries),
            'missing':sum(x['status']=='missing' for x in entries),
            'mismatched':sum(x['status']=='mismatch' for x in entries),
            'limitations':'MD5 checks file integrity against a supplied manifest, not origin authenticity.'}


def _metric_result(checked, skipped, *, parsed=True):
    mismatches=[x for x in checked if x['reported'] != x['calculated']]
    return {'evidence':'conflict' if mismatches else ('compatible_only' if checked else 'unknown'),
            'parsed':parsed, 'checked_metrics':checked,'skipped_metrics':skipped,
            'mismatches':mismatches, 'reason':None if checked else 'no_comparable_assembly_metrics',
            'limitations':'Matching assembly metrics establish compatibility, not historical input binding.'}


def _quast_check(report,stats):
    rows=[]
    with Path(report).open(encoding='utf-8') as fh:
        for line in fh:
            columns=line.rstrip('\r\n').split('\t')
            if len(columns)>1:rows.append((columns[0].strip(), [x.strip() for x in columns[1:]]))
    fields={'# contigs (>= 0 bp)':'contigs','Total length (>= 0 bp)':'total_bp'}
    labels=[label for label,_ in rows]
    if '# contigs' not in labels and '# contigs (>= 0 bp)' not in labels:
        fields.update({'Number of contigs':'contigs','Total length':'total_bp','N50':'n50'})
    checked=[];skipped=[]
    counts={label:labels.count(label) for label in labels}
    multiple=any(len(values)!=1 for _,values in rows)
    for label,values in rows:
        if label == 'Assembly':continue
        reason=None
        if multiple:reason='multiple_assembly_columns'
        elif counts[label]>1:reason='duplicate_metric'
        elif label not in fields:reason='filtered_threshold_unknown' if label in ('# contigs','Total length','N50') else 'unsupported_metric'
        elif not re.fullmatch(r'[0-9]+',values[0].replace(',','')):reason='invalid_integer'
        if reason:
            skipped.append({'metric':label,'reason':reason});continue
        field=fields[label]
        checked.append({'field':field,'metric':label,'reported':int(values[0].replace(',','')),'calculated':stats[field]})
    for label in fields:
        if label not in labels:skipped.append({'metric':label,'reason':'not_reported'})
    return _metric_result(checked,skipped,parsed=bool(rows))


def _busco_check(path,stats):
    p=Path(path)
    # BUSCO's 'Number of contigs' splits scaffolds at runs of >=10 Ns (bbtools stats.sh), so the
    # FASTA record count is 'Number of scaffolds'; 'Total length' includes Ns.
    fields={'Number of scaffolds':'contigs','Total length':'total_bp'}
    rows=[];skipped=[]
    if p.suffix.lower()=='.json':
        try:
            data=json.loads(p.read_text(encoding='utf-8'))
            if not isinstance(data,dict):raise ValueError('BUSCO JSON must be an object')
            for key in ('results','metrics','assembly_stats','assembly_statistics'):
                if key in data and not isinstance(data[key],dict):raise ValueError(f'BUSCO {key} must be an object')
            # Explicit supported summaries only; never infer statistics from arbitrary nested keys.
            sections=[data[key] for key in ('results','metrics','assembly_stats','assembly_statistics') if key in data]
            for section in sections:
                rows.extend(section.items())
            parsed=True
        except (ValueError,UnicodeError) as e:
            result=_metric_result([],[],parsed=False)
            result.update(evidence='conflict',reason=f'invalid_busco_json: {e}')
            return result
    else:
        with p.open(encoding='utf-8') as fh:
            for line in fh:
                columns=line.strip().split('\t')
                if len(columns)>=2:rows.append((columns[1].strip(),columns[0].strip()))
        parsed=bool(rows)
    checked=[];counts={label:sum(x[0]==label for x in rows) for label,_ in rows}
    for label,value in rows:
        reason=None
        if counts[label]>1:reason='duplicate_metric'
        elif label=='Number of contigs':reason='contigs_split_at_gap_runs'
        elif label not in fields:reason='rounded_or_filtered_metric' if 'N50' in label else 'unsupported_metric'
        elif isinstance(value,bool) or not isinstance(value,(int,str)) or not re.fullmatch(r'[0-9]+',str(value).replace(',','')):reason='invalid_integer'
        if reason:
            skipped.append({'metric':label,'reason':reason});continue
        field=fields[label]
        checked.append({'field':field,'metric':label,'reported':int(str(value).replace(',','')),'calculated':stats[field]})
    for label in fields:
        if not any(x[0]==label for x in rows):skipped.append({'metric':label,'reason':'not_reported'})
    return _metric_result(checked,skipped,parsed=parsed)


def _inventory_inputs(assembly, *, gff=None,faa=None,cds=None,quast=None,busco=None,manifest=None,checksums=None,expected=()):
    paths=[Path(x).absolute() for x in (assembly,gff,faa,cds,quast,busco,manifest,checksums,*expected) if x is not None]
    blockers=[]
    if manifest is not None and Path(manifest).is_file():
        try:
            data=json.loads(Path(manifest).read_text(encoding='utf-8'))
            def visit(value):
                if isinstance(value,dict):
                    for key,item in value.items():
                        if key=='path' and isinstance(item,str) and item:
                            paths.append(Path(item).absolute())
                        else:visit(item)
                elif isinstance(value,list):
                    for item in value:visit(item)
            visit(data)
        except (ValueError,OSError,UnicodeError) as e:
            blockers.append(f'Cannot safely inventory provenance input paths: {e}')
    if checksums is not None and Path(checksums).is_file():
        root=Path(checksums).resolve().parent
        try:
            # Scan every line independently; audit parser failure must never truncate inventory.
            for line_no,line in enumerate(Path(checksums).read_text(encoding='utf-8').splitlines(),1):
                if not line or line.startswith('#'):continue
                match=re.fullmatch(r'[a-fA-F0-9]{32} [ *](.+)',line)
                if match:paths.append((root/match.group(1)).absolute())
                else:blockers.append(f'Cannot safely inventory malformed checksum input line {line_no}')
        except (OSError,UnicodeError) as e:
            blockers.append(f'Cannot safely inventory checksum input paths: {e}')
    return list(dict.fromkeys(paths)),blockers


def collect_release_inputs(assembly=None, **kwargs):
    """Collect explicit and indirect input paths before any report write.

    Invalid structure with readable path fields is recoverable. Unreadable inventory
    syntax blocks writing because the complete set of nominated inputs is unknown.
    """
    paths,blockers=_inventory_inputs(assembly,**kwargs)
    if blockers:raise ValueError('; '.join(blockers))
    return paths


def audit_release(assembly,*,gff=None,faa=None,cds=None,quast=None,busco=None,manifest=None,checksums=None,expected=()):
    expected=tuple(expected)
    input_paths,safety_errors=_inventory_inputs(assembly,gff=gff,faa=faa,cds=cds,quast=quast,busco=busco,manifest=manifest,checksums=checksums,expected=expected)
    assembly=Path(assembly)
    if not assembly.is_file():raise FileNotFoundError(f'Assembly not found: {assembly}')
    stats,issues=_assembly_stats(assembly)
    result={'schema':'assemblytrace.release.v1','run_id':str(uuid.uuid4()),
            'created_utc':datetime.now(timezone.utc).isoformat(),
            'input_paths':[str(x) for x in input_paths],'output_safety_errors':safety_errors,'assembly':str(assembly),
            'assembly_stats':stats,'issues':issues,
            'provenance':{'status':'unknown','reason':'manifest_not_provided'},
            'annotation':{'status':'not_evaluated'},
            'quast':{'evidence':'unknown','reason':'report_not_provided'},
            'busco':{'evidence':'unknown','reason':'report_not_provided'},
            'checksums':{'status':'not_evaluated'},
            'limitations':'Local consistency is not proof of biological correctness or NCBI submission compliance.'}
    component_paths={'assembly':assembly,'annotation':gff,'gff':gff,'faa':faa,'cds':cds,'quast':quast,'busco':busco,'provenance':manifest,'checksums':checksums}
    components={label:{'requested':path is not None,'present':bool(path is not None and Path(path).is_file()),
                       'parsed':False,'evaluated':False,'checks':[],
                       'reason':'not_requested' if path is None else ('not_evaluated' if Path(path).is_file() else 'file_missing')}
                for label,path in component_paths.items()}
    components['assembly'].update(parsed=True,evaluated=True,checks=['fasta_syntax','unique_identifiers','raw_assembly_statistics'],reason=None)
    result['components']=components
    components['annotation']['requested']=any(x is not None for x in (gff,faa,cds))
    if gff is None and (faa is not None or cds is not None):
        components['annotation']['reason']='gff_required_for_annotation_crosswalk'
        for label in ('faa','cds'):
            if components[label]['present']:components[label]['reason']='gff_required_for_annotation_crosswalk'
    for x in expected:
        if not Path(x).is_file():issues.append({'severity':'error','code':'EXPECTED_FILE_MISSING','detail':str(x)})
    for label,path in (('gff',gff),('faa',faa),('cds',cds),('quast',quast),('busco',busco),('manifest',manifest),('checksums',checksums)):
        if path is not None and not Path(path).is_file():
            issues.append({'severity':'error','code':'REQUESTED_FILE_MISSING','detail':f'{label}: {path}'})
    if gff and Path(gff).is_file():
        try:
            result['annotation']=audit_annotation(assembly,gff,faa=faa if faa and Path(faa).is_file() else None,
                                                  cds=cds if cds and Path(cds).is_file() else None)
            has_features=bool(result['annotation'].get('features',0))
            for label in ('annotation','gff'):
                components[label].update(parsed=True,evaluated=has_features,
                                         checks=['gff_integrity','assembly_coordinates'] if has_features else [],
                                         reason=None if has_features else 'no_annotation_features')
            if not has_features:
                issues.append({'severity':'warning','code':'ANNOTATION_NOT_EVALUATED',
                               'detail':'GFF contains no features; annotation relationships and coordinates were not evaluated'})
            for label,key in (('faa','proteins'),('cds','cds_sequences')):
                if components[label]['present']:
                    check=result['annotation'].get(key,{})
                    evaluated=bool(check.get('matched',0) or check.get('mismatched',0))
                    components[label].update(parsed=True,evaluated=evaluated,checks=[key] if evaluated else [],reason=None if evaluated else 'no_comparable_annotation_sequences')
            issues.extend(result['annotation']['issues'])
            protein_check=result['annotation'].get('proteins',{})
            if faa is not None and protein_check.get('not_evaluable',0):
                issues.append({'severity':'warning','code':'PROTEIN_CONCORDANCE_PARTIAL',
                               'detail':{'not_evaluable':protein_check['not_evaluable'],
                                         'reasons':protein_check.get('not_evaluable_reasons',{})}})
        except (ValueError,OSError,EOFError,UnicodeError) as e:
            components['annotation']['reason']='annotation_parse_failed'
            components['gff']['reason']='annotation_parse_failed'
            issues.append({'severity':'error','code':'ANNOTATION_PARSE_FAILED','detail':str(e)})
    elif faa and Path(faa).is_file():
        issues.append({'severity':'warning','code':'FAA_WITHOUT_GFF','detail':'Cannot link proteins to assembly without annotation crosswalk'})
    if quast and Path(quast).is_file():
        try:
            result['quast']=_quast_check(quast,stats)
            if result['quast']['mismatches']:
                issues.append({'severity':'error','code':'QUAST_METRICS_CONFLICT','detail':result['quast']['mismatches']})
        except (OSError,UnicodeError) as e:
            issues.append({'severity':'error','code':'QUAST_READ_FAILED','detail':str(e)})
    if busco and Path(busco).is_file():
        try:
            result['busco']=_busco_check(busco,stats)
        except (OSError,UnicodeError) as e:
            result['busco']={'evidence':'conflict','parsed':False,'reason':str(e),'checked_metrics':[],'skipped_metrics':[],'mismatches':[]}
        if result['busco']['evidence']=='conflict':
            issues.append({'severity':'error','code':'BUSCO_METRICS_OR_REPORT_CONFLICT',
                           'detail':result['busco'].get('mismatches') or result['busco'].get('reason')})
    if checksums and Path(checksums).is_file():
        try:
            check=verify_checksums(checksums)
            result['checksums']=check
            components['checksums'].update(parsed=True,evaluated=bool(check['entries']),checks=['md5_integrity'] if check['entries'] else [],reason=None if check['entries'] else 'empty_inventory')
            if check['empty']:
                issues.append({'severity':'warning','code':'EMPTY_CHECKSUM_MANIFEST','detail':'Checksum manifest contains no file entries'})
            for item in check['entries']:
                if item['status']!='verified':
                    issues.append({'severity':'error','code':'CHECKSUM_'+item['status'].upper(),'detail':item['file']})
        except (ValueError,OSError) as e:
            components['checksums']['reason']=f'invalid_checksums: {e}'
            issues.append({'severity':'error','code':'CHECKSUM_MANIFEST_INVALID','detail':str(e)})
    if manifest and Path(manifest).is_file():
        try:
            proof=resolve_manifest(manifest,assembly)
            result['provenance']={'status':proof['assembly']['status'],**proof}
            components['provenance'].update(parsed=True,evaluated=True,checks=['assembly_sha256','artifact_sha256'],reason=None)
            if proof['assembly']['status']=='conflict':issues.append({'severity':'error','code':'PROVENANCE_ASSEMBLY_CONFLICT'})
            for item in proof['artifacts']:
                if item['status']=='conflict':issues.append({'severity':'error','code':'PROVENANCE_ARTIFACT_CONFLICT','detail':item['path']})
                elif item['status']=='unknown':issues.append({'severity':'warning','code':'PROVENANCE_ARTIFACT_MISSING','detail':item['path']})
        except (ValueError,OSError,KeyError,TypeError,UnicodeError) as e:
            components['provenance']['reason']=f'invalid_manifest: {e}'
            issues.append({'severity':'error','code':'PROVENANCE_INVALID','detail':str(e)})
    for label in ('quast','busco'):
        qc=result[label]
        checked=qc.get('checked_metrics',[])
        if components[label]['present']:
            components[label].update(parsed=qc.get('parsed',False),evaluated=bool(checked),checks=[x['field'] for x in checked],reason=None if checked else qc.get('reason','report_not_interpreted'))
            if not checked and qc.get('evidence')!='conflict':
                issues.append({'severity':'warning','code':label.upper()+'_NOT_EVALUATED','detail':components[label]['reason']})
    proof_artifacts=result['provenance'].get('artifacts',[])
    for label,path in component_paths.items():
        if label in ('provenance','checksums') or path is None:continue
        records=[result['provenance'].get('assembly',{})] if label=='assembly' else proof_artifacts
        matching=[x for x in records if x.get('path') and Path(x['path']).resolve()==Path(path).resolve()]
        components[label]['manifest_coverage']={'status':matching[0]['status'] if matching else ('not_listed' if components['provenance']['parsed'] else 'unavailable'),
                                              'reason':'matching_path_and_hash_checked' if matching else 'no_valid_matching_manifest_record'}
    # No file-hash manifest can retrospectively prove that QC consumed a given assembly.
    # A clean local consistency check is useful but cannot be promoted to verified provenance.
    unproven = (result['provenance'].get('relationship') != 'verified_input_binding')
    if unproven:
        issues.append({'severity':'warning','code':'PROVENANCE_NOT_AUTHENTICATED',
                       'detail':'No authenticated binding of QC/annotation outputs to this exact assembly; matching metrics alone are insufficient'})
    result['status']='fail' if any(x['severity']=='error' for x in issues) else ('review' if issues or unproven else 'pass_with_scope_limits')
    actions=[]
    if result['provenance'].get('relationship') != 'verified_input_binding':
        actions.append('AssemblyTrace cannot authenticate that a QC command consumed the nominated assembly. Supply a manifest to check listed file hashes; captured execution and retrospective snapshots retain this limitation.')
    if result['annotation'].get('status')=='not_evaluated' and gff is None:
        actions.append('Supply --gff (and optionally --faa/--cds) to validate annotation integrity if annotations are part of the release.')
    if result['busco']['evidence']=='unknown' and busco is None:
        actions.append('Supply --busco if BUSCO results are reported in the publication or repository.')
    if result['quast']['evidence']=='unknown' and quast is None:
        actions.append('Supply --quast if QUAST metrics are part of the release.')
    if result['checksums'].get('status')=='not_evaluated':
        actions.append('Provide --checksums with a nonempty inventory to verify deposited files.')
    advice={'DUPLICATE_FASTA_ID':'Rename or remove duplicate FASTA identifiers and regenerate dependent annotations.',
            'QUAST_METRICS_CONFLICT':'Confirm QUAST filtering thresholds and select the report generated for this FASTA.',
            'BUSCO_METRICS_OR_REPORT_CONFLICT':'Locate the correct BUSCO report or regenerate BUSCO from the intended assembly.',
            'PROVENANCE_ASSEMBLY_CONFLICT':'The FASTA differs from the manifest; select the correct version or regenerate the manifest.',
            'PROVENANCE_ARTIFACT_CONFLICT':'The output differs from its recorded checksum; regenerate or re-attest it.',
            'PROVENANCE_ARTIFACT_MISSING':'Restore the listed artifact or create a new complete manifest.',
            'EMPTY_CHECKSUM_MANIFEST':'Populate MD5SUMS.txt with actual files before considering checksum validation complete.',
            'ANNOTATION_PARSE_FAILED':'Repair the GFF3/FASTA input or supply the correct annotation files.',
            'PROTEIN_CONCORDANCE_PARTIAL':'Review explicitly unevaluable CDS/FAA mappings, special translation cases and missing proteins; do not interpret as sequence agreement.'}
    for issue in issues:
        action=advice.get(issue['code'])
        if action and action not in actions:actions.append(action)
    result['next_actions']=actions
    result['local_consistency_status'] = ('fail' if any(x['severity']=='error' for x in issues) else 'pass')
    result['evaluated_components'] = {label:components[label]['evaluated'] for label in ('assembly','annotation','quast','busco','provenance','checksums')}
    result['issue_counts']={s:sum(x['severity']==s for x in issues) for s in ('error','warning','info')}
    return result


def write_reports(result,out_dir):
    """Stage a coherent bundle, then publish with rollback on ordinary I/O errors.

    Multi-file replacement is not crash-atomic: a power loss or concurrent reader
    can observe a partial generation. Run IDs identify such mixtures. Rollback is
    best effort if the filesystem also rejects restoration writes.
    """
    from .io_safety import validate_output_paths
    out=Path(out_dir)
    outputs=[out/name for name in ('audit.json','issues.tsv','report.html')]
    if result.get('output_safety_errors'):
        raise ValueError('Cannot safely write reports with unknown input inventory: '+ '; '.join(result['output_safety_errors']))
    inputs=[Path(x) for x in result.get('input_paths',[])]+[Path(result['assembly'])] if result.get('assembly') else [Path(x) for x in result.get('input_paths',[])]
    validate_output_paths(inputs,outputs)
    # Render every format before touching any destination.
    result=dict(result)
    result.setdefault('run_id',str(uuid.uuid4()))
    result.setdefault('created_utc',datetime.now(timezone.utc).isoformat())
    identity=[result['run_id'],result['created_utc']]
    stream=io.StringIO(newline='')
    writer=csv.writer(stream,delimiter='\t')
    writer.writerow(['run_id','created_utc','severity','code','detail'])
    for item in result.get('issues',[]):
        writer.writerow(identity+[item.get('severity',''),item.get('code',''),str(item.get('detail',''))])
    if not result.get('issues'):
        writer.writerow(identity+['','',''])
    rows=''.join('<tr><td>'+html.escape(str(i.get('severity','')))+'</td><td>'+html.escape(str(i.get('code','')))+'</td><td>'+html.escape(str(i.get('detail','')))+'</td></tr>' for i in result.get('issues',[]))
    summary=html.escape(json.dumps({k:v for k,v in result.items() if k!='issues'},indent=2,ensure_ascii=False))
    actions_html='<h2>Recommended next actions</h2><ol>'+''.join('<li>'+html.escape(a)+'</li>' for a in result.get('next_actions',[]))+'</ol>'
    document='<!doctype html><html lang="en"><meta charset="utf-8"><title>AssemblyTrace audit</title><style>body{font:16px system-ui;max-width:1000px;margin:3rem auto;padding:0 1rem}table{border-collapse:collapse;width:100%}td,th{padding:.5rem;border:1px solid #aaa}pre{white-space:pre-wrap;overflow-wrap:anywhere}</style><h1>AssemblyTrace release audit</h1><p>Status: <strong>'+html.escape(str(result.get('status','unknown')))+'</strong></p><table><thead><tr><th>Severity</th><th>Code</th><th>Detail</th></tr></thead><tbody>'+rows+'</tbody></table>'+actions_html+'<h2>Evidence and summary</h2><pre>'+summary+'</pre></html>'
    contents=[json.dumps(result,indent=2,ensure_ascii=False)+'\n',stream.getvalue(),document]
    out.mkdir(parents=True,exist_ok=True)
    stage=Path(tempfile.mkdtemp(prefix='.assemblytrace-',dir=out))
    preserve_recovery=False
    try:
        backups={};published=[]
        for index,(dest,text) in enumerate(zip(outputs,contents)):
            staged=stage/f'new-{index}'
            with staged.open('w',encoding='utf-8',newline='') as handle:
                handle.write(text);handle.flush();os.fsync(handle.fileno())
            if dest.exists() or dest.is_symlink():
                backup=stage/f'old-{index}'
                shutil.copy2(dest,backup,follow_symlinks=False)
                backups[dest]=backup
        validate_output_paths(inputs,outputs)
        try:
            for index,dest in enumerate(outputs):
                os.replace(stage/f'new-{index}',dest)
                published.append(dest)
        except OSError as error:
            restoration_errors=[]
            for dest in reversed(published):
                try:
                    if dest in backups:os.replace(backups[dest],dest)
                    else:dest.unlink(missing_ok=True)
                except OSError as restore_error:restoration_errors.append(str(restore_error))
            if restoration_errors:
                preserve_recovery=True
                raise OSError(f'Report publication failed ({error}); rollback also failed: '
                              + '; '.join(restoration_errors)
                              + f'. Recovery files retained in {stage}') from error
            raise
    finally:
        if not preserve_recovery:
            shutil.rmtree(stage,ignore_errors=True)
    return [str(x) for x in outputs]
