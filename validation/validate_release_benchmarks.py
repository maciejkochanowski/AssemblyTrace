"""Fresh, fail-closed public sequence-comparison and annotation benchmarks.

Usage: python validation/validate_release_benchmarks.py --inputs inputs.json --out NEW_DIR
The JSON accepts whole_genome:{data_dir,expected_manifest}, ecoli:{cache}, and
optional files:[{path,sha256}]. Paths resolve relative to the input manifest.
No Git checkout is required; subprocesses use this installed interpreter.
Historical results are never read as fresh execution results.
"""
from __future__ import annotations
import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import shutil
import traceback
from Bio import SeqIO

SCRIPT_ROOT=Path(__file__).resolve().parent
# Independently enumerate the designed controls, never infer this from output size.
EXPECTED_ANNOTATION_CODES = {'baseline':None, 'gene_cds_id_collision':'DUPLICATE_FEATURE_ID',
    'out_of_bounds':'INVALID_COORDINATES', 'missing_parent':'MISSING_PARENT',
    'partial_flag':None, 'partial_range':None, 'protein_mismatch':'PROTEIN_SEQUENCE_MISMATCH'}
EXPECTED_RELEASE = {'consistent_snapshot':('review',None), 'missing_manifest':('review',None),
    'stale_quast':('fail','QUAST_METRICS_CONFLICT'),
    'same_length_modified_genome':('fail','PROVENANCE_ASSEMBLY_CONFLICT'),
    'missing_faa':('fail','REQUESTED_FILE_MISSING'),
    'partial_without_binding':('review','PROTEIN_CONCORDANCE_PARTIAL')}


def installed_metadata(python):
    code = '''import assemblytrace, hashlib, json, pathlib, platform, sys
from importlib.metadata import version
root=pathlib.Path(assemblytrace.__file__).resolve().parent
print(json.dumps(dict(python=sys.version, executable=sys.executable,
    assemblytrace_version=version('assemblytrace'),biopython_version=version('biopython'),
    platform=platform.platform(),code_hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in root.glob('*.py')})))'''
    return json.loads(subprocess.check_output([python,'-c',code],text=True))


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as fh:
        for block in iter(lambda:fh.read(1024*1024),b''): h.update(block)
    return h.hexdigest()


def fresh_output(path):
    path=Path(path)
    path.mkdir(parents=True,exist_ok=False)
    return path


def check_record(case_id,unit,denominator,expected,observed):
    return {'case_id':case_id,'unit':unit,'denominator':denominator,
            'expected':expected,'observed':observed,'status':'PASS' if observed==expected else 'FAIL'}


def resolve(path,base):
    path=Path(path)
    return path.resolve() if path.is_absolute() else (base/path).resolve()


def verify_inputs(files,base):
    result=[]
    for entry in files:
        path=resolve(entry['path'],base); actual=digest(path)
        if actual!=entry['sha256']: raise ValueError(f'SHA256 mismatch: {path}: {actual} != {entry["sha256"]}')
        result.append({'path':str(path),'sha256':actual})
    return result


def invoke(command,out,name):
    with (out/(name+'.log')).open('w') as log:
        log.write(json.dumps({'command':command})+'\n');log.flush()
        result=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=False)
    if result.returncode: raise RuntimeError(f'{name} exited {result.returncode}; inspect {name}.log')


def compare_variants(independent,observed):
    expected=Counter((f'{e["sample"]}__{e["contig"]}',e['type'],e['old_pos0']+(e['type']!='INS'),e['ref'],e['alt']) for e in independent)
    actual=Counter((e['contig'],e['type'],e['ref_pos'],e['ref'],e['alt']) for e in observed)
    return expected==actual


def reconstruct_contigs(before,after,variants):
    old={r.id:str(r.seq).upper() for r in SeqIO.parse(before,'fasta')}
    new={r.id:str(r.seq).upper() for r in SeqIO.parse(after,'fasta')}
    if old.keys()!=new.keys(): return 0
    reconstructed=0
    for name,sequence in old.items():
        for event in sorted((v for v in variants if v['contig']==name),key=lambda v:v['ref_pos'],reverse=True):
            pos=event['ref_pos']-(event['type']!='INS')
            if sequence[pos:pos+len(event['ref'])]!=event['ref']: break
            sequence=sequence[:pos]+event['alt']+sequence[pos+len(event['ref']):]
        else:
            reconstructed+=sequence==new[name]
    return reconstructed


def run(inputs,out,python=None):
    inputs=Path(inputs).resolve(); out=fresh_output(out); base=inputs.parent
    spec=json.loads(inputs.read_text()); (out/'inputs.json').write_text(json.dumps(spec,indent=2)+'\n')
    py=python or sys.executable
    provenance=installed_metadata(py)
    provenance.update(started_utc=datetime.now(timezone.utc).isoformat(),input_manifest_sha256=digest(inputs),inputs=[],
        historical_results_reused=False,scope='Nine paired public sequence files and one full annotation dataset, with deterministic artifact controls; no polishing efficacy or population sensitivity inference.')
    provenance['code_hashes'].update({str(SCRIPT_ROOT/n):digest(SCRIPT_ROOT/n) for n in
        ('validate_release_benchmarks.py','benchmark_bouras_full.py','recovery_artifact_audit.py','validate_refseq_full_v060.py')})
    code_snapshot=out/'code_snapshot'; code_snapshot.mkdir()
    provenance['code_snapshot']={}
    for source in provenance['code_hashes']:
        source=Path(source); group='validation' if source.parent==SCRIPT_ROOT else 'assemblytrace'
        dest=code_snapshot/group/source.name; dest.parent.mkdir(exist_ok=True)
        shutil.copyfile(source,dest)
        provenance['code_snapshot'][str(source)]=str(dest.relative_to(out))
    records=[]
    try:
        provenance['inputs'].extend(verify_inputs(spec.get('files',[]),base))
        if not any(k in spec for k in ('whole_genome','ecoli')): raise ValueError('No benchmark section requested')
        if 'whole_genome' in spec:
            config=spec['whole_genome']; data=resolve(config['data_dir'],base)
            expected=resolve(config.get('expected_manifest',str(SCRIPT_ROOT/'results_v050/whole_genome_bouras_summary.json')),base)
            target=out/'whole_genome'; target.mkdir()
            invoke([py,str(SCRIPT_ROOT/'benchmark_bouras_full.py'),'--data-dir',str(data),'--expected-manifest',str(expected),'--out',str(target)],out,'whole_genome_discovery')
            result=json.loads((target/'whole_genome_bouras_recomputed.json').read_text()); provenance['inputs'].extend(result['input_hashes'])
            provenance['inputs'].append({'path':str(expected),'sha256':digest(expected),'role':'pinned-source-checksums'})
            records.append(check_record('whole_genome.independent_published_comparison','published event',32,
                {'pairs':9,'contigs':16,'ont_bases':31261168,'events':32,'changed_bases':37,'tp':32,'fn':0,'fp':0,'position_delta':0},
                {'pairs':result['genomes'],'contigs':result['contigs'],'ont_bases':result['ont_bases'],'events':result['detected_events'],'changed_bases':result['changed_bases'],'tp':result['tp'],'fn':result['fn'],'fp':result['fp'],'position_delta':result['max_abs_position_delta']}))
            for control,paf,after,expected_events in [('changed','whole_genome_alignment.paf','whole_genome_after.fa',32),('no_change','whole_genome_no_change.paf','whole_genome_before.fa',0)]:
                output=target/(control+'_cli.json'); before=target/'whole_genome_before.fa'; after=target/after
                invoke([py,'-m','assemblytrace','paf-changes',str(target/paf),'--before',str(before),'--after',str(after),'--output',str(output)],out,control+'_paf_cli')
                observed=json.loads(output.read_text()); variants=observed['variants']
                exact=compare_variants(result['independent_events'],variants) if control=='changed' else variants==[]
                records.append(check_record('whole_genome.'+control+'_paf_cli','event',expected_events,
                    {'events':expected_events,'changed_bases':37 if control=='changed' else 0,'unresolved':0,'sequence_validation':'both_fastas','exact_independent_events':True,'reconstructed_contigs':16},
                    {'events':len(variants),'changed_bases':sum(max(len(e['ref']),len(e['alt'])) for e in variants),'unresolved':len(observed['unresolved']),'sequence_validation':observed['sequence_validation'],'exact_independent_events':exact,'reconstructed_contigs':reconstruct_contigs(before,after,variants)}))
        if 'ecoli' in spec:
            cache=resolve(spec['ecoli']['cache'],base); target=out/'ecoli'; target.mkdir()
            invoke([py,str(SCRIPT_ROOT/'recovery_artifact_audit.py'),'--cache',str(cache),'--out',str(target)],out,'ecoli_controls')
            provenance['inputs'].extend({'path':str(p),'sha256':digest(p)} for p in sorted(cache.glob('GCF_000005845.2_ASM584v2_*.gz')))
            full=json.loads((target/'full_ecoli_annotation.json').read_text()); proteins=full['tool']['proteins']
            records.append(check_record('ecoli.full_annotation','CDS model group',4318,
                {'groups':4318,'matched':4294,'mismatched':0,'not_evaluable':24,'exclusions':{'missing_protein_id':18,'translation_exception_or_pseudogene':6},'errors':0},
                {'groups':full['groups'],'matched':proteins['matched'],'mismatched':proteins['mismatched'],'not_evaluable':proteins['not_evaluable'],'exclusions':full['exclusion_reasons'],'errors':full['tool']['errors']}))
            controls=json.loads((target/'refseq_corruption_controls.json').read_text())
            annotation_by_name={c['case']:c for c in controls['cases']}
            if len(controls['cases'])!=7 or set(annotation_by_name)!=set(EXPECTED_ANNOTATION_CODES):
                raise ValueError('Annotation control inventory differs from seven designed cases')
            selected=controls['selected_partial_model']
            if selected['state']!='PASS' or controls['partial_not_evaluable_delta']!=1:
                raise ValueError('Partial control must modify one independently evaluable model')
            for name,code in EXPECTED_ANNOTATION_CODES.items():
                case=annotation_by_name[name]
                expected_ne=24+(1 if name in ('partial_flag','partial_range') else 0) if name in ('baseline','partial_flag','partial_range') else None
                expected={'required_code':code,'not_evaluable':expected_ne,'no_errors':True if code is None else None}
                codes={x['code'] for x in case['result']['issues']}
                observed={'required_code':code if code in codes else None,
                    'not_evaluable':case['result']['proteins']['not_evaluable'] if expected_ne is not None else None,
                    'no_errors':case['result']['errors']==0 if code is None else None}
                records.append(check_record('ecoli.annotation.'+name,'annotation control',7,expected,observed))
            controls=json.loads((target/'artifact_audit.json').read_text())
            release_by_name={c['case']:c for c in controls['cases']}
            if len(controls['cases'])!=6 or set(release_by_name)!=set(EXPECTED_RELEASE):
                raise ValueError('Release control inventory differs from six designed cases')
            for name,(status,code) in EXPECTED_RELEASE.items():
                case=release_by_name[name]; codes={x['code'] for x in case['result']['issues']}
                records.append(check_record('ecoli.release.'+name,'release control',6,
                    {'status':status,'required_code':code},
                    {'status':case['result']['status'],'required_code':code if code in codes else None}))
    except Exception as error:
        (out/'failure.log').write_text(traceback.format_exc())
        records.append(check_record('execution','run',1,'successful execution',str(error)))
    finally:
        snapshots=out/'input_snapshot'; snapshots.mkdir()
        provenance['input_snapshot']={}
        for entry in provenance['inputs']:
            source=Path(entry['path']); name=entry['sha256'][:12]+'_'+source.name
            destination=snapshots/name
            if not destination.exists(): shutil.copyfile(source,destination)
            provenance['input_snapshot'][str(source)]=str(destination.relative_to(out))
        provenance['finished_utc']=datetime.now(timezone.utc).isoformat()
        (out/'run_manifest.json').write_text(json.dumps(provenance,indent=2)+'\n')
        for record in records:
            record.update(assemblytrace_version=provenance['assemblytrace_version'],python=py,
                          code_hashes=provenance['code_hashes'],input_hashes=provenance['inputs'])
        result={'status':'PASS' if records and all(r['status']=='PASS' for r in records) else 'FAIL','cases':records,'fresh_execution':True,'provenance':'run_manifest.json'}
        (out/'benchmark_results.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--inputs',type=Path,required=True); parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--python',help='Interpreter override; defaults to the running installed Python')
    args=parser.parse_args(); result=run(args.inputs,args.out,args.python)
    print(json.dumps({'status':result['status'],'cases':len(result['cases']),'out':str(args.out)}))
    return 0 if result['status']=='PASS' else 1

if __name__=='__main__': raise SystemExit(main())
