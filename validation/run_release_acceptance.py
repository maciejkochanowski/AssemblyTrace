"""Cumulative installed-package acceptance: --inputs JSON --out NEW --tier fast|integration|full.

Manifest: package:{wheel,sha256,version}, tests:<directory>,
benchmarks:{inputs:<JSON>}, reads:{alignments:<directory>}, yeast:{raw:<directory>},
project:{inputs:<JSON>}. Relative paths resolve against the input JSON.
The source validation scripts may live in a checkout; the tested core must be
installed in site-packages and byte-match every Python module in the wheel.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
import tempfile
import shutil
import traceback
import zipfile
import xml.etree.ElementTree as ET

try:
    from .check_environment_matrix import copy_test_bundle
except ImportError:
    from check_environment_matrix import copy_test_bundle

HERE=Path(__file__).resolve().parent

REVIEW_CASE_IDS = (
    'unicode_spaces_gzip_reverse_complement', 'legacy_positional_identity',
    'truncated_gzip_fasta', 'empty_identity_control', 'empty_changes_both_inputs',
    'invalid_fasta_control', 'single_terminal_stop_control',
    'faa_single_terminal_stop_control', 'internal_stop_control',
    'two_terminal_stop_codons', 'multiple_faa_terminal_markers',
)


def validate_review_report(path, exit_code):
    result = {'case_id': 'post_audit_review_cases', 'status': 'FAIL',
              'report': str(path), 'expected_cases': list(REVIEW_CASE_IDS)}
    try:
        report = json.loads(Path(path).read_text())
        rows = report['results']
        ids = [row['case'] for row in rows]
        ok = (exit_code == 0 and report['status'] == 'PASS'
              and report['cases'] == report['passed'] == len(REVIEW_CASE_IDS)
              and report['failed'] == 0 and len(ids) == len(REVIEW_CASE_IDS)
              and set(ids) == set(REVIEW_CASE_IDS)
              and all(row['status'] == 'PASS' for row in rows))
        result.update(status='PASS' if ok else 'FAIL', observed=report)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        result['error'] = str(exc)
    return result


def post_audit_review(python, out):
    output = out/'post_audit_review'
    execution = child([python, str(HERE/'review_practical_20261016.py'),
                       '--out', str(output)], out, 'post_audit_review_execution')
    result = validate_review_report(output/'review_results.json', execution['exit_code'])
    result['execution'] = execution
    return result


def dump(path,value): Path(path).write_text(json.dumps(value,indent=2)+'\n')
def sha256(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda:handle.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def absolute(value,base):
    path=Path(value);return path.resolve() if path.is_absolute() else (base/path).resolve()
def fresh_directory(path):
    path=Path(path).resolve();path.mkdir(parents=True,exist_ok=False);return path

def overall_status(records):
    states={r['status'] for r in records}
    return 'FAIL' if 'FAIL' in states else 'NOT_RUN' if not records or 'NOT_RUN' in states else 'PASS'


def required_inputs(spec,tier,base):
    requirements=['package.wheel','package.sha256','package.version','tests']
    if tier in ('integration','full'):requirements+=['benchmarks.inputs','reads.alignments','yeast.raw']
    if tier=='full':requirements+=['project.inputs']
    missing=[]
    for field in requirements:
        value=spec
        for part in field.split('.'):
            value=value.get(part) if isinstance(value,dict) else None
        if field=='package.wheel' and not value:value=spec.get('package',{}).get('path')
        if field=='tests' and isinstance(value,dict):value=value.get('path')
        if not value or (field not in ('package.sha256','package.version') and not absolute(value,base).exists()):missing.append(field)
    if tier in ('integration','full'):
        raw=spec.get('yeast',{}).get('raw');reads=spec.get('reads',{}).get('alignments')
        if raw:
            for suffix in ('genomic.fna.gz','genomic.gff.gz','protein.faa.gz'):
                name='GCF_000146045.2_R64_'+suffix
                if not (absolute(raw,base)/name).is_file():missing.append('yeast.raw/'+name)
        if reads:
            for sample in ('lari','jejuni'):
                names=[sample+s for s in ('.errors','_draft.fa','_reference_assemblies.fasta.gz')]
                names += [f'{sample}_{tech}.{fmt}' for tech in ('ont','illumina') for fmt in ('sam','bam','cram')]
                missing.extend('reads.alignments/'+name for name in names if not (absolute(reads,base)/name).is_file())
    return missing


def verify_wheel(package,base):
    wheel=absolute(package.get('wheel',package.get('path')),base)
    actual=sha256(wheel)
    if actual!=package['sha256']:raise ValueError(f'Wheel SHA256 mismatch: {actual} != {package["sha256"]}')
    with zipfile.ZipFile(wheel) as archive:
        modules={name:hashlib.sha256(archive.read(name)).hexdigest() for name in archive.namelist() if name.startswith('assemblytrace/') and name.endswith('.py')}
        metadata=[name for name in archive.namelist() if name.endswith('.dist-info/METADATA')]
        if len(metadata)!=1:raise ValueError('Wheel must contain exactly one METADATA')
        versions=[line[9:] for line in archive.read(metadata[0]).decode().splitlines() if line.startswith('Version: ')]
    if versions!=[package['version']] or not modules:raise ValueError('Wheel metadata version or Python module inventory differs')
    return {'path':str(wheel),'sha256':actual,'version':package['version'],'modules':modules}


def clean_environment():
    env=os.environ.copy();env.pop('PYTHONPATH',None);env['PYTHONNOUSERSITE']='1';return env


def child(command,out,name,expected_exit=0,cwd=None):
    out=Path(out).resolve();stdout=out/(name+'.stdout.log');stderr=out/(name+'.stderr.log')
    working=Path(cwd).resolve() if cwd is not None else out
    start=time.monotonic();started=datetime.now(timezone.utc).isoformat()
    with stdout.open('wb') as so,stderr.open('wb') as se:
        process=subprocess.Popen(list(map(str,command)),cwd=working,env=clean_environment(),stdout=so,stderr=se)
        if hasattr(os,'wait4'):
            _,status,usage=os.wait4(process.pid,0);process.returncode=os.waitstatus_to_exitcode(status)
            resources={'user_seconds':usage.ru_utime,'system_seconds':usage.ru_stime,
                'max_rss_kib':usage.ru_maxrss if sys.platform!='darwin' else usage.ru_maxrss/1024,
                'resource_method':'os.wait4 per child; RSS normalized to KiB'}
        else:
            process.wait();resources={'user_seconds':None,'system_seconds':None,'max_rss_kib':None,'resource_method':'unavailable on this platform'}
    result={'case_id':name,'status':'PASS' if process.returncode==expected_exit else 'FAIL','argv':list(map(str,command)),
        'cwd':str(working),'started_utc':started,'finished_utc':datetime.now(timezone.utc).isoformat(),
        'wall_seconds':time.monotonic()-start,'exit_code':process.returncode,'expected_exit_code':expected_exit,
        'stdout':str(stdout),'stderr':str(stderr),**resources}
    dump(out/(name+'.command.json'),result);return result


def distributed_tests(python,tests,out):
    # Pytest needs sibling validation helpers and example fixtures, while core
    # imports must continue resolving to the verified installed wheel.
    tests=Path(tests).resolve();out=Path(out).resolve();source=tests.parent
    bundle=out/'distributed-test-bundle'
    if bundle.is_relative_to(source):
        bundle=Path(tempfile.mkdtemp(prefix='assemblytrace-acceptance-tests-'))/'project-tests'
    copy_test_bundle(source,bundle)
    if tests.name!='tests':
        if (bundle/'tests').exists():shutil.rmtree(bundle/'tests')
        shutil.copytree(tests,bundle/'tests',ignore=shutil.ignore_patterns('__pycache__','.pytest_cache'))
    if (bundle/'src').exists() or (bundle/'assemblytrace').exists():
        raise ValueError('Distributed test bundle must not contain AssemblyTrace core source')
    result=child([python,'-m','pytest','-q','-ra','tests','--junitxml='+str(out/'pytest.xml')],
        out,'distributed_tests',cwd=bundle)
    result['test_bundle']={'source':str(source),'path':str(bundle),'contains_core_source':False}
    dump(out/'distributed_tests.command.json',result)
    return result


def environment_probe(python,out):
    output=out/'installed_environment.json'
    code='''import assemblytrace, hashlib, importlib.metadata, json, pathlib, platform, site, sys
root=pathlib.Path(assemblytrace.__file__).resolve().parent
modules={'assemblytrace/'+str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in root.rglob('*.py')}
deps={d.metadata['Name']:d.version for d in importlib.metadata.distributions()}
data=dict(executable=sys.executable,python=sys.version,platform=platform.platform(),machine=platform.machine(),processor=platform.processor(),site_packages=site.getsitepackages(),package_root=str(root),version=assemblytrace.__version__,modules=modules,dependencies=deps)
pathlib.Path(sys.argv[1]).write_text(json.dumps(data,indent=2)+'\\n')'''
    result=child([python,'-c',code,str(output)],out,'installed_environment')
    if result['status']!='PASS':raise RuntimeError('Installed environment probe failed')
    return json.loads(output.read_text()),result


def verify_installed(wheel,environment):
    root=Path(environment['package_root']).resolve()
    locations=[Path(p).resolve() for p in environment['site_packages']]
    if not any(root.is_relative_to(p) and p.name in ('site-packages','dist-packages') for p in locations):
        raise ValueError('Imported AssemblyTrace core is not in installed site-packages (source shadowing)')
    if environment['version']!=wheel['version']:raise ValueError('Installed version differs from wheel version')
    if environment['modules']!=wheel['modules']:raise ValueError('Installed Python module SHA256 inventory differs from wheel')


def reference_paths(spec,base,seen=None):
    seen=seen if seen is not None else set()
    path_keys={'path','wheel','inputs','alignments','raw','cache','data_dir','expected_manifest','tests'}
    def walk(value,key=None):
        if isinstance(value,dict):
            for k,v in value.items():yield from walk(v,k)
        elif isinstance(value,list):
            for v in value:yield from walk(v,key)
        elif key in path_keys and isinstance(value,str):
            path=absolute(value,base)
            if not path.exists() or path in seen:return
            seen.add(path)
            if path.is_dir():
                for item in sorted(path.rglob('*')):
                    if item.is_file() and '__pycache__' not in item.parts:yield item
            else:
                yield path
                if key=='inputs' and path.suffix=='.json':yield from reference_paths(json.loads(path.read_text()),path.parent,seen)
    yield from walk(spec)


def inventory(paths):
    return {str(p):({'sha256':sha256(p),'bytes':p.stat().st_size} if p.is_file() else {'missing':True}) for p in sorted(set(paths))}


def substantive(value,root):
    if isinstance(value,dict):return {k:substantive(v,root) for k,v in value.items() if k not in ('run_id','created_utc','started_utc','finished_utc','wall_seconds')}
    if isinstance(value,list):return [substantive(v,root) for v in value]
    if isinstance(value,str):return value.replace(str(root),'<flow>')
    return value


def small_cli(python,out,records):
    outputs=[]
    for repeat in range(2):
        root=out/('cli_repeat_'+str(repeat+1));root.mkdir()
        files={'before.fa':'>c\nATGAAATAA\n','after.fa':'>c\nATGAAGTAA\n',
            'genes.gff3':'##gff-version 3\nc\tx\tgene\t1\t9\t.\t+\t.\tID=g\nc\tx\tCDS\t1\t9\t.\t+\t0\tID=cds;Parent=g;protein_id=p\n',
            'proteins.faa':'>p\nMK\n','reads.sam':'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:9\nr1\t0\tc\t1\t60\t9M\t*\t0\t0\tATGAAGTAA\tIIIIIIIII\n'}
        for name,text in files.items():(root/name).write_text(text)
        def cli(name,args,exit_code=0):
            record=child([python,'-m','assemblytrace',*map(str,args)],root,name,exit_code);records.append(record)
            if record['status']!='PASS':raise RuntimeError('Small CLI command failed: '+name)
        fa=root/'before.fa';gff=root/'genes.gff3';faa=root/'proteins.faa';manifest=root/'snapshot.json'
        cli('identity',['identity',fa,root/'after.fa','--output',root/'identity.json'])
        cli('snapshot',['snapshot','--assembly',fa,'--artifact',gff,'--artifact',faa,'--output',manifest])
        cli('resolve',['resolve',manifest,'--assembly',fa,'--output',root/'resolve.json'])
        cli('changes',['changes',fa,root/'after.fa','--gff',gff,'--output',root/'changes.json'])
        cli('annotation',['annotation','--assembly',fa,'--gff',gff,'--faa',faa,'--output',root/'annotation.json'])
        cli('read_evidence',['read-evidence',root/'changes.json','--reference',fa,'--ont',root/'reads.sam','--output',root/'read_evidence.json'])
        cli('release_strict',['release-check','--assembly',fa,'--gff',gff,'--faa',faa,'--manifest',manifest,'--out-dir',root/'release','--fail-on-review'],3)
        reports={name:json.loads((root/(name+'.json')).read_text()) for name in ('identity','snapshot','resolve','changes','annotation','read_evidence')}
        reports['release']=json.loads((root/'release/audit.json').read_text())
        checks={'identity_detects_difference':reports['identity']['sequence_equivalent'] is False,
            'snapshot_is_unverified':reports['snapshot']['method']=='snapshot_only',
            'resolved_current_hash':reports['resolve']['assembly']['status']=='hash_verified',
            'one_exact_change':[(v['type'],v['ref_pos'],v['ref'],v['alt']) for v in reports['changes']['variants']]==[('SNV',6,'A','G')],
            'gff_annotation_present':'annotation_limitations' in reports['changes'],
            'protein_concordance':reports['annotation']['proteins']['matched']==1 and reports['annotation']['errors']==0,
            'read_alt_support':reports['read_evidence']['evidence']['ont'][0]['alt_reads']==1,
            'strict_review':reports['release']['status']=='review',
            'reports_complete':all((root/'release'/name).is_file() for name in ('audit.json','issues.tsv','report.html'))}
        record={'case_id':f'cli_repeat_{repeat+1}.semantics','status':'PASS' if all(checks.values()) else 'FAIL','checks':checks};records.append(record)
        if record['status']!='PASS':raise RuntimeError('Small CLI semantic assertion failed')
        outputs.append(substantive(reports,root))
    records.append({'case_id':'cli_repeat_substantive_equality','status':'PASS' if outputs[0]==outputs[1] else 'FAIL','expected':'identical substantive results excluding run identity, time and execution paths','observed':outputs[0]==outputs[1]})
    dump(out/'cli_substantive_results.json',outputs)


def run(inputs,out,tier,python=None):
    out=fresh_directory(out);inputs=Path(inputs).resolve();base=inputs.parent;spec=json.loads(inputs.read_text());python=python or sys.executable
    dump(out/'inputs.json',spec)
    summary={'tier':tier,'started_utc':datetime.now(timezone.utc).isoformat(),'status':'NOT_RUN','cases':[],
        'hardware':{'platform':platform.platform(),'machine':platform.machine(),'logical_cpus':os.cpu_count()},'interpreter':python}
    records=summary['cases'];before_inputs={};before_code={}
    try:
        missing=required_inputs(spec,tier,base)
        if missing:
            records.append({'case_id':'mandatory_inputs','status':'NOT_RUN','missing':missing});return summary
        wheel=verify_wheel(spec['package'],base);summary['wheel']=wheel
        environment,record=environment_probe(python,out);records.append(record);summary['environment']=environment
        verify_installed(wheel,environment)
        paths=list(reference_paths(spec,base))+[inputs]
        before_inputs=inventory(paths);dump(out/'input_hashes_start.json',before_inputs)
        scripts=list(HERE.glob('*.py'))+list((HERE/'final_euk_20261014/scripts').glob('*.py'))
        installed=Path(environment['package_root']);scripts+=list(installed.rglob('*.py'))
        before_code=inventory(scripts);dump(out/'code_hashes_start.json',before_code)
        tests=spec['tests'];tests=tests.get('path') if isinstance(tests,dict) else tests
        record=distributed_tests(python,absolute(tests,base),out);records.append(record)
        if record['status']!='PASS':raise RuntimeError('Distributed tests failed')
        junit=ET.parse(out/'pytest.xml').getroot()
        skipped=[{'name':test.attrib.get('name'),'reason':test.find('skipped').attrib.get('message','')} for test in junit.iter('testcase') if test.find('skipped') is not None]
        summary['pytest_skips']=skipped
        if tier=='full':
            required_medaka={'test_external_bam_zero_length_query_does_not_crash_or_count_allele',
                'test_ont_real_quality_and_equivalent_cigar_positions','test_authentic_ont_read_sam_bam_parity_in_repeat',
                'test_independent_public_ont_bam_and_illumina_oracles'}
            executed={test.attrib.get('name') for test in junit.iter('testcase') if test.find('skipped') is None}
            absent=sorted(required_medaka-executed)
            records.append({'case_id':'full_medaka_fixture_tests','status':'NOT_RUN' if absent else 'PASS','not_executed':absent})
        review = post_audit_review(python,out); records.append(review)
        if review['status'] != 'PASS': raise RuntimeError('Post-audit review did not pass all eleven cases')
        small_cli(python,out,records)
        if tier in ('integration','full'):
            command=[python,str(HERE/'validate_release_benchmarks.py'),'--inputs',str(absolute(spec['benchmarks']['inputs'],base)),'--out',str(out/'benchmarks'),'--python',python]
            record=child(command,out,'public_benchmarks');records.append(record)
            if record['status']!='PASS':raise RuntimeError('Public benchmark runner failed')
            benchmark=json.loads((out/'benchmarks/benchmark_results.json').read_text())
            expected_benchmarks={'whole_genome.independent_published_comparison','whole_genome.changed_paf_cli','whole_genome.no_change_paf_cli','ecoli.full_annotation'}
            expected_benchmarks.update('ecoli.annotation.'+name for name in ('baseline','gene_cds_id_collision','out_of_bounds','missing_parent','partial_flag','partial_range','protein_mismatch'))
            expected_benchmarks.update('ecoli.release.'+name for name in ('consistent_snapshot','missing_manifest','stale_quast','same_length_modified_genome','missing_faa','partial_without_binding'))
            if benchmark['status']!='PASS' or {c['case_id'] for c in benchmark['cases']}!=expected_benchmarks:
                raise RuntimeError('Public benchmark result or seventeen-case inventory differs')
            record=child([python,str(HERE/'validate_continuation_reads.py'),'--alignments',str(absolute(spec['reads']['alignments'],base)),'--out',str(out/'reads')],out,'read_formats_counts');records.append(record)
            if record['status']!='PASS':raise RuntimeError('Read integration failed')
            reads=json.loads((out/'reads/real_read_summary.json').read_text());samples={r['sample']:r for r in reads['samples']}
            read_ok=set(samples)=={'lari','jejuni'} and reads['all_independent_counts_agree']
            read_ok &= all(samples[s]['variants']==n and samples[s]['independent_comparisons']==2*n and samples[s]['independent_agreements']==2*n and samples[s]['formats_agree'] and samples[s]['cram_cli_agrees'] for s,n in [('lari',16),('jejuni',4)])
            records.append({'case_id':'read_denominators','status':'PASS' if read_ok else 'FAIL','expected':{'isolates':2,'events':20,'technology_comparisons':40,'codec_parity':True},'observed':reads})
            raw=absolute(spec['yeast']['raw'],base);results=out/'yeast';results.mkdir();prefix='GCF_000146045.2_R64_'
            commands=[('yeast_annotation',[python,'-m','assemblytrace','annotation','--assembly',str(raw/(prefix+'genomic.fna.gz')),'--gff',str(raw/(prefix+'genomic.gff.gz')),'--faa',str(raw/(prefix+'protein.faa.gz')),'--output',str(results/'assemblytrace.json')]),
                ('yeast_independent',[python,str(HERE/'final_euk_20261014/scripts/independent_check.py'),'--raw-dir',str(raw),'--out',str(results),'--assemblytrace-json',str(results/'assemblytrace.json')]),
                ('yeast_negative_controls',[python,str(HERE/'final_euk_20261014/scripts/check_negative_controls.py'),'--raw-dir',str(raw),'--results-dir',str(results),'--controls-dir',str(out/'yeast_negative_controls')])]
            for name,command in commands:
                record=child(command,out,name);records.append(record)
                if record['status']!='PASS':raise RuntimeError(name+' failed')
            annotation=json.loads((results/'assemblytrace.json').read_text());independent=json.loads((results/'independent_summary.json').read_text());negative=json.loads((results/'negative_controls_summary.json').read_text())
            p=annotation['proteins'];observed={'matched':p['matched'],'mismatched':p['mismatched'],'not_evaluable':p['not_evaluable'],'groups':p['matched']+p['mismatched']+p['not_evaluable'],'independent_agrees':independent['all_aggregate_checks_agree'],'negative_controls_passed':negative['passed']}
            expected={'matched':5974,'mismatched':0,'not_evaluable':53,'groups':6027,'independent_agrees':True,'negative_controls_passed':True}
            records.append({'case_id':'yeast_denominators_controls','status':'PASS' if observed==expected else 'FAIL','expected':expected,'observed':observed})
        if tier=='full':
            record=child([python,str(HERE/'validate_project_acceptance.py'),'--inputs',str(absolute(spec['project']['inputs'],base)),'--out',str(out/'project')],out,'real_project');records.append(record)
            if record['status']!='PASS':raise RuntimeError('Real project acceptance failed')
            project=json.loads((out/'project/acceptance.json').read_text())
            records.append({'case_id':'project_expectations','status':'PASS' if project.get('status')=='completed' and project.get('expectations_met') is True else 'FAIL','observed':project})
    except Exception as error:
        (out/'failure.log').write_text(traceback.format_exc());records.append({'case_id':'acceptance_execution','status':'FAIL','error':type(error).__name__+': '+str(error)})
    finally:
        if before_inputs:
            after_inputs=inventory(Path(p) for p in before_inputs);dump(out/'input_hashes_end.json',after_inputs)
            records.append({'case_id':'immutable_inputs','status':'PASS' if before_inputs==after_inputs else 'FAIL'})
        if before_code:
            after_code=inventory(Path(p) for p in before_code);dump(out/'code_hashes_end.json',after_code)
            records.append({'case_id':'immutable_code','status':'PASS' if before_code==after_code else 'FAIL'})
        summary.update(status=overall_status(records),finished_utc=datetime.now(timezone.utc).isoformat())
        dump(out/'acceptance.json',summary)
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--inputs',required=True,type=Path);parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--tier',required=True,choices=('fast','integration','full'));parser.add_argument('--python')
    args=parser.parse_args();result=run(args.inputs,args.out,args.tier,args.python)
    print(json.dumps({'status':result['status'],'tier':args.tier,'out':str(args.out)}));return 0 if result['status']=='PASS' else 1

if __name__=='__main__':raise SystemExit(main())
