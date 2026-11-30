"""Fail-closed acceptance contracts using real files and real child processes."""
import hashlib
from pathlib import Path
import sys
import pytest
from validation.run_release_acceptance import fresh_directory, verify_wheel, required_inputs, child, overall_status


def test_missing_mandatory_tier_input_cannot_pass(tmp_path):
    missing=required_inputs({'package':{},'tests':str(tmp_path)},'integration',tmp_path)
    assert 'benchmarks.inputs' in missing and 'reads.alignments' in missing and 'yeast.raw' in missing
    assert overall_status([{'status':'PASS'},{'status':'NOT_RUN'}])=='NOT_RUN'


def test_existing_output_is_never_reused(tmp_path):
    sentinel=tmp_path/'evidence';sentinel.write_text('retained')
    with pytest.raises(FileExistsError): fresh_directory(tmp_path)
    assert sentinel.read_text()=='retained'


def test_wheel_hash_conflict_is_rejected_before_import(tmp_path):
    wheel=tmp_path/'candidate.whl';wheel.write_bytes(b'not the expected package')
    with pytest.raises(ValueError,match='SHA256'):
        verify_wheel({'wheel':str(wheel),'sha256':'0'*64,'version':'0.6.2'},tmp_path)


def test_nonzero_real_child_is_failed_and_logs_are_retained(tmp_path):
    result=child([sys.executable,'-c','import sys; print("failure evidence"); sys.exit(7)'],tmp_path,'failing')
    assert result['status']=='FAIL' and result['exit_code']==7
    assert 'failure evidence' in Path(result['stdout']).read_text()
    # peak RSS comes from the resource module, which Windows lacks
    assert (result['max_rss_kib'] is None if sys.platform=='win32' else result['max_rss_kib']>0) and result['wall_seconds']>=0
    assert overall_status([result])=='FAIL'


def test_review_exit_three_must_be_explicitly_expected(tmp_path):
    result=child([sys.executable,'-c','raise SystemExit(3)'],tmp_path,'review',expected_exit=3)
    assert result['status']=='PASS' and result['exit_code']==3


def test_failed_check_takes_precedence_over_missing_inputs():
    assert overall_status([{'status':'NOT_RUN'},{'status':'FAIL'}])=='FAIL'


def test_installed_source_shadow_and_module_conflict_are_rejected(tmp_path):
    from validation.run_release_acceptance import verify_installed
    wheel={'version':'0.6.2','modules':{'assemblytrace/__init__.py':'a'*64}}
    environment={'version':'0.6.2','modules':wheel['modules'],'package_root':str(tmp_path/'source/assemblytrace'),'site_packages':[str(tmp_path/'venv/site-packages')]}
    with pytest.raises(ValueError,match='source shadowing'):verify_installed(wheel,environment)
    environment['package_root']=str(tmp_path/'venv/site-packages/assemblytrace')
    environment['modules']={'assemblytrace/__init__.py':'b'*64}
    with pytest.raises(ValueError,match='SHA256'):verify_installed(wheel,environment)


def test_missing_input_cli_retains_not_run_evidence(tmp_path):
    import json
    import subprocess
    inputs=tmp_path/'inputs.json';inputs.write_text('{}')
    output=tmp_path/'fresh'
    script=Path(__file__).resolve().parents[1]/'validation/run_release_acceptance.py'
    result=subprocess.run([sys.executable,str(script),'--inputs',str(inputs),'--out',str(output),'--tier','integration'],capture_output=True,text=True)
    assert result.returncode!=0
    evidence=json.loads((output/'acceptance.json').read_text())
    assert evidence['status']=='NOT_RUN' and evidence['cases'][0]['missing']


def test_outside_checkout_bundle_imports_helpers_and_keeps_installed_core(tmp_path):
    """Reproduce pytest absolute-path collection losing sibling validation imports."""
    import assemblytrace
    from validation.run_release_acceptance import distributed_tests
    source=tmp_path/'source';tests=source/'tests';tests.mkdir(parents=True)
    helpers=source/'validation';helpers.mkdir();(helpers/'__init__.py').write_text('')
    (helpers/'fixture_helper.py').write_text('answer=42\n')
    (source/'examples').mkdir();(source/'examples/example.txt').write_text('retained fixture')
    shadow=source/'src/assemblytrace';shadow.mkdir(parents=True)
    (shadow/'__init__.py').write_text('raise RuntimeError("source shadow imported")\n')
    (tests/'test_helper.py').write_text('from validation.fixture_helper import answer\nimport assemblytrace\nfrom pathlib import Path\ndef test_external_helper_and_core():\n    assert answer==42\n    assert Path(assemblytrace.__file__).resolve()==Path('+repr(str(Path(assemblytrace.__file__).resolve()))+')\n    assert (Path(__file__).resolve().parents[1]/"examples/example.txt").read_text()=="retained fixture"\n')
    output=tmp_path/'evidence';output.mkdir()
    result=distributed_tests(sys.executable,tests,output)
    assert result['status']=='PASS',Path(result['stdout']).read_text()
    bundle=Path(result['cwd'])
    assert not bundle.is_relative_to(source)
    assert not (bundle/'src').exists() and not (bundle/'assemblytrace').exists()


@pytest.mark.parametrize('fault',['old_8_of_11','missing_report','missing_case','zero_exit_fail','duplicate'])
def test_review_gate_rejects_bad_report_even_on_zero_exit(tmp_path, fault):
    import json
    from validation.run_release_acceptance import validate_review_report, REVIEW_CASE_IDS
    rows=[{'case':key,'status':'PASS'} for key in REVIEW_CASE_IDS]
    report={'status':'PASS','cases':11,'passed':11,'failed':0,'results':rows}
    if fault=='old_8_of_11':
        report.update(status='COUNTEREXAMPLES_FOUND',passed=8,failed=3)
        for row in rows[-3:]:row['status']='FAIL'
    elif fault=='missing_case':rows.pop()
    elif fault=='zero_exit_fail':report['status']='FAIL'
    elif fault=='duplicate':rows[-1]=rows[0]
    path=tmp_path/'review_results.json'
    if fault!='missing_report':path.write_text(json.dumps(report))
    assert validate_review_report(path,0)['status']=='FAIL'


def test_review_gate_requires_complete_inventory_and_exit_zero(tmp_path):
    import json
    from validation.run_release_acceptance import validate_review_report, REVIEW_CASE_IDS
    path=tmp_path/'review_results.json'
    path.write_text(json.dumps({'status':'PASS','cases':11,'passed':11,'failed':0,
            'results':[{'case':key,'status':'PASS'} for key in REVIEW_CASE_IDS]}))
    assert validate_review_report(path,0)['status']=='PASS'
    assert validate_review_report(path,1)['status']=='FAIL'
