"""Reference accounting, independent-unit summaries and publication provenance."""
from collections import Counter, defaultdict
import csv
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path
import subprocess
import sys

import pytest


SCRIPT = Path(__file__).resolve().parents[1] / 'validation' / 'publication_tables.py'
SPEC = importlib.util.spec_from_file_location('publication_tables', SCRIPT)
tables = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(tables)
COMMIT = '8b50b8e1f457768dc3528853daefefdbe45ecd9e'


def metadata(**kwargs):
    return {'commit': COMMIT, 'freeze': 'fixture', 'evaluation': 'regression', **kwargs}


def row(file, outcome='correct_confident', truth='assembly/a.fa', status=None, case='standard'):
    statuses = {'no_evidence': 'no_evidence', 'not_scanned': 'not_scanned',
                'withheld_detected': 'matches_no_version',
                'withheld_assigned_weak': 'weak', 'mixed_flagged': 'conflicting_evidence',
                'correct_tied_identical': 'undecided'}
    return {'file': file, 'result': outcome, 'made_from': truth,
            'status': status or statuses.get(outcome, 'decisive'), 'case': case}


def write_json(path, data):
    path.write_text(json.dumps(data))
    return path


def real_input(path, unit, rows):
    by_kind = defaultdict(Counter)
    for r in rows:
        by_kind[r['file'].rsplit('.', 1)[-1]][r['result']] += 1
    return write_json(path, {'label': unit, 'files': len(rows), 'detail': rows,
                            'results': dict(Counter(r['result'] for r in rows)),
                            'by_kind': {k: dict(v) for k, v in by_kind.items()}})


def synthetic_input(path, rows):
    return write_json(path, [{**{k: v for k, v in r.items() if k != 'made_from'},
                              'truth': r['made_from']} for r in rows])


def report_for(real=(), synthetic=(), meta=None, bootstrap=0):
    meta = meta or metadata()
    records, sources, units = tables.load_inputs(real, synthetic, meta)
    return tables.aggregate(records, sources, units, meta, bootstrap), records


def test_micro_macro_accuracy_and_truth_strata_have_distinct_denominators(tmp_path):
    a = real_input(tmp_path / 'a.json', 'A', [
        row('a.ill.bam'), row('b.ont.bam', 'correct_tied_identical'),
        row('c.vcf', 'no_evidence'), row('omitted.gff', 'withheld_detected', 'withheld')])
    b = real_input(tmp_path / 'b.json', 'B', [
        row('d.faa', 'wrong_confident'),
        row('omitted.gff', 'withheld_assigned_weak', 'withheld'),
        row('mixed.vcf', 'mixed_flagged', 'mixed')])
    report, records = report_for([a, b])
    summary = report['datasets']['real']
    assert len(records) == summary['records'] == 7
    assert summary['strata'] == {'listed': 4, 'withheld': 2, 'mixed': 1}
    assert summary['metrics']['listed_accuracy'] == {'numerator': 2, 'denominator': 4, 'estimate': 0.5}
    assert summary['macro_accuracy'] == pytest.approx(1 / 3)
    assert summary['unit_accuracy_range'] == {'minimum': 0, 'maximum': 2 / 3}
    assert summary['metrics']['listed_wrong_confident']['denominator'] == 4
    assert summary['metrics']['withheld_detection']['estimate'] == 0.5
    assert summary['metrics']['withheld_weak_assignment']['estimate'] == 0.5
    assert summary['metrics']['mixed_flagging']['estimate'] == 1
    assert {k['kind'] for k in summary['per_kind']} >= {'ill.bam', 'ont.bam'}
    for level in ('dataset', 'unit', 'kind'):
        assert sum(r['count'] for r in tables.count_rows(report, level)) == 7


def test_unscanned_is_retained_and_legacy_source_outcome_is_recorded(tmp_path):
    path = real_input(tmp_path / 'a.json', 'A', [
        row('ok.vcf'), row('absent.gff', 'not_scanned'),
        row('omitted.vcf', 'withheld_assigned', 'withheld')])
    report, rows = report_for([path])
    assert report['datasets']['real']['metrics']['listed_accuracy']['estimate'] == 0.5
    omitted = next(r for r in rows if r['role'] == 'withheld')
    assert omitted['outcome'] == 'withheld_assigned_confident'
    assert omitted['source_outcome'] == 'withheld_assigned'
    assert report['datasets']['real']['metrics']['withheld_confident_assignment']['estimate'] == 1


def test_case_is_part_of_key_but_exact_duplicate_fails(tmp_path):
    path = synthetic_input(tmp_path / 'synthetic_attribution_seed71.json', [
        row('files/x.vcf', case='one'), row('files/x.vcf', case='two')])
    report, _ = report_for(synthetic=[path])
    assert report['datasets']['synthetic']['records'] == 2
    synthetic_input(path, [row('files/x.vcf', case='one'), row('files/x.vcf', case='one')])
    with pytest.raises(ValueError, match='Duplicate dataset/unit/case/file'):
        report_for(synthetic=[path])


def test_duplicate_keys_across_sources_and_duplicate_input_paths_fail(tmp_path):
    a = real_input(tmp_path / 'a.json', 'A', [row('files/x.vcf')])
    b = real_input(tmp_path / 'b.json', 'A', [row('files/x.vcf')])
    with pytest.raises(ValueError, match='Duplicate dataset/unit/case/file'):
        report_for([a, b])
    with pytest.raises(ValueError, match='Duplicate real input file'):
        tables.input_paths([str(a), str(a)], 'real')


@pytest.mark.parametrize(('field', 'value', 'message'), [
    ('files', 2, 'files denominator'),
    ('results', {'wrong_confident': 1}, 'declared outcome'),
    ('by_kind', {'vcf': {'wrong_confident': 1}}, 'declared by_kind'),
    ('by_kind', [], 'by_kind must be')])
def test_declared_real_counts_must_reconcile(tmp_path, field, value, message):
    path = real_input(tmp_path / 'row.json', 'A', [row('files/x.vcf')])
    data = json.loads(path.read_text())
    data[field] = value
    write_json(path, data)
    with pytest.raises(ValueError, match=message):
        report_for([path])


@pytest.mark.parametrize('file', ['/absolute.vcf', '../outside.vcf', 'C:\\data\\x.vcf'])
def test_absolute_and_traversal_artefact_identifiers_rejected(tmp_path, file):
    with pytest.raises(ValueError, match='relative path'):
        tables.normalise_row(row(file), 'real', 'A', tmp_path / 'a.json')


def test_source_sha256_and_expected_cohort_are_checked(tmp_path):
    path = real_input(tmp_path / 'a.json', 'A', [row('x.vcf')])
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    meta = metadata(files={path.name: {'sha256': sha}}, datasets={
        'real': {'expected_records': 1, 'expected_units': 1, 'expected_unit_ids': ['A']}})
    report, _ = report_for([path], meta=meta)
    assert report['sources'][0]['sha256'] == sha
    assert report['sources'][0]['manifest_sha256_checked'] is True
    meta['files'][path.name]['sha256'] = '0' * 64
    with pytest.raises(ValueError, match='mismatched SHA256'):
        report_for([path], meta=meta)


@pytest.mark.parametrize('spec', [
    {'expected_records': 2}, {'expected_units': 2},
    {'expected_unit_ids': ['B']}, {'expected_unit_ids': ['A', 'A']}])
def test_expected_cohort_mismatch_fails(tmp_path, spec):
    path = real_input(tmp_path / 'a.json', 'A', [row('x.vcf')])
    with pytest.raises(ValueError, match='expected_'):
        report_for([path], meta=metadata(datasets={'real': spec}))


def test_seed_must_be_explicit_and_empty_unit_is_not_perfect_accuracy(tmp_path):
    path = synthetic_input(tmp_path / 'custom.json', [])
    with pytest.raises(ValueError, match='seed is not explicit'):
        report_for(synthetic=[path])
    report, _ = report_for(synthetic=[path], meta=metadata(units={path.name: 12}))
    summary = report['datasets']['synthetic']
    assert summary['units'] == 1
    assert summary['zero_record_units'] == ['12']
    assert summary['metrics']['listed_accuracy']['estimate'] is None
    assert summary['macro_accuracy'] is None
    assert summary['unit_accuracy_range'] is None


def test_cluster_bootstrap_matches_enumerated_whole_unit_reference():
    # There are 4**4 possible samples of four whole projects. An independent
    # enumeration supplies the limiting percentile distribution; file-wise
    # resampling would have different support and confidence limits.
    counts = [(0, 1), (1, 2), (5, 7), (19, 19)]
    unit_metrics = [tables.fraction(n, d) for n, d in counts]
    micros, macros = [], []
    for sample in itertools.product(counts, repeat=4):
        micros.append(sum(n for n, _ in sample) / sum(d for _, d in sample))
        macros.append(sum(n / d for n, d in sample) / 4)
    def reference_interval(values):
        values = sorted(values)
        # Exact discrete empirical quantiles at the first cumulative mass >= p.
        return [values[6], values[249]]
    result = tables.cluster_bootstrap(unit_metrics, 20000, 20261111)
    assert result == tables.cluster_bootstrap(unit_metrics, 20000, 20261111)
    for name, values in [('micro_accuracy_interval', micros), ('macro_accuracy_interval', macros)]:
        expected = reference_interval(values)
        assert [result[name]['lower'], result[name]['upper']] == pytest.approx(expected, abs=0.035)
    assert result['micro_accuracy_interval'] != result['macro_accuracy_interval']
    assert result['eligible_units'] == 4


@pytest.mark.parametrize('numerator', [0, 1])
def test_degenerate_accuracy_distribution_does_not_get_zero_width_ci(numerator):
    metrics = [tables.fraction(numerator, 1)] * 3
    result = tables.cluster_bootstrap(metrics, 1000, 12)
    assert result['micro_accuracy_interval'] is None
    assert result['macro_accuracy_interval'] is None
    assert result['micro_accuracy_interval_reason'] == 'degenerate_empirical_resampling_distribution'
    one = tables.cluster_bootstrap(metrics[:1], 1000, 12)
    assert one['reason'] == 'fewer_than_two_units_with_listed_files'


def test_optional_application_and_census_blocks_use_supplied_data_only():
    app = {'complete': True, 'versions': 5, 'attribution_rows': 3,
           'status_counts': {'weak': 2, 'decisive': 1}, 'verdict': 'review'}
    text = tables.application_block(app, metadata())
    assert '3 attribution records' in text
    assert 'elapsed' not in text and 'GiB' not in text
    assert 'development material' in text
    with pytest.raises(ValueError, match='complete=true'):
        tables.application_block({**app, 'complete': False}, metadata())
    with pytest.raises(ValueError, match='counts or verdict'):
        tables.application_block({**app, 'attribution_rows': 4}, metadata())
    rows = [{'deposit': '1', 'included': True, 'execution_status': 'complete', 'verdict': 'review'},
            {'deposit': '2', 'included': False, 'execution_status': 'failed', 'reason': 'download_failed'}]
    text = tables.census_block({'deposits': rows, 'candidates': 2}, metadata())
    assert '2 selected deposits, of which 1' in text
    assert 'failed: 1' in text and 'review: 1' in text
    with pytest.raises(ValueError, match='Duplicate census'):
        tables.census_block({'deposits': [rows[0], rows[0]]}, metadata())
    with pytest.raises(ValueError, match='candidate count'):
        tables.census_block({'deposits': rows, 'candidates': 3}, metadata())


def test_cli_outputs_have_complete_accounting_and_matching_hashes(tmp_path):
    a = real_input(tmp_path / 'real_A.json', 'A', [row('x.vcf'), row('absent.gff', 'no_evidence')])
    b = synthetic_input(tmp_path / 'synthetic_attribution_seed71.json', [
        row('omitted.vcf', 'withheld_detected', 'withheld'), row('mixed.vcf', 'mixed_flagged', 'mixed')])
    source_bytes = {p: p.read_bytes() for p in (a, b)}
    meta = write_json(tmp_path / 'metadata.json', metadata(files={
        p.name: {'sha256': hashlib.sha256(raw).hexdigest()} for p, raw in source_bytes.items()}))
    out = tmp_path / 'out'
    command = [sys.executable, str(SCRIPT), '--real', str(a), '--synthetic', str(b),
               '--metadata', str(meta), '--out-dir', str(out), '--bootstrap', '1000']
    run = subprocess.run(command, text=True, capture_output=True)
    assert run.returncode == 0, run.stderr
    result = json.loads(run.stdout)
    assert result['records'] == 4
    report = json.loads((out / 'publication_summary.json').read_text())
    assert report['evaluation']['commit'] == COMMIT
    assert report['generator']['sha256'] == hashlib.sha256(SCRIPT.read_bytes()).hexdigest()
    assert report['metadata_source']['sha256'] == hashlib.sha256(meta.read_bytes()).hexdigest()
    with (out / 'publication_records.csv').open() as stream:
        records = list(csv.DictReader(stream))
    assert len(records) == 4
    with (out / 'counts_by_dataset.csv').open() as stream:
        assert sum(int(r['count']) for r in csv.DictReader(stream)) == 4
    manifest = json.loads((out / 'output_manifest.json').read_text())
    for name, expected in manifest.items():
        data = (out / name).read_bytes()
        assert expected == {'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest()}
    assert {p: p.read_bytes() for p in (a, b)} == source_bytes


def test_manuscript_replaces_only_blocks_supported_by_inputs(tmp_path):
    names = ['abstract_results', 'attribution_results', 'attribution_table', 'eukaryotic_results', 'census_results']
    manuscript = tmp_path / 'manuscript.md'
    manuscript.write_text('\n\n'.join(f'<!-- BEGIN GENERATED: {name} -->\nold-{name}\n<!-- END GENERATED: {name} -->' for name in names))
    path = real_input(tmp_path / 'a.json', 'A', [row('x.vcf')])
    tables.main(['--real', str(path), '--commit', COMMIT, '--freeze', 'fixture',
                 '--out-dir', str(tmp_path / 'out'), '--apply-manuscript', str(manuscript)])
    text = manuscript.read_text()
    assert 'old-abstract_results' not in text
    assert 'old-eukaryotic_results' in text
    assert 'old-census_results' in text
    assert '1/1 (100.00%)' in text


def test_invalid_manuscript_markers_fail_before_output_or_edit(tmp_path):
    manuscript = tmp_path / 'manuscript.md'
    manuscript.write_text('No managed markers\n')
    path = real_input(tmp_path / 'a.json', 'A', [row('x.vcf')])
    out = tmp_path / 'out'
    with pytest.raises(SystemExit) as failure:
        tables.main(['--real', str(path), '--commit', COMMIT, '--freeze', 'fixture',
                     '--out-dir', str(out), '--apply-manuscript', str(manuscript)])
    assert failure.value.code == 2
    assert not out.exists()
    assert manuscript.read_text() == 'No managed markers\n'


@pytest.mark.parametrize('bad', [{'units': []}, {'datasets': {'real': []}}, {'files': []}, {'commit': 'short'}])
def test_malformed_metadata_is_a_controlled_cli_error(tmp_path, bad, capsys):
    path = real_input(tmp_path / 'a.json', 'A', [row('x.vcf')])
    meta = write_json(tmp_path / 'metadata.json', {**metadata(), **bad})
    with pytest.raises(SystemExit) as failure:
        tables.main(['--real', str(path), '--metadata', str(meta), '--out-dir', str(tmp_path / 'out')])
    assert failure.value.code == 2
    assert 'Traceback' not in capsys.readouterr().err


def test_output_cannot_overwrite_source(tmp_path):
    path = real_input(tmp_path / 'publication_summary.json', 'A', [row('x.vcf')])
    before = path.read_bytes()
    report, records = report_for([path])
    with pytest.raises(ValueError, match='overwrite a source input'):
        tables.write_outputs(tmp_path, report, records, tables.attribution_blocks(report))
    assert path.read_bytes() == before


def test_cli_cannot_silently_override_expected_metadata_counts(tmp_path, capsys):
    path = real_input(tmp_path / 'a.json', 'A', [row('x.vcf')])
    meta = write_json(tmp_path / 'metadata.json', metadata(datasets={'real': {'expected_records': 2}}))
    with pytest.raises(SystemExit) as failure:
        tables.main(['--real', str(path), '--metadata', str(meta), '--expected-real-records', '1',
                     '--out-dir', str(tmp_path / 'out')])
    assert failure.value.code == 2
    assert 'CLI and metadata disagree' in capsys.readouterr().err
