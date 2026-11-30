"""Release completeness distinguishes files from performed checks."""
import json
from assemblytrace.provenance import capture_manifest
from assemblytrace.release import audit_release


def put(root, name, text):
    p = root / name
    p.write_text(text, encoding='utf-8')
    return p


def test_manifest_does_not_cover_unlisted_report(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    listed = put(tmp_path, 'listed.txt', 'quality')
    report = put(tmp_path, 'quast.tsv', '# contigs (>= 0 bp)\t1\n')
    manifest = tmp_path / 'manifest.json'
    capture_manifest(fa, [listed], manifest)
    result = audit_release(fa, quast=report, manifest=manifest)
    assert result['components']['quast']['manifest_coverage']['status'] == 'not_listed'
    assert result['components']['quast']['evaluated'] is True
    assert result['status'] == 'review'


def test_present_but_uninterpreted_report_is_not_evaluated(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    report = put(tmp_path, 'busco.json', '{"results":{"Complete":95}}')
    result = audit_release(fa, busco=report)
    component = result['components']['busco']
    assert component['requested'] and component['present'] and component['parsed']
    assert component['evaluated'] is False
    assert component['checks'] == [] and component['reason']
    assert result['evaluated_components']['busco'] is False


def test_qc_skipped_metrics_have_explicit_reasons(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    q = put(tmp_path, 'q.tsv', 'Assembly\ta\tb\n# contigs (>= 0 bp)\t1\t8\nTotal length\t4\t99\n')
    b = put(tmp_path, 'busco.txt', '\t1\tNumber of scaffolds\n\t1\tNumber of contigs\n\t4 KB\tContigs N50\n')
    result = audit_release(fa, quast=q, busco=b)
    assert result['quast']['checked_metrics'] == []
    assert any(x['reason'] == 'multiple_assembly_columns' for x in result['quast']['skipped_metrics'])
    assert any(x['reason'] == 'rounded_or_filtered_metric' for x in result['busco']['skipped_metrics'])
    assert [x['field'] for x in result['busco']['checked_metrics']] == ['contigs']


def test_busco_json_exact_assembly_statistics_are_compared(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    b = put(tmp_path, 'busco.json', json.dumps({'results': {'Number of scaffolds': 1, 'Total length': 5}}))
    result = audit_release(fa, busco=b)
    assert result['busco']['evidence'] == 'conflict'
    assert result['status'] == 'fail'
    assert result['components']['busco']['evaluated']


def test_invalid_annotation_is_present_but_not_parsed(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    g = put(tmp_path, 'a.gff3', 'bad\n')
    result = audit_release(fa, gff=g)
    assert result['components']['annotation']['present']
    assert not result['components']['annotation']['parsed']
    assert not result['components']['annotation']['evaluated']


def test_manifest_coverage_requires_matching_path_and_hash(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    q = put(tmp_path, 'q.tsv', '# contigs (>= 0 bp)\t1\n')
    m = tmp_path / 'manifest.json'
    capture_manifest(fa, [q], m)
    q.write_text('# contigs (>= 0 bp)\t2\n')
    result = audit_release(fa, quast=q, manifest=m)
    assert result['components']['quast']['manifest_coverage']['status'] == 'conflict'
    assert result['status'] == 'fail'


def test_actions_describe_authentication_limitation_without_promising_command(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    result = audit_release(fa)
    assert any('cannot authenticate' in x for x in result['next_actions'])
    assert not any('explicit assembly input binding' in x for x in result['next_actions'])


def test_invalid_provenance_and_checksums_explain_non_evaluation(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    m = put(tmp_path, 'm.json', '{"schema":"unsupported"}')
    checks = put(tmp_path, 'MD5SUMS.txt', 'not a checksum\n')
    result = audit_release(fa, manifest=m, checksums=checks)
    assert result['components']['provenance']['reason'].startswith('invalid_manifest:')
    assert result['components']['checksums']['reason'].startswith('invalid_checksums:')


def test_annotation_requested_via_cds_without_gff_requires_crosswalk(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    cds = put(tmp_path, 'a.fna', '>t\nACGT\n')
    result = audit_release(fa, cds=cds)
    assert result['components']['annotation']['requested']
    assert result['components']['annotation']['reason'] == 'gff_required_for_annotation_crosswalk'
    assert result['components']['cds']['reason'] == 'gff_required_for_annotation_crosswalk'
