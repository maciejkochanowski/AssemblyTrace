"""Small, explicit boundary controls for the acceptance contract.

These controls complement the full yeast annotation and binary-codec fixtures;
no public input is rewritten or used as an implicit expected result.
"""
import hashlib
import sys

import pytest

from assemblytrace.annotation import audit_annotation
from assemblytrace.change import annotate_change_impact
from assemblytrace.provenance import capture_manifest, capture_run


def put(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding='utf-8')
    return path


def reverse_multipart(tmp_path, *, phase='2', protein_id=True):
    # Reverse complement(TCAT) + reverse complement(TTATT) = ATGAAATAA.
    # The first segment has four coding bases, so downstream phase must be 2;
    # those two downstream bases complete the codon and must not be discarded.
    assembly = put(tmp_path, 'assembly.fa', '>ctg\nTTATTNNNTCAT\n')
    mapping = ';protein_id=p' if protein_id else ''
    gff = put(tmp_path, 'annotation.gff3', '##gff-version 3\n'
              'ctg\t.\tgene\t1\t12\t.\t-\t.\tID=g\n'
              'ctg\t.\tmRNA\t1\t12\t.\t-\t.\tID=t;Parent=g\n'
              f'ctg\t.\tCDS\t1\t5\t.\t-\t{phase}\tID=c;Parent=t{mapping}\n'
              f'ctg\t.\tCDS\t9\t12\t.\t-\t0\tID=c;Parent=t{mapping}\n')
    faa = put(tmp_path, 'proteins.faa', '>p\nMK\n')
    cds = put(tmp_path, 'cds.fa', '>t\nATGAAATAA\n')
    return assembly, gff, faa, cds


def test_reverse_multipart_cds_reconstructs_phase_spanning_codon(tmp_path):
    assembly, gff, faa, cds = reverse_multipart(tmp_path)
    result = audit_annotation(assembly, gff, faa=faa, cds=cds)
    assert result['errors'] == 0, result
    assert result['proteins']['matched'] == 1
    assert result['proteins']['mismatched'] == result['proteins']['not_evaluable'] == 0
    assert result['cds_sequences']['matched'] == 1
    assert result['cds_sequences']['mismatched'] == result['cds_sequences']['not_evaluable'] == 0


def test_reverse_multipart_invalid_phase_excludes_protein_comparison(tmp_path):
    assembly, gff, faa, _ = reverse_multipart(tmp_path, phase='1')
    result = audit_annotation(assembly, gff, faa=faa)
    assert [(item['code'], item.get('expected_phase')) for item in result['issues']] == [('INCONSISTENT_CDS_PHASE', 2)]
    assert result['proteins']['matched'] == result['proteins']['mismatched'] == 0
    assert result['proteins']['not_evaluable'] == 1
    assert result['proteins']['not_evaluable_reasons']['invalid_annotation'] == 1


def test_reverse_multipart_invalid_phase_excludes_cds_concordance(tmp_path):
    assembly, gff, _, cds = reverse_multipart(tmp_path, phase='1')
    result = audit_annotation(assembly, gff, cds=cds)
    assert 'INCONSISTENT_CDS_PHASE' in {item['code'] for item in result['issues']}
    # Invalid annotation must not inflate the denominator of concordant models.
    assert result['cds_sequences']['matched'] == result['cds_sequences']['mismatched'] == 0
    assert result['cds_sequences']['not_evaluable'] == 1


def test_reverse_multipart_missing_protein_mapping_is_unresolved(tmp_path):
    assembly, gff, faa, _ = reverse_multipart(tmp_path, protein_id=False)
    result = audit_annotation(assembly, gff, faa=faa)
    assert result['errors'] == 0
    assert result['proteins']['matched'] == result['proteins']['mismatched'] == 0
    assert result['proteins']['not_evaluable_reasons']['missing_protein_id'] == 1
    assert result['proteins']['status'] == 'not_evaluable'


REFERENCE = 'ACGTGCTA'














@pytest.mark.parametrize('existing_manifest', [False, True], ids=['no_old_manifest', 'preserve_old_manifest'])
def test_failed_capture_subprocess_publishes_no_new_success(tmp_path, existing_manifest):
    assembly = put(tmp_path, 'assembly.fa', '>ctg\nACGT\n')
    output = tmp_path / 'provenance.json'
    if existing_manifest:
        capture_manifest(assembly, [], output)
        previous = output.read_bytes()
    before = hashlib.sha256(assembly.read_bytes()).hexdigest()
    marker = tmp_path / 'command_executed'
    command = [sys.executable, '-c', f'from pathlib import Path; Path({str(marker)!r}).write_text("executed"); raise SystemExit(7)']
    with pytest.raises(RuntimeError, match='exit code 7'):
        capture_run(assembly, command, [], output)
    assert marker.read_text() == 'executed'
    assert hashlib.sha256(assembly.read_bytes()).hexdigest() == before
    if existing_manifest:
        assert output.read_bytes() == previous
    else:
        assert not output.exists()






@pytest.mark.parametrize('kind, position, ref, alt, expected', [
    ('SNV', 2, 'A', 'T', 'no_CDS_overlap_detected'),
    ('SNV', 3, 'A', 'T', 'CDS_overlap_SNV_effect_unknown'),
    ('SNV', 6, 'A', 'T', 'CDS_overlap_SNV_effect_unknown'),
    ('SNV', 7, 'A', 'T', 'no_CDS_overlap_detected'),
    ('DEL', 1, 'AA', '', 'no_CDS_overlap_detected'),
    ('DEL', 2, 'AA', '', 'possible_frameshift'),
    ('DEL', 6, 'AA', '', 'possible_frameshift'),
    ('DEL', 7, 'AA', '', 'no_CDS_overlap_detected'),
    ('INS', 3, '', 'A', 'possible_frameshift'),
    ('INS', 6, '', 'AAA', 'possible_inframe_indel'),
], ids=['snv_before', 'snv_first', 'snv_last', 'snv_after', 'deletion_before',
        'deletion_crosses_first', 'deletion_crosses_last', 'deletion_after',
        'insertion_at_first_anchor', 'insertion_at_last_anchor'])
def test_cds_impact_uses_inclusive_reference_bounds(tmp_path, kind, position, ref, alt, expected):
    gff = put(tmp_path, 'impact.gff3', 'ctg\t.\tCDS\t3\t6\t.\t-\t0\tID=c\n')
    variant = dict(contig='ctg', type=kind, ref_pos=position, ref=ref, alt=alt)
    result = annotate_change_impact([variant], gff)['variants'][0]
    assert result['coding_context'] == expected
    assert result['overlapping_CDS'] == int(expected != 'no_CDS_overlap_detected')
    assert {key: result[key] for key in variant} == variant




