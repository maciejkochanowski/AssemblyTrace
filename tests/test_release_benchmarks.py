"""Offline contracts for fresh release benchmark evidence and denominators."""
import json
from pathlib import Path
import pytest
from validation.recovery_artifact_audit import independent_inventory, ANNOTATION_CASES, RELEASE_CASES
from validation.validate_release_benchmarks import fresh_output, check_record, verify_inputs


def test_case_inventory_has_thirteen_named_controls():
    assert ANNOTATION_CASES == ('baseline', 'gene_cds_id_collision', 'out_of_bounds', 'missing_parent', 'partial_flag', 'partial_range', 'protein_mismatch')
    assert RELEASE_CASES == ('consistent_snapshot', 'missing_manifest', 'stale_quast', 'same_length_modified_genome', 'missing_faa', 'partial_without_binding')
    assert len(set(ANNOTATION_CASES + RELEASE_CASES)) == 13


def test_independent_inventory_keeps_unmapped_and_exception_groups(tmp_path):
    fa=tmp_path/'genome.fa';fa.write_text('>c\nATGAAATAAATGAAATAAATGAAATAA\n')
    aa=tmp_path/'proteins.faa';aa.write_text('>p1\nMK\n>p2\nMK\n')
    gff=tmp_path/'genes.gff';gff.write_text('c\tx\tCDS\t1\t9\t.\t+\t0\tID=one;protein_id=p1\nc\tx\tCDS\t10\t18\t.\t+\t0\tID=two;protein_id=p2;exception=other\nc\tx\tCDS\t19\t27\t.\t+\t0\tID=three\n')
    got=independent_inventory(fa,gff,aa)
    assert got['groups']==3
    assert got['protein_states']=={'PASS':1,'NOT_EVALUABLE':2}
    assert got['exclusion_reasons']=={'translation_exception_or_pseudogene':1,'missing_protein_id':1}


def test_fresh_output_rejects_any_existing_directory(tmp_path):
    with pytest.raises(FileExistsError):fresh_output(tmp_path)
    assert fresh_output(tmp_path/'fresh').is_dir()


def test_record_keeps_unit_denominator_and_exact_comparison():
    record=check_record('events','event',32,{'events':32,'bases':37},{'events':31,'bases':37})
    assert record['status']=='FAIL'
    assert record['denominator']==32 and record['unit']=='event'


def test_declared_input_hash_mismatch_is_rejected(tmp_path):
    source=tmp_path/'input';source.write_text('modified')
    with pytest.raises(ValueError,match='SHA256'):
        verify_inputs([{'path':str(source),'sha256':'0'*64}],tmp_path)


def test_runner_independently_enumerates_designed_controls():
    from validation.validate_release_benchmarks import EXPECTED_ANNOTATION_CODES, EXPECTED_RELEASE
    assert tuple(EXPECTED_ANNOTATION_CODES)==ANNOTATION_CASES
    assert tuple(EXPECTED_RELEASE)==RELEASE_CASES
    assert EXPECTED_RELEASE['missing_faa']==('fail','REQUESTED_FILE_MISSING')


def test_exact_event_comparison_and_target_reconstruction(tmp_path):
    from validation.validate_release_benchmarks import compare_variants, reconstruct_contigs
    before=tmp_path/'before.fa';after=tmp_path/'after.fa'
    before.write_text('>s__c\nACGT\n');after.write_text('>s__c\nTACGA\n')
    independent=[{'sample':'s','contig':'c','type':'INS','old_pos0':0,'ref':'','alt':'T'},
                 {'sample':'s','contig':'c','type':'SNV','old_pos0':3,'ref':'T','alt':'A'}]
    variants=[{'contig':'s__c','type':e['type'],'ref_pos':e['old_pos0']+(e['type']!='INS'),'ref':e['ref'],'alt':e['alt']} for e in independent]
    assert compare_variants(independent,variants)
    assert reconstruct_contigs(before,after,variants)==1
    variants[1]['alt']='C'
    assert not compare_variants(independent,variants)
    assert reconstruct_contigs(before,after,variants)==0
