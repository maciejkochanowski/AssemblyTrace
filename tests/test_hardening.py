"""Adversarial checks discovered during engineering review."""
import hashlib
import json
import sys
from pathlib import Path
import pytest
from assemblytrace.annotation import audit_annotation, parse_gff
from assemblytrace.provenance import capture_run, capture_manifest
from assemblytrace.release import audit_release, verify_checksums
from assemblytrace.change import compare_changes


def write(root, name, text):
    p=root/name
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(text,encoding='utf-8')
    return p


def test_empty_checksum_manifest_not_validated_as_complete(tmp_path):
    fa=write(tmp_path,'a.fa','>ctg\nACGT\n')
    md5=write(tmp_path,'MD5SUMS.txt','# empty manifest\n')
    report=audit_release(fa,checksums=md5)
    assert report['status']=='review'
    assert any(x['code']=='EMPTY_CHECKSUM_MANIFEST' for x in report['issues'])


def test_snapshot_only_is_not_attested_qc_execution(tmp_path):
    fa=write(tmp_path,'a.fa','>ctg\nACGT\n')
    q=write(tmp_path,'busco.txt','\t1\tNumber of scaffolds\n\t4\tTotal length\n')
    manifest=tmp_path/'provenance.json'
    capture_manifest(fa,[q],manifest)
    report=audit_release(fa,busco=q,manifest=manifest)
    assert report['status']=='review'
    assert report['provenance']['status']=='hash_verified'
    assert report['provenance']['relationship']=='unverified_generation'


def test_provenance_missing_artifact_requires_review(tmp_path):
    fa=write(tmp_path,'a.fa','>ctg\nACGT\n')
    q=write(tmp_path,'qc.txt','quality')
    manifest=tmp_path/'manifest.json'
    capture_manifest(fa,[q],manifest)
    q.unlink()
    report=audit_release(fa,manifest=manifest)
    assert report['status']=='review'
    assert any(x['code']=='PROVENANCE_ARTIFACT_MISSING' for x in report['issues'])


def test_gff_cross_contig_parent_and_child_detected(tmp_path):
    fa=write(tmp_path,'a.fa','>a\nAAAAAA\n>b\nAAAAAA\n')
    gff=write(tmp_path,'a.gff3','a\t.\tgene\t1\t6\t.\t+\t.\tID=g\n'
              'b\t.\tmRNA\t1\t6\t.\t+\t.\tID=t;Parent=g\n')
    result=audit_annotation(fa,gff)
    assert any(x['code']=='PARENT_CONTIG_MISMATCH' for x in result['issues'])


def test_gff_outside_parent_detected(tmp_path):
    fa=write(tmp_path,'a.fa','>a\nAAAAAAAAAA\n')
    gff=write(tmp_path,'a.gff3','a\t.\tgene\t3\t7\t.\t+\t.\tID=g\n'
              'a\t.\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n')
    result=audit_annotation(fa,gff)
    assert any(x['code']=='CHILD_OUTSIDE_PARENT' for x in result['issues'])


def test_gff_protein_unlinked_is_reported_as_not_evaluable(tmp_path):
    fa=write(tmp_path,'a.fa','>a\nATGAAATAA\n')
    gff=write(tmp_path,'a.gff3','a\t.\tgene\t1\t9\t.\t+\t.\tID=g\n')
    faa=write(tmp_path,'a.faa','>orphan\nMK\n')
    result=audit_annotation(fa,gff,faa=faa)
    assert result['proteins']['status']=='not_evaluable'
    assert result['proteins']['unmatched_faa_ids']==['orphan']


def test_duplicate_cds_fasta_identifiers_fail(tmp_path):
    fa=write(tmp_path,'a.fa','>a\nATGAAATAA\n')
    gff=write(tmp_path,'a.gff3','a\t.\tCDS\t1\t9\t.\t+\t0\tID=c;Parent=t\n')
    cds=write(tmp_path,'a.fna','>t\nATGAAATAA\n>t\nATGAAATAA\n')
    with pytest.raises(ValueError,match='Duplicate CDS FASTA'):
        audit_annotation(fa,gff,cds=cds)


def test_capture_run_relative_artifact_resolved_under_cwd(tmp_path):
    wd=tmp_path/'work';wd.mkdir()
    fa=write(wd,'a.fa','>a\nACGT\n')
    command=[sys.executable,'-c',"from pathlib import Path; Path('qc.txt').write_text('new')"]
    manifest=wd/'proof.json'
    result=capture_run(fa,command,['qc.txt'],manifest,cwd=wd)
    assert result['artifacts'][0]['path']==str((wd/'qc.txt').resolve())


def test_capture_run_does_not_overclaim_unbound_assembly(tmp_path):
    fa=write(tmp_path,'a.fa','>a\nACGT\n')
    q=tmp_path/'qc.txt'
    command=[sys.executable,'-c',f"from pathlib import Path; Path({str(q)!r}).write_text('new')"]
    manifest=tmp_path/'proof.json'
    result=capture_run(fa,command,[q],manifest)
    assert result['input_binding']=='not_verified'
    assert 'not proof' in result['limitations'].lower() or 'not establish' in result['limitations'].lower()


def test_gff_embedded_fasta_stops_feature_parsing(tmp_path):
    gff=write(tmp_path,'a.gff3','##gff-version 3\na\t.\tgene\t1\t2\t.\t+\t.\tID=g\n##FASTA\n>a\nACGT\n')
    assert len(parse_gff(gff))==1






def test_cli_strict_mode_reports_review_as_nonzero(tmp_path):
    from assemblytrace.cli import main
    fa=write(tmp_path,'a.fa','>ctg\nACGT\n')
    assert main(['release-check','--assembly',str(fa),'--out-dir',str(tmp_path/'r')])==0
    assert main(['release-check','--assembly',str(fa),'--out-dir',str(tmp_path/'r2'),'--fail-on-review'])==3


def test_release_report_has_actionable_recommendations(tmp_path):
    fa=write(tmp_path,'a.fa','>ctg\nACGT\n')
    r=audit_release(fa)
    assert r['status']=='review'
    assert r['next_actions']
    assert any('manifest' in action.lower() for action in r['next_actions'])


def test_compare_hashes_each_input_only_once(tmp_path, monkeypatch):
    import assemblytrace.core as core
    fa=write(tmp_path,'a.fa','>ctg\nACGT\n')
    fb=write(tmp_path,'b.fa','>ctg2\nACGT\n')
    original=core._sha256
    called=[]
    def counted(path):
        called.append(str(path))
        return original(path)
    monkeypatch.setattr(core,'_sha256',counted)
    r=core.compare(fa,fb)
    assert r['sequence_equivalent']
    assert len(called)==2


def test_corrupted_gzip_annotation_becomes_issue_not_uncaught_exception(tmp_path):
    fa=write(tmp_path,'a.fa','>ctg\nACGT\n')
    gff=tmp_path/'a.gff3.gz'
    gff.write_bytes(b'\x1f\x8b\x08\x00')
    report=audit_release(fa,gff=gff)
    assert report['status']=='fail'
    assert any(x['code']=='ANNOTATION_PARSE_FAILED' for x in report['issues'])


def test_unique_identity_mapping_reports_relative_orientation(tmp_path):
    from assemblytrace.identity import identity_mapping
    fa=write(tmp_path,'a.fa','>old\nAACCGA\n')
    fb=write(tmp_path,'b.fa','>new\nTCGGTT\n')
    r=identity_mapping(fa,fb)
    assert r['sequence_equivalent']
    assert r['unique_one_to_one_mappings'][0]['orientation']=='reverse'


def test_palindrome_orientation_is_not_falsely_resolved(tmp_path):
    from assemblytrace.identity import identity_mapping
    fa=write(tmp_path,'a.fa','>old\nACGT\n')
    fb=write(tmp_path,'b.fa','>new\nACGT\n')
    r=identity_mapping(fa,fb)
    assert r['unique_one_to_one_mappings'][0]['orientation']=='palindromic_ambiguous'


def test_equal_length_compensating_indels_are_not_reported_as_many_snvs(tmp_path):
    before=write(tmp_path,'before.fa','>c\nACGTACGTACGTACGT\n')
    after=write(tmp_path,'after.fa','>c\nCGTACGTACGTACGTA\n')
    result=compare_changes(before,after)
    assert result['variants']==[]
    assert result['unresolved'][0]['reason']=='requires_alignment_for_multiple_differences'


def test_explicit_collinearity_option_preserves_legacy_multi_snv_calls(tmp_path):
    before=write(tmp_path,'before.fa','>c\nACGTACGT\n')
    after=write(tmp_path,'after.fa','>c\nATGTATGT\n')
    result=compare_changes(before,after,assume_collinear=True)
    assert len(result['variants'])==2
    assert all(v['coordinate_assumption']=='collinearity_assumed_by_user' for v in result['variants'])


def test_release_separates_local_consistency_from_provenance(tmp_path):
    fa=write(tmp_path,'a.fa','>ctg\nACGT\n')
    q=write(tmp_path,'quast.tsv','# contigs (>= 0 bp)\t1\nTotal length (>= 0 bp)\t4\n')
    r=audit_release(fa,quast=q)
    assert r['local_consistency_status']=='pass'
    assert r['status']=='review'
    assert r['evaluated_components']['quast'] is True
    assert r['evaluated_components']['annotation'] is False
    q.write_text('# contigs (>= 0 bp)\t1\nTotal length (>= 0 bp)\t5\n')
    bad=audit_release(fa,quast=q)
    assert bad['local_consistency_status']=='fail'
    assert bad['status']=='fail'


def test_identity_duplicate_identifiers_are_not_claimed_as_unique_mappings(tmp_path):
    from assemblytrace.identity import identity_mapping
    a=write(tmp_path,'a.fa','>same\nAAAA\n>same\nCCCC\n')
    b=write(tmp_path,'b.fa','>one\nAAAA\n>two\nCCCC\n')
    r=identity_mapping(a,b)
    assert r['sequence_equivalent']
    assert r['duplicate_identifiers_a']==['same']
    assert r['unique_one_to_one_mappings']==[]
    assert len(r['sequence_level_one_to_one'])==2


def test_installed_cli_entry_returns_clean_error_for_missing_fasta(tmp_path, capsys):
    from assemblytrace.cli import cli_entry
    code=cli_entry(['release-check','--assembly',str(tmp_path/'missing.fa'),'--out-dir',str(tmp_path/'audit')])
    captured=capsys.readouterr()
    assert code==2
    assert 'missing.fa' in captured.err
    assert 'Traceback' not in captured.err


def test_release_with_supplied_gff_completes_and_reports_evaluation(tmp_path):
    fa=write(tmp_path,'a.fa','>ctg\nATGAAATAA\n')
    gff=write(tmp_path,'a.gff3','ctg\t.\tgene\t1\t9\t.\t+\t.\tID=g\n')
    r=audit_release(fa,gff=gff)
    assert r['evaluated_components']['annotation'] is True
    assert r['annotation']['features']==1
    assert r['status']=='review'
