"""Adversarial tests specified independently of implementation details."""
from pathlib import Path
from assemblytrace.change import compare_changes, parse_cs_paf


def put(tmp_path, name, value):
    p=tmp_path/name
    p.write_text(value,encoding='utf-8')
    return p


def test_change_content_mapping_renamed_and_reordered_without_variants(tmp_path):
    before=put(tmp_path,'before.fa','>a\nAACCTG\n>b\nATGC\n>c\nGGG\n')
    after=put(tmp_path,'after.fa','>renamed_b\nGCAT\n>renamed_a\nAACCTG\n>renamed_c\nGGG\n')
    result=compare_changes(before,after)
    assert result['variants']==[]
    assert result['unchanged_contigs']==3
    assert len(result['exact_sequence_pairs'])==3
    assert result['unresolved']==[]


def test_change_no_false_positional_calls_from_recycled_identifiers(tmp_path):
    before=put(tmp_path,'before.fa','>a\nAAAAAA\n>b\nCCCCCC\n>c\nTTTTTT\n')
    after=put(tmp_path,'after.fa','>a\nCCCCCC\n>b\nTTTTTT\n>c\nAAAAAA\n')
    result=compare_changes(before,after)
    assert result['variants']==[]
    assert result['unchanged_contigs']==3
    assert result['unresolved']==[]


def test_change_true_single_snv_after_global_matching(tmp_path):
    before=put(tmp_path,'before.fa','>x\nACGTT\n>y\nGGGGG\n')
    after=put(tmp_path,'after.fa','>x\nATGTT\n>z\nGGGGG\n')
    result=compare_changes(before,after)
    assert len(result['variants'])==1
    assert result['variants'][0]['ref_pos']==2
    assert result['unchanged_contigs']==1


def test_paf_cs_with_reference_rejects_forged_alleles(tmp_path):
    before=put(tmp_path,'before.fa','>ctg\nACGT\n')
    after=put(tmp_path,'after.fa','>q\nATGT\n')
    good=put(tmp_path,'good.paf','q\t4\t0\t4\t+\tctg\t4\t0\t4\t3\t4\t60\tcs:Z::1*ct:2\n')
    bad=put(tmp_path,'bad.paf','q\t4\t0\t4\t+\tctg\t4\t0\t4\t3\t4\t60\tcs:Z::1*gt:2\n')
    assert len(parse_cs_paf(good,before=before,after=after)['variants'])==1
    invalid=parse_cs_paf(bad,before=before,after=after)
    assert invalid['variants']==[]
    assert any(x['reason']=='cs_sequence_mismatch' for x in invalid['unresolved'])


def test_paf_reverse_strand_verified_by_fasta(tmp_path):
    before=put(tmp_path,'before.fa','>ctg\nACGTAA\n')
    # reverse complement of ATGTAA is TTACAT
    after=put(tmp_path,'after.fa','>q\nTTACAT\n')
    paf=put(tmp_path,'reverse.paf','q\t6\t0\t6\t-\tctg\t6\t0\t6\t5\t6\t60\tcs:Z::1*ct:4\n')
    result=parse_cs_paf(paf,before=before,after=after)
    assert len(result['variants'])==1
    assert result['variants'][0]['ref_pos']==2
    assert result['variants'][0]['orientation']=='-'














def test_release_review_has_explicit_issue_for_unverified_provenance(tmp_path):
    from assemblytrace.release import audit_release
    fasta=put(tmp_path,'ref.fa','>ctg\nACGT\n')
    result=audit_release(fasta)
    assert result['status']=='review'
    assert any(x['code']=='PROVENANCE_NOT_AUTHENTICATED' for x in result['issues'])
    assert result['local_consistency_status']=='pass'


def test_change_duplicate_imbalance_preserves_multiplicity_without_unique_crosswalk(tmp_path):
    before=put(tmp_path,'a.fa','>copy1\nACGT\n>copy2\nACGT\n')
    after=put(tmp_path,'b.fa','>renamed\nACGT\n')
    result=compare_changes(before,after)
    assert result['unchanged_contigs']==1
    assert result['unmatched_before_count']==1
    assert result['unmatched_after_count']==0
    assert result['exact_sequence_pairs']==[]
    assert result['ambiguous_exact_groups']
    assert result['variants']==[]


