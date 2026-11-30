import json
from pathlib import Path
import pytest
from assemblytrace.identity import identity_mapping
from assemblytrace.provenance import capture_manifest, resolve_manifest
from assemblytrace.release import audit_release
from assemblytrace.annotation import audit_annotation
from assemblytrace.change import compare_changes, parse_cs_paf


def fasta(tmp_path, name, text):
    p=tmp_path/name; p.write_text(text); return p


def test_mapping_is_duplicate_aware_and_reverse_complement(tmp_path):
    a=fasta(tmp_path,'a.fa','>x\nACGT\n>y\nACGT\n>z\nAACC\n')
    b=fasta(tmp_path,'b.fa','>other\nGGTT\n>n1\nACGT\n>n2\nACGT\n')
    r=identity_mapping(a,b)
    assert r['sequence_equivalent'] is True
    assert any(g['ambiguous'] and g['count_a']==2 for g in r['groups'])
    assert any(g['count_a']==1 and g['names_b']==['other'] for g in r['groups'])


def test_manifest_verifies_hash_not_unproven_execution(tmp_path):
    fa=fasta(tmp_path,'a.fa','>x\nACGT\n')
    qc=fasta(tmp_path,'qc.txt','a result')
    m=tmp_path/'manifest.json'
    capture_manifest(fa,[qc],m)
    assert resolve_manifest(m,fa)['assembly']['status']=='hash_verified'
    qc.write_text('tampered')
    r=resolve_manifest(m,fa)
    assert r['artifacts'][0]['status']=='conflict'
    assert r['provenance_method']=='snapshot_only'
    assert 'not prove' in r['limitations'].lower()


def test_release_reports_missing_and_qc_compatible_not_verified(tmp_path):
    fa=fasta(tmp_path,'a.fa','>x\nACGT\n>y\nAA\n')
    q=fasta(tmp_path,'report.tsv','Number of contigs\t2\nTotal length\t6\nN50\t4\n')
    r=audit_release(fa,quast=q,expected=[tmp_path/'missing.faa'])
    assert r['status']=='fail'
    assert any(x['code']=='EXPECTED_FILE_MISSING' for x in r['issues'])
    assert r['quast']['evidence']=='compatible_only'
    assert r['provenance']['status']=='unknown'


def test_annotation_bounds_phase_parents_and_faa_mapping(tmp_path):
    fa=fasta(tmp_path,'a.fa','>ctg\nATGAAATAA\n')
    gff=fasta(tmp_path,'a.gff3','##gff-version 3\nctg\t.\tgene\t1\t9\t.\t+\t.\tID=g1\nctg\t.\tmRNA\t1\t9\t.\t+\t.\tID=t1;Parent=g1\nctg\t.\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=t1;protein_id=p1\n')
    faa=fasta(tmp_path,'a.faa','>p1\nMK\n')
    r=audit_annotation(fa,gff,faa=faa)
    assert r['errors']==0
    assert r['proteins']['matched']==1
    gff.write_text(gff.read_text()+'ctg\t.\tCDS\t8\t12\t.\t+\t0\tID=c2;Parent=missing\n')
    bad=audit_annotation(fa,gff,faa=faa)
    assert bad['errors']>=2


def test_changes_are_conservative_without_alignment(tmp_path):
    a=fasta(tmp_path,'a.fa','>x\nACGT\n>y\nAAAA\n')
    b=fasta(tmp_path,'b.fa','>x\nATGT\n>y\nAAAAT\n')
    r=compare_changes(a,b)
    assert r['variants'][0]['type']=='SNV'
    assert r['variants'][0]['ref_pos']==2
    assert r['unresolved'][0]['reason']=='requires_alignment'


def test_paf_cs_parsing_with_indel_and_snv(tmp_path):
    p=fasta(tmp_path,'a.paf','q\t13\t0\t13\t+\tctg\t13\t0\t13\t11\t13\t60\ttp:A:P\tcs:Z::2*ag:3+tt:2-aa:3\n')
    r=parse_cs_paf(p)
    assert any(v['type']=='SNV' and v['ref_pos']==3 for v in r['variants'])
    assert any(v['type']=='INS' for v in r['variants'])
    assert any(v['type']=='DEL' for v in r['variants'])




