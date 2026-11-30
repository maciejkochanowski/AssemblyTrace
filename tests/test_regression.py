"""Boundary, failure, and reproducibility tests for AssemblyTrace."""
import json
import random
import sys
from pathlib import Path
import pytest
from assemblytrace.core import compare
from assemblytrace.identity import identity_mapping
from assemblytrace.annotation import audit_annotation
from assemblytrace.provenance import capture_run,capture_manifest,resolve_manifest
from assemblytrace.change import compare_changes,parse_cs_paf
from assemblytrace.release import audit_release,write_reports
from assemblytrace.cli import main


def put(tmp,name,content):
    p=tmp/name;p.write_text(content,encoding='utf-8');return p


def test_randomized_identity_metamorphic_with_repeats(tmp_path):
    rng=random.Random(20261007)
    seqs=[''.join(rng.choices('ACGTN',k=80)) for _ in range(30)]
    seqs += [seqs[0],seqs[0],seqs[2]]
    a=put(tmp_path,'a.fa',''.join(f'>s{i}\n{s}\n' for i,s in enumerate(seqs)))
    rng.shuffle(seqs)
    rc=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
    b=put(tmp_path,'b.fa',''.join(f'>different{i}\n{rc(s) if i%2 else s}\n' for i,s in enumerate(seqs)))
    assert identity_mapping(a,b)['sequence_equivalent']
    assert any(g['ambiguous'] for g in identity_mapping(a,b)['groups'])
    c=put(tmp_path,'c.fa',''.join(f'>different{i}\n{(s[:1]+"A"+s[2:]) if i==1 and s[1]!="A" else s}\n' for i,s in enumerate(seqs)))
    assert not compare(a,c)['sequence_equivalent']


def test_truncated_and_invalid_fasta_rejected(tmp_path):
    bad=put(tmp_path,'bad.fa','>a\nACGT\n>b\n')
    good=put(tmp_path,'good.fa','>a\nACGT\n')
    with pytest.raises(ValueError,match='Empty FASTA'):compare(good,bad)
    bad.write_text('>a\nACGZ\n')
    with pytest.raises(ValueError,match='Invalid DNA'):compare(good,bad)


def test_snapshot_is_not_execution_proof(tmp_path):
    fa=put(tmp_path,'assembly.fa','>c\nATG\n')
    q=put(tmp_path,'qc.txt','N50=3')
    manifest=tmp_path/'manifest.json'
    data=capture_manifest(fa,[q],manifest)
    assert data['method']=='snapshot_only'
    assert resolve_manifest(manifest,fa)['assembly']['status']=='hash_verified'


def test_capture_run_rejects_preexisting_unchanged_artifact(tmp_path):
    fa=put(tmp_path,'a.fa','>a\nACG\n')
    old=put(tmp_path,'qc.txt','old report')
    with pytest.raises(RuntimeError,match='not generated|unchanged'):
        capture_run(fa,[sys.executable,'-c','print("hello")'],[old],tmp_path/'proof.json')


def test_capture_run_successful_execution(tmp_path):
    fa=put(tmp_path,'a.fa','>a\nACG\n')
    output=tmp_path/'qc.txt';manifest=tmp_path/'proof.json'
    r=capture_run(fa,[sys.executable,'-c',f'from pathlib import Path;Path({str(output)!r}).write_text("new report")'],[output],manifest)
    assert r['method']=='captured_execution'
    assert resolve_manifest(manifest,fa)['artifacts'][0]['status']=='hash_verified'


def test_cds_fasta_is_checked_when_parent_id_matches(tmp_path):
    fa=put(tmp_path,'a.fa','>ctg\nATGAAATAA\n')
    gff=put(tmp_path,'a.gff','ctg\t.\tgene\t1\t9\t.\t+\t.\tID=g1\nctg\t.\tmRNA\t1\t9\t.\t+\t.\tID=t1;Parent=g1\nctg\t.\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=t1;protein_id=p1\n')
    cds=put(tmp_path,'a.fna','>t1\nATGAAATAA\n')
    r=audit_annotation(fa,gff,cds=cds)
    assert r['cds_sequences']['matched']==1
    cds.write_text('>t1\nATGAAATAC\n')
    bad=audit_annotation(fa,gff,cds=cds)
    assert bad['cds_sequences']['mismatched']==1
    assert any(x['code']=='CDS_SEQUENCE_MISMATCH' for x in bad['issues'])


def test_paf_inconsistent_span_does_not_emit_variants(tmp_path):
    paf=put(tmp_path,'bad.paf','q\t100\t0\t100\t+\tctg\t100\t0\t100\t99\t100\t60\ttp:A:P\tcs:Z::2*ag:3\n')
    r=parse_cs_paf(paf)
    assert r['variants']==[]
    assert any(x['reason']=='cs_target_span_mismatch' for x in r['unresolved'])


def test_report_html_escapes_untrusted_names(tmp_path):
    fa=put(tmp_path,'a.fa','>c\nACG\n')
    missing=tmp_path/'<img src=x onerror=alert(1)>.txt'
    r=audit_release(fa,expected=[missing])
    out=tmp_path/'reports';write_reports(r,out)
    html=(out/'report.html').read_text()
    assert '<img src=x onerror' not in html
    assert '&lt;img' in html


def test_release_quast_conflict_and_busco_unknown(tmp_path):
    fa=put(tmp_path,'a.fa','>c\nACG\n')
    quast=put(tmp_path,'q.tsv','Number of contigs\t1\nTotal length\t4\n')
    busco=put(tmp_path,'b.json','{"results":{"Complete":95}}')
    r=audit_release(fa,quast=quast,busco=busco)
    assert r['status']=='fail'
    assert r['quast']['evidence']=='conflict'
    assert r['busco']['evidence']=='unknown'


def test_cli_smoke(tmp_path):
    fa=put(tmp_path,'a.fa','>a\nACG\n')
    assert main(['identity',str(fa),str(fa),'--output',str(tmp_path/'identity.json')])==0
    assert json.loads((tmp_path/'identity.json').read_text())['sequence_equivalent']
    assert main(['release-check','--assembly',str(fa),'--out-dir',str(tmp_path/'out')])==0
    assert (tmp_path/'out'/'report.html').exists()




def test_release_checksums_missing_and_mismatch(tmp_path):
    from assemblytrace.release import verify_checksums
    import hashlib
    x=put(tmp_path,'x.fastq.gz','fake small test file')
    md5=hashlib.md5(x.read_bytes()).hexdigest()
    checks=put(tmp_path,'MD5SUMS.txt',f'{md5}  x.fastq.gz\n'+('0'*32)+'  absent.fastq.gz\n')
    result=verify_checksums(checks)
    assert result['verified']==1
    assert result['missing']==1
    x.write_text('modified')
    result=verify_checksums(checks)
    assert result['mismatched']==1


def test_quast_filtered_metric_is_not_misclassified(tmp_path):
    fa=put(tmp_path,'a.fa','>small\nACG\n>large\n'+'A'*1000+'\n')
    q=put(tmp_path,'quast.tsv','# contigs\t1\nTotal length\t1000\nN50\t1000\n')
    r=audit_release(fa,quast=q)
    assert r['status']!='fail'
    assert r['quast']['evidence']=='unknown'
    assert not r['quast']['mismatches']


def test_quast_all_contigs_metric_can_be_checked(tmp_path):
    fa=put(tmp_path,'a.fa','>small\nACG\n>large\n'+'A'*1000+'\n')
    q=put(tmp_path,'quast.tsv','# contigs (>= 0 bp)\t2\nTotal length (>= 0 bp)\t1003\n')
    r=audit_release(fa,quast=q)
    assert r['quast']['evidence']=='compatible_only'
    assert len(r['quast']['checked_metrics'])==2


def test_reverse_complement_is_not_reported_as_mass_snvs(tmp_path):
    fa=put(tmp_path,'a.fa','>ctg\nAAACCG\n')
    fb=put(tmp_path,'b.fa','>ctg\nCGGTTT\n')
    r=compare_changes(fa,fb)
    assert r['variants']==[]
    assert r['unresolved'][0]['reason']=='orientation_changed'


def test_identity_detects_each_controlled_snv(tmp_path):
    rng=random.Random(313)
    a=''.join(rng.choices('ACGT',k=1000))
    for i in range(100):
        pos=rng.randrange(len(a))
        new={'A':'C','C':'G','G':'T','T':'A'}[a[pos]]
        before=put(tmp_path,'a.fa','>c\n'+a+'\n')
        after=put(tmp_path,'b.fa','>c\n'+a[:pos]+new+a[pos+1:]+'\n')
        r=compare_changes(before,after)
        assert len(r['variants'])==1
        assert r['variants'][0]['ref_pos']==pos+1


def test_busco_text_exact_counts_are_checked_but_not_authenticated(tmp_path):
    fa=put(tmp_path,'a.fa','>a\nACG\n>b\nAAAA\n')
    report=put(tmp_path,'busco.txt','Assembly Statistics:\n\t2\tNumber of scaffolds\n\t2\tNumber of contigs\n\t7\tTotal length\n\t4 KB\tContigs N50\n')
    r=audit_release(fa,busco=report)
    assert r['busco']['evidence']=='compatible_only'
    assert len(r['busco']['checked_metrics'])==2
    assert 'N50' not in [x['field'] for x in r['busco']['checked_metrics']]
    report.write_text(report.read_text().replace('\t7\tTotal length','\t8\tTotal length'))
    bad=audit_release(fa,busco=report)
    assert bad['status']=='fail'
    assert bad['busco']['evidence']=='conflict'


def test_project_discovery_unique_files_and_safe_ambiguity(tmp_path):
    from assemblytrace.release import discover_project
    put(tmp_path,'assembly.fasta','>ctg\nACG\n')
    put(tmp_path,'genes.gff3','ctg\t.\tgene\t1\t3\t.\t+\t.\tID=g1\n')
    put(tmp_path,'MD5SUMS.txt','# no entries\n')
    r=discover_project(tmp_path)
    assert Path(r['assembly']).name=='assembly.fasta'
    assert Path(r['gff']).name=='genes.gff3'
    assert Path(r['checksums']).name=='MD5SUMS.txt'
    put(tmp_path,'assembly2.fasta','>ctg\nAAA\n')
    with pytest.raises(ValueError,match='Ambiguous assembly'):
        discover_project(tmp_path)


def test_paf_ambiguous_multi_hit_does_not_claim_changes(tmp_path):
    from assemblytrace.change import parse_cs_paf
    one='q\t5\t0\t5\t+\tctg\t5\t0\t5\t4\t5\t60\ttp:A:P\tcs:Z::2*ag:2\n'
    two='q\t5\t0\t5\t+\tctg2\t5\t0\t5\t4\t5\t60\ttp:A:P\tcs:Z::2*ag:2\n'
    paf=put(tmp_path,'x.paf',one+two)
    r=parse_cs_paf(paf)
    assert not r['variants']
    assert any(x['reason']=='ambiguous_multiple_alignments' for x in r['unresolved'])






def test_multisegment_cds_phase_consistency(tmp_path):
    fa=put(tmp_path,'ref.fa','>ctg\nATGAAATAA\n')
    gff=put(tmp_path,'genes.gff3',
            'ctg\t.\tmRNA\t1\t9\t.\t+\t.\tID=t1\n'
            'ctg\t.\tCDS\t1\t4\t.\t+\t0\tParent=t1;protein_id=p1\n'
            'ctg\t.\tCDS\t5\t9\t.\t+\t0\tParent=t1;protein_id=p1\n')
    r=audit_annotation(fa,gff)
    assert any(x['code']=='INCONSISTENT_CDS_PHASE' for x in r['issues'])


def test_reverse_strand_protein_translation(tmp_path):
    fa=put(tmp_path,'ref.fa','>ctg\nTTATTTCAT\n')
    gff=put(tmp_path,'genes.gff3',
            'ctg\t.\tmRNA\t1\t9\t.\t-\t.\tID=t1\n'
            'ctg\t.\tCDS\t1\t9\t.\t-\t0\tParent=t1;protein_id=p1\n')
    faa=put(tmp_path,'proteins.faa','>p1\nMK\n')
    r=audit_annotation(fa,gff,faa=faa)
    assert r['proteins']['matched']==1


def test_paf_query_span_mismatch_discards_variant_calls(tmp_path):
    paf=put(tmp_path,'wrong_query_span.paf',
            'q\t6\t0\t6\t+\tctg\t5\t0\t5\t4\t5\t60\ttp:A:P\tcs:Z::2*ag:2\n')
    r=parse_cs_paf(paf)
    assert r['variants']==[]
    assert any(x['reason']=='cs_query_span_mismatch' for x in r['unresolved'])


def test_cli_reports_package_version(capsys):
    assert main(['--version'])==0
    from assemblytrace import __version__
    assert __version__ in capsys.readouterr().out
