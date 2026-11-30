"""Reference-invariant, repeat-aware indel read evidence regression suite."""
from pathlib import Path
from assemblytrace.indels import canonical_indel

REF='GGAAAAACCTT'


def _inputs(tmp_path, reads):
    fa=tmp_path/'ref.fa';fa.write_text('>ctg\n'+REF+'\n')
    sam=tmp_path/'reads.sam'
    sam.write_text('@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:11\n'+''.join(
        f'{name}\t0\tctg\t1\t60\t{cigar}\t*\t0\t0\t{seq}\t{"I"*len(seq)}\n'
        for name,cigar,seq in reads))
    return fa,sam












def test_deletion_mismatch_does_not_silently_normalize():
    assert canonical_indel({'type':'DEL','ref_pos':3,'ref':'T','alt':''},REF)['status']=='reference_mismatch'


def test_cli_normalization_preserves_original_and_unresolved(tmp_path):
    import json
    from assemblytrace.cli import main
    fa=tmp_path/'ref.fa';fa.write_text('>ctg\n'+REF+'\n')
    v=tmp_path/'variants.json';v.write_text(json.dumps({'variants':[
        {'contig':'ctg','type':'INS','ref_pos':6,'ref':'','alt':'A'},
        {'contig':'missing','type':'INS','ref_pos':1,'ref':'','alt':'A'}]}))
    out=tmp_path/'normalized.json'
    assert main(['normalize-indels',str(v),'--reference',str(fa),'--output',str(out)])==0
    r=json.loads(out.read_text())
    assert r['variants'][0]['ref_pos']==2 and r['variants'][0]['original_ref_pos']==6
    assert r['unresolved'][0]['reason']=='reference_contig_missing'
