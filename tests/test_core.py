from pathlib import Path
from assemblytrace.core import compare

def test_rename_order_and_reverse_complement(tmp_path):
    a=tmp_path/'a.fa'; b=tmp_path/'b.fa'
    a.write_text('>one\nAACG\n>two\nTTTA\n')
    b.write_text('>new2\nTAAA\n>new1\nCGTT\n')
    r=compare(a,b)
    assert r['sequence_equivalent'] is True
    assert r['byte_identical'] is False
    assert r['contigs_a']==2

def test_duplicate_multiplicity(tmp_path):
    a=tmp_path/'a.fa'; b=tmp_path/'b.fa'
    a.write_text('>one\nAACG\n>two\nAACG\n')
    b.write_text('>one\nAACG\n')
    assert compare(a,b)['sequence_equivalent'] is False

def test_single_base_change(tmp_path):
    a=tmp_path/'a.fa'; b=tmp_path/'b.fa'
    a.write_text('>one\nAACG\n')
    b.write_text('>one\nAATG\n')
    assert compare(a,b)['sequence_equivalent'] is False
