"""Exhaustive finite-alphabet reference-normalization oracle.

Independent oracle: apply each variant to reference and group by resulting
alternate haplotype; all representations in a group must canonicalize equally.
"""
from itertools import product
from assemblytrace.indels import canonical_indel


def test_indel_normalization_exhaustive_small_haplotypes():
    examined=0
    for n in range(1,8):
        for letters in product('AC',repeat=n):
            ref=''.join(letters)
            groups={}
            for p in range(n+1):
                for k in (1,2):
                    for allele in map(''.join,product('AC',repeat=k)):
                        v={'type':'INS','ref_pos':p,'ref':'','alt':allele}
                        alt=ref[:p]+allele+ref[p:]
                        c=canonical_indel(v,ref)
                        assert c['status']=='normalized'
                        key=(c['type'],c['ref_pos'],c['ref'],c['alt'])
                        groups.setdefault(('INS',alt),set()).add(key)
                        examined+=1
            for p in range(1,n+1):
                for k in (1,2):
                    if p-1+k>n:continue
                    allele=ref[p-1:p-1+k]
                    v={'type':'DEL','ref_pos':p,'ref':allele,'alt':''}
                    alt=ref[:p-1]+ref[p-1+k:]
                    c=canonical_indel(v,ref)
                    assert c['status']=='normalized'
                    key=(c['type'],c['ref_pos'],c['ref'],c['alt'])
                    groups.setdefault(('DEL',alt),set()).add(key)
                    examined+=1
            assert all(len(keys)==1 for keys in groups.values()),(ref,groups)
    assert examined>10000
