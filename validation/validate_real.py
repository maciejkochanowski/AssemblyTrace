"""Independent real-assembly and real-derived spike-in validation.

Uses Biopython only as an independent exact-content comparator. Mutations
introduced into real genome fragments are explicitly semi-synthetic.
"""
from __future__ import annotations
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import hashlib
import json
import random
import time

from Bio import SeqIO
from Bio.Seq import Seq
from assemblytrace.change import compare_changes, parse_cs_paf


def reference_multiset(path):
    count=Counter()
    total=0
    ids={}
    first_long=None
    for r in SeqIO.parse(str(path),'fasta'):
        seq=str(r.seq).upper()
        count[hashlib.sha256(seq.encode('ascii')).hexdigest()]+=1
        ids[r.id]=seq
        total+=len(seq)
        if first_long is None and len(seq)>3000 and set(seq[:3000])<=set('ACGT'):
            first_long=seq
    return count,total,ids,first_long


def validate_real(before,after):
    start=time.monotonic()
    aa,na,ids_a,frag=reference_multiset(before)
    bb,nb,ids_b,_=reference_multiset(after)
    independently_shared=sum((aa&bb).values())
    r=compare_changes(before,after)
    assert r['unchanged_contigs']==independently_shared, (r['unchanged_contigs'],independently_shared)
    assert r['unmatched_before_count']+r['unmatched_after_count']<=len(r['unresolved'])
    return {'before':Path(before).name,'after':Path(after).name,
            'contigs_before':len(ids_a),'contigs_after':len(ids_b),
            'bases_before':na,'bases_after':nb,
            'independent_biopython_exact_intersection':independently_shared,
            'assemblytrace_exact_intersection':r['unchanged_contigs'],
            'renamed_unique_exact_pairs':r['renamed_exact_pairs'],
            'variant_calls':len(r['variants']),
            'unmatched_before':r['unmatched_before_count'],
            'unmatched_after':r['unmatched_after_count'],
            'unresolved_total':len(r['unresolved']),
            'elapsed_seconds':round(time.monotonic()-start,3)},frag


def spike_in_trials(real_fragment,seed=20261008,trials=400):
    rng=random.Random(seed)
    types=('SNV','INS','DEL')
    counts=Counter()
    examples=[]
    with TemporaryDirectory() as td:
        d=Path(td)
        ref=d/'reference.fa';query=d/'query.fa';paf=d/'aligned.paf'
        for k in range(trials):
            start=rng.randrange(0,len(real_fragment)-550)
            s=real_fragment[start:start+500]
            if not set(s)<=set('ACGT'):continue
            edit=types[k%3]
            pos=rng.randrange(20,len(s)-20)
            if edit=='SNV':
                old=s[pos];new=rng.choice([x for x in 'ACGT' if x!=old]);alt=s[:pos]+new+s[pos+1:]
                cs=f':{pos}*{old.lower()}{new.lower()}:{len(s)-pos-1}'
                expected_ref=old;expected_alt=new;expected_pos=pos+1
            elif edit=='INS':
                new=''.join(rng.choices('ACGT',k=rng.randint(1,3)))
                alt=s[:pos]+new+s[pos:]
                cs=f':{pos}+{new.lower()}:{len(s)-pos}'
                expected_ref='';expected_alt=new;expected_pos=pos
            else:
                old=s[pos:pos+rng.randint(1,3)];alt=s[:pos]+s[pos+len(old):]
                cs=f':{pos}-{old.lower()}:{len(s)-pos-len(old)}'
                expected_ref=old;expected_alt='';expected_pos=pos+1
            reverse=(k%5==0)
            q=str(Seq(alt).reverse_complement()) if reverse else alt
            strand='-' if reverse else '+'
            ref.write_text('>ctg\n'+s+'\n');query.write_text('>q\n'+q+'\n')
            paf.write_text(f'q\t{len(q)}\t0\t{len(q)}\t{strand}\tctg\t{len(s)}\t0\t{len(s)}\t{min(len(s),len(q))-int(edit=="SNV")}\t{max(len(s),len(q))}\t60\ttp:A:P\tcs:Z:{cs}\n')
            result=parse_cs_paf(paf,before=ref,after=query)
            assert not result['unresolved'],(k,edit,result['unresolved'])
            assert len(result['variants'])==1,(k,edit,result)
            v=result['variants'][0]
            assert (v['type'],v['ref_pos'],v['ref'],v['alt'])==(edit,expected_pos,expected_ref,expected_alt),(k,v)
            assert v['sequence_verification']=='both_fastas'
            # Independent haplotype reconstruction: apply the emitted event.
            if edit=='SNV':rebuilt=s[:v['ref_pos']-1]+v['alt']+s[v['ref_pos']:]
            elif edit=='INS':rebuilt=s[:v['ref_pos']]+v['alt']+s[v['ref_pos']:]
            else:rebuilt=s[:v['ref_pos']-1]+s[v['ref_pos']-1+len(v['ref']):]
            assert rebuilt==alt,(k,edit)
            counts[edit]+=1
            if reverse:counts['reverse_strand']+=1
            if k<3:examples.append(v)
    return {'seed':seed,'planned_trials':trials,'completed_trials':sum(counts[t] for t in types),
            'successful_SNV':counts['SNV'],'successful_INS':counts['INS'],
            'successful_DEL':counts['DEL'],'successful_reverse_strand':counts['reverse_strand'],
            'failures':0,'note':'Semi-synthetic mutations in genuine Pseudoterranova DNA, not independently verified biological polishing events',
            'example_variants':examples}



def adversarial_cs_trials(real_fragment,seed=20261009,trials=100):
    rng=random.Random(seed)
    failures=0
    with TemporaryDirectory() as td:
        d=Path(td);ref=d/'ref.fa';query=d/'q.fa';paf=d/'bad.paf'
        for i in range(trials):
            start=rng.randrange(len(real_fragment)-550)
            seq=real_fragment[start:start+500]
            pos=rng.randrange(20,480)
            alt=rng.choice([x for x in 'ACGT' if x!=seq[pos]])
            mutated=seq[:pos]+alt+seq[pos+1:]
            wrong=rng.choice([x for x in 'ACGT' if x!=seq[pos]])
            ref.write_text('>ctg\n'+seq+'\n');query.write_text('>q\n'+mutated+'\n')
            # Deliberately forged target allele in cs: even if accidentally
            # identical to the true alternate, the target mismatch remains.
            cs=f':{pos}*{wrong.lower()}{alt.lower()}:{len(seq)-pos-1}'
            paf.write_text(f'q\t500\t0\t500\t+\tctg\t500\t0\t500\t499\t500\t60\tcs:Z:{cs}\n')
            result=parse_cs_paf(paf,before=ref,after=query)
            if result['variants'] or not any(x['reason']=='cs_sequence_mismatch' for x in result['unresolved']):
                failures+=1
    assert failures==0,failures
    return {'trials':trials,'invalid_cs_rejected':trials,'failures':failures,
            'scope':'Forged cs allele on real-derived fragments; does not assess mapper performance'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--before',required=True)
    parser.add_argument('--after',required=True)
    parser.add_argument('--control',required=True)
    parser.add_argument('--output',required=True)
    args=parser.parse_args()
    r1,fragment=validate_real(args.before,args.after)
    r2,_=validate_real(args.control,args.before)
    report={'dataset':'Pseudoterranova decipiens (user-provided real assemblies)',
            'real_assembly_comparisons':[r1,r2],
            'semi_synthetic_validation':spike_in_trials(fragment),
            'adversarial_cs_validation':adversarial_cs_trials(fragment),
            'not_validated':['true biological polishing SNV/indel sensitivity',
                             'complex structural rearrangements and split/merged contig liftover']}
    Path(args.output).write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'comparisons':report['real_assembly_comparisons'],
                      'semi_synthetic_completed':report['semi_synthetic_validation']['completed_trials']},indent=2))

if __name__=='__main__':main()
