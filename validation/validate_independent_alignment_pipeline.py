"""Alignment + event extraction benchmark on independent published error windows.

Alignment is computed afresh using Biopython, NOT read from the paper's
prealigned representation. Truth event class/length comes from the paper.
Biopython is an independent aligner, not a biological truth source.
"""
from collections import Counter
from pathlib import Path
import json
from Bio.Align import PairwiseAligner
from assemblytrace.change import parse_cs_paf
from validation.validate_published_truth_windows import independent_events


def cs_from_alignment(aln, old, new):
    tokens=[]
    a,b=aln.coordinates
    for i in range(len(a)-1):
        x0,x1,y0,y1=map(int,(a[i],a[i+1],b[i],b[i+1]))
        if x1>x0 and y1>y0:
            for x,y in zip(old[x0:x1],new[y0:y1]):
                if x==y:
                    if tokens and tokens[-1].startswith(':'):tokens[-1]=':'+str(int(tokens[-1][1:])+1)
                    else:tokens.append(':1')
                else:tokens.append('*'+x.lower()+y.lower())
        elif x1>x0:tokens.append('-'+old[x0:x1].lower())
        elif y1>y0:tokens.append('+'+new[y0:y1].lower())
    return ''.join(tokens)


def main():
    root=Path(__file__).parent
    inp=root/'published_truth'/'ont_errors_aligned.tsv'
    out=root/'results'
    out.mkdir(exist_ok=True)
    aligner=PairwiseAligner(mode='global',match_score=2,mismatch_score=-3,open_gap_score=-5,extend_gap_score=-1)
    fasta1=[];fasta2=[];paf=[];truth=Counter();alignment_counts=[]
    for i,line in enumerate(inp.read_text().splitlines(),1):
        sample,x,y=line.split('\t');old=x.replace('-','');new=y.replace('-','');name=f'w{i}'
        fasta1.append(f'>{name}\n{old}\n');fasta2.append(f'>{name}\n{new}\n')
        alns=aligner.align(old,new)
        alignment_counts.append(len(alns))
        cs=cs_from_alignment(alns[0],old,new)
        paf.append(f'{name}\t{len(new)}\t0\t{len(new)}\t+\t{name}\t{len(old)}\t0\t{len(old)}\t{min(len(old),len(new))}\t{max(len(old),len(new))}\t60\tcs:Z:{cs}\n')
        truth.update((name,k,max(len(r),len(a))) for k,r,a in independent_events(x,y))
    b=out/'biopython_old.fa';a=out/'biopython_curated.fa';p=out/'biopython_alignment.paf'
    b.write_text(''.join(fasta1));a.write_text(''.join(fasta2));p.write_text(''.join(paf))
    res=parse_cs_paf(p,before=b,after=a)
    pred=Counter((v['contig'],v['type'],max(len(v['ref']),len(v['alt']))) for v in res['variants'])
    tp=sum((pred & truth).values());fn=sum((truth-pred).values());fp=sum((pred-truth).values())
    report={'source':'Bouras et al. (2024), DOI 10.1099/mgen.0.001254','windows':len(alignment_counts),
            'biopython_alignment_parameters':{'match':2,'mismatch':-3,'gap_open':-5,'gap_extend':-1},
            'optimal_alignment_count_max':max(alignment_counts),
            'ambiguous_optimal_alignment_windows':sum(n>1 for n in alignment_counts),
            'truth_events':sum(truth.values()),'predicted_events':sum(pred.values()),
            'tp_event_class_and_length':tp,'fn_event_class_and_length':fn,'fp_event_class_and_length':fp,
            'unresolved':res['unresolved'],
            'scope':'Independently realigned short, curated biological windows. Class/length concordance only; NOT full-genome polishing sensitivity, base-level positional concordance, or independent read-supported truth.'}
    (out/'biopython_independent_pipeline.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    if res['unresolved'] or fn or fp:raise SystemExit(1)

if __name__=='__main__':main()
