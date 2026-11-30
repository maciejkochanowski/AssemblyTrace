"""Independent evaluation on published, curated assembly-error *windows*.

These are authentic sequence excerpts from Bouras et al. (2024) repository.
The input provides the alignment, so the test measures event extraction from
published alignments, NOT end-to-end variant discovery or polishing sensitivity.
"""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
from assemblytrace.change import parse_cs_paf

SOURCE = 'https://github.com/gbouras13/depth_vs_polishing_analysis/tree/main/ont_assemblies'
DOI = '10.1099/mgen.0.001254'

def independent_events(old, new):
    """Reference truth directly from author's aligned characters, not AssemblyTrace."""
    assert len(old) == len(new)
    events = []
    i = 0
    while i < len(old):
        if old[i] == new[i]:
            i += 1
            continue
        if old[i] != '-' and new[i] != '-':
            events.append(('SNV', old[i], new[i])); i += 1; continue
        j = i
        if old[i] == '-':
            while j < len(old) and old[j] == '-' and new[j] != '-': j += 1
            events.append(('INS', '', new[i:j]))
        else:
            while j < len(old) and new[j] == '-' and old[j] != '-': j += 1
            events.append(('DEL', old[i:j], ''))
        i = j
    return events

def aligned_cs(old, new):
    cs=[]; i=0
    while i < len(old):
        if old[i] == new[i]:
            j=i
            while j < len(old) and old[j]==new[j]:j+=1
            cs.append(':'+str(j-i));i=j
        elif old[i]=='-':
            j=i
            while j<len(old) and old[j]=='-':j+=1
            cs.append('+'+new[i:j].lower());i=j
        elif new[i]=='-':
            j=i
            while j<len(old) and new[j]=='-':j+=1
            cs.append('-'+old[i:j].lower());i=j
        else:
            cs.append('*'+old[i].lower()+new[i].lower());i+=1
    return ''.join(cs)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--data',type=Path,default=Path(__file__).parent/'published_truth'/'ont_errors_aligned.tsv');ap.add_argument('--out',type=Path,default=Path(__file__).parent/'results'/'published_truth_validation.json')
    args=ap.parse_args()
    old_fa=args.out.parent/'published_old.fa';new_fa=args.out.parent/'published_curated.fa';paf=args.out.parent/'published_author_alignment.paf'
    args.out.parent.mkdir(parents=True,exist_ok=True)
    rows=[]; truth=[]; b=[]; a=[]; paflines=[]
    with args.data.open() as f:
        for i,line in enumerate(f,1):
            sample,old,new=line.rstrip('\n').split('\t')
            if len(old)!=len(new):raise ValueError(f'Unaligned sequences in published row {i}')
            if set(old+new)-set('ACGTN-'):raise ValueError(f'Unexpected alphabet in row {i}')
            events=independent_events(old,new)
            if not events:raise ValueError(f'No change in row {i}')
            name=f'published_window_{i:03d}'
            x=old.replace('-','');y=new.replace('-','')
            b.append(f'>{name}\n{x}\n');a.append(f'>{name}\n{y}\n')
            cs=aligned_cs(old,new)
            paflines.append(f'{name}\t{len(y)}\t0\t{len(y)}\t+\t{name}\t{len(x)}\t0\t{len(x)}\t{min(len(x),len(y))}\t{max(len(x),len(y))}\t60\tcs:Z:{cs}\n')
            truth.extend((name,kind,ref,alt) for kind,ref,alt in events)
            rows.append({'window':name,'sample':sample,'truth_events':[{'type':k,'ref':r,'alt':alt} for k,r,alt in events],'cs':cs})
    old_fa.write_text(''.join(b));new_fa.write_text(''.join(a));paf.write_text(''.join(paflines))
    # Same-sequence negative controls from the real published windows.
    neg_paf=args.out.parent/'published_nochange_control.paf'
    neg_paf.write_text(''.join(f'{r["window"]}\t{len(bseq)}\t0\t{len(bseq)}\t+\t{r["window"]}\t{len(bseq)}\t0\t{len(bseq)}\t{len(bseq)}\t{len(bseq)}\t60\tcs:Z::{len(bseq)}\n' for r,bseq in zip(rows,[line.split('\n')[1] for line in b])))
    neg=parse_cs_paf(neg_paf,before=old_fa,after=old_fa)
    assert not neg['variants'] and not neg['unresolved']
    got=parse_cs_paf(paf,before=old_fa,after=new_fa)
    predicted=collections.Counter((v['contig'],v['type'],v['ref'],v['alt']) for v in got['variants'])
    truth_counter=collections.Counter(truth)
    tp=sum((predicted & truth_counter).values())
    fn=sum((truth_counter-predicted).values());fp=sum((predicted-truth_counter).values())
    ambiguous=sum(v.get('placement_ambiguity')=='repeat_context' for v in got['variants'])
    report={'study':'Bouras et al. 2024 Microbial Genomics','doi':DOI,'source':SOURCE,
            'input_sha256':hashlib.sha256(args.data.read_bytes()).hexdigest(),
            'unit':'published aligned error window; not independent genome or biological replicate',
            'windows':len(rows),'samples':len(set(r['sample'] for r in rows)),
            'published_truth_events':len(truth),'truth_by_type':dict(collections.Counter(x[1] for x in truth)),
            'reported_variants':len(got['variants']),'tp':tp,'fn':fn,'fp':fp,
            'negative_nochange_windows':len(rows),'negative_nochange_false_calls':len(neg['variants']),
            'unresolved':got['unresolved'],'indel_repeat_context_count':ambiguous,
            'conditional_event_recall':tp/(tp+fn) if tp+fn else None,
            'conditional_precision':tp/(tp+fp) if tp+fp else None,
            'caveat':'This is event extraction from independently published, author-aligned biological error windows. The provided alignment fixes locus and event representation. NOT end-to-end biological sensitivity, independent polisher validation, or a negative-control specificity estimate.',
            'rows':rows}
    args.out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('rows','unresolved')},indent=2))
    if got['unresolved'] or fn or fp:raise SystemExit(1)

if __name__=='__main__':main()
