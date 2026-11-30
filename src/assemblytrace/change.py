"""Conservative polishing change identification, with explicit alignment requirements."""
from collections import defaultdict
import hashlib
import re
from .core import _contigs, _open, _TRANS
from .annotation import parse_gff

_CS = re.compile(r':\d+|=[A-Za-z]+|\*[A-Za-z][A-Za-z]|\+[A-Za-z]+|-[A-Za-z]+|~[A-Za-z]{2}\d+[A-Za-z]{2}')


def _unique_records(path):
    result={}
    for name,seq in _contigs(path):
        key=name.split()[0]
        if key in result:
            raise ValueError(f'Duplicate FASTA identifier {key!r}: coordinate-based comparisons are ambiguous')
        result[key]=seq
    if not result:
        raise ValueError(f'No FASTA records: {path}')
    return result


def _fingerprint(seq):
    seq=seq.upper()
    rc=seq.translate(_TRANS)[::-1]
    return min(hashlib.sha256(seq.encode()).hexdigest(),hashlib.sha256(rc.encode()).hexdigest())


def compare_changes(before,after,*,max_variants=1000000,assume_collinear=False):
    """Reconcile exact content globally before interpreting coordinate differences."""
    a,b=_unique_records(before),_unique_records(after)
    groups_a=defaultdict(list);groups_b=defaultdict(list)
    for name,seq in a.items():groups_a[_fingerprint(seq)].append(name)
    for name,seq in b.items():groups_b[_fingerprint(seq)].append(name)
    matched_a=set();matched_b=set();pairs=[];ambiguous=[];unchanged=0
    for fp in sorted(groups_a.keys() & groups_b.keys()):
        aa=sorted(groups_a[fp]);bb=sorted(groups_b[fp]);unchanged+=min(len(aa),len(bb))
        if len(aa)==len(bb)==1:
            old,new=aa[0],bb[0];matched_a.add(old);matched_b.add(new)
            rc=a[old].translate(_TRANS)[::-1]
            orientation=('ambiguous_palindrome' if a[old]==b[new]==rc else
                         '+' if a[old]==b[new] else '-' if rc==b[new] else 'unknown')
            pairs.append({'before':old,'after':new,'orientation':orientation,'length':len(a[old]),'renamed':old!=new})
        else:
            ambiguous.append({'before':aa,'after':bb,'matched_count':min(len(aa),len(bb)),
                              'reason':'duplicate_or_imbalanced_exact_sequences'})
            count=min(len(aa),len(bb))
            matched_a.update(aa[:count]);matched_b.update(bb[:count])
            # No unique identifier crosswalk is reported for ambiguous duplicates.
    variants=[];unresolved=[]
    shared=(set(a)-matched_a)&(set(b)-matched_b)
    for name in sorted(shared):
        old,new=a[name],b[name]
        if old==new or new==old.translate(_TRANS)[::-1]:
            unresolved.append({'contig':name,'reason':'ambiguous_duplicate_content'});continue
        if len(old)!=len(new):
            unresolved.append({'contig':name,'reason':'requires_alignment','length_before':len(old),'length_after':len(new)});continue
        mismatch_count=sum(x!=y for x,y in zip(old,new))
        if mismatch_count>1 and not assume_collinear:
            unresolved.append({'contig':name,'reason':'requires_alignment_for_multiple_differences',
                               'positional_mismatches':mismatch_count});continue
        if mismatch_count>max_variants-len(variants):raise ValueError('Maximum variant limit exceeded')
        for i,(x,y) in enumerate(zip(old,new),1):
            if x!=y:
                variants.append({'contig':name,'ref_pos':i,'ref':x,'alt':y,'type':'SNV',
                                 'source':'same_length_same_name_direct_comparison',
                                 'coordinate_assumption':('collinearity_assumed_by_user' if assume_collinear else 'single_positional_difference')})
    for pair in pairs:
        if pair['before']==pair['after'] and pair['orientation']=='-':
            unresolved.append({'contig':pair['before'],'reason':'orientation_changed'})
    ua=sorted(set(a)-matched_a-shared);ub=sorted(set(b)-matched_b-shared)
    unresolved.extend({'contig':x,'reason':'unmatched_before_requires_alignment'} for x in ua)
    unresolved.extend({'contig':x,'reason':'unmatched_after_requires_alignment'} for x in ub)
    return {'variants':variants,'unresolved':unresolved,'unchanged_contigs':unchanged,
            'exact_sequence_pairs':pairs,'ambiguous_exact_groups':ambiguous,
            'renamed_exact_pairs':sum(x['renamed'] for x in pairs),
            'unmatched_before_count':len(ua),'unmatched_after_count':len(ub),
            'limitations':'Exact-content mapping is orientation-invariant and duplicate-aware. '
                          'Unmatched contigs require alignment; direct positional calls do not prove mechanism. '
                          'Assume-collinear may be misleading when compensating indels occur.'}


def parse_cs_paf(path,*,min_mapq=20,max_variants=1000000,before=None,after=None):
    """Parse minimap2 PAF cs tag. Target is the reference (before assembly)."""
    if (before is None)!=(after is None):
        raise ValueError('Both before and after FASTA are required for cs verification')
    reference=_unique_records(before) if before is not None else None
    queries=_unique_records(after) if after is not None else None
    variants=[]; unresolved=[]; hits=defaultdict(list)
    with _open(path) as fh:
        for line_no,line in enumerate(fh,1):
            if not line.strip() or line.startswith('#'): continue
            p=line.rstrip('\n').split('\t')
            if len(p)<12: raise ValueError(f'PAF line {line_no}: fewer than 12 columns')
            try:
                qname=p[0]; strand=p[4]; target=p[5]; tstart=int(p[7]); tend=int(p[8]); mapq=int(p[11]); tlen=int(p[6]); qlen=int(p[1]); qstart=int(p[2]); qend=int(p[3])
            except (ValueError,IndexError) as e:
                raise ValueError(f'PAF line {line_no}: invalid coordinates') from e
            if strand not in ('+','-') or not (0<=tstart<=tend<=tlen) or not (0<=qstart<=qend<=qlen):
                raise ValueError(f'PAF line {line_no}: invalid alignment interval')
            tags={x[:2]:x[5:] for x in p[12:] if len(x)>=5 and x[2]==':' and x[4]==':'}
            if tags.get('tp')=='S' or mapq<min_mapq or mapq==255:
                unresolved.append({'line':line_no,'reason':'secondary_or_low_mapq'});continue
            cs=tags.get('cs')
            if not cs:
                unresolved.append({'line':line_no,'reason':'missing_cs_tag'});continue
            hits[qname].append((line_no,target,tstart,tend,cs,strand,qstart,qend,qlen,tlen))
    for query,alignments in hits.items():
        if len(alignments)!=1:
            unresolved.append({'query':query,'reason':'ambiguous_multiple_alignments','count':len(alignments)})
            continue
        line_no,target,tstart,tend,cs,strand,qstart,qend,qlen,tlen=alignments[0]
        tokens=_CS.findall(cs)
        if ''.join(tokens)!=cs:
            unresolved.append({'line':line_no,'reason':'unsupported_cs_syntax'})
            continue
        if reference is not None:
            if target not in reference or query not in queries:
                unresolved.append({'line':line_no,'reason':'reference_or_query_contig_missing'});continue
            if len(reference[target])!=tlen or len(queries[query])!=qlen:
                unresolved.append({'line':line_no,'reason':'paf_contig_length_mismatch'});continue
            target_seq=reference[target][tstart:tend].upper()
            query_seq=queries[query][qstart:qend].upper()
            if strand=='-':query_seq=query_seq.translate(_TRANS)[::-1]
            ti=qi=0;valid=True
            for tok in tokens:
                op=tok[0]
                if op==':':
                    n=int(tok[1:]);t=target_seq[ti:ti+n];q=query_seq[qi:qi+n]
                    if len(t)!=n or t!=q:valid=False;break
                    ti+=n;qi+=n
                elif op=='=':
                    n=len(tok)-1;val=tok[1:].upper()
                    if target_seq[ti:ti+n]!=val or query_seq[qi:qi+n]!=val:valid=False;break
                    ti+=n;qi+=n
                elif op=='*':
                    if target_seq[ti:ti+1]!=tok[1].upper() or query_seq[qi:qi+1]!=tok[2].upper():valid=False;break
                    ti+=1;qi+=1
                elif op=='+':
                    n=len(tok)-1
                    if query_seq[qi:qi+n]!=tok[1:].upper():valid=False;break
                    qi+=n
                elif op=='-':
                    n=len(tok)-1
                    if target_seq[ti:ti+n]!=tok[1:].upper():valid=False;break
                    ti+=n
                else:valid=False;break
            if not valid or ti!=len(target_seq) or qi!=len(query_seq):
                unresolved.append({'line':line_no,'reason':'cs_sequence_mismatch'});continue
        pos=tstart+1
        query_consumed=0
        for token in tokens:
            op=token[0]
            if op==':': pos+=int(token[1:]);query_consumed+=int(token[1:])
            elif op=='=': pos+=len(token)-1;query_consumed+=len(token)-1
            elif op=='*':
                variants.append({'contig':target,'ref_pos':pos,'ref':token[1].upper(),
                                 'alt':token[2].upper(),'type':'SNV','source':'paf_cs','query':query,'orientation':strand,
                                 'sequence_verification':'both_fastas' if reference is not None else 'not_evaluated'})
                pos+=1;query_consumed+=1
            elif op=='+':
                query_consumed+=len(token)-1
                variants.append({'contig':target,'ref_pos':pos-1,'ref':'','alt':token[1:].upper(),
                                 'type':'INS','source':'paf_cs','query':query,
                                 'coordinate_convention':'insertion_after_ref_pos; 0 denotes before first base',
                                 'orientation':strand,'sequence_verification':'both_fastas' if reference is not None else 'not_evaluated'})
            elif op=='-':
                variants.append({'contig':target,'ref_pos':pos,'ref':token[1:].upper(),
                                 'alt':'','type':'DEL','source':'paf_cs','query':query,'orientation':strand,
                                 'sequence_verification':'both_fastas' if reference is not None else 'not_evaluated'})
                pos+=len(token)-1
            else:
                unresolved.append({'line':line_no,'reason':'intron_cs_not_supported'})
                break
            if len(variants)>max_variants: raise ValueError('Maximum variant limit exceeded')
        if pos-1!=tend or query_consumed!=qend-qstart:
            if pos-1!=tend:
                unresolved.append({'line':line_no,'reason':'cs_target_span_mismatch','parsed_end':pos-1,'paf_end':tend})
            if query_consumed!=qend-qstart:
                unresolved.append({'line':line_no,'reason':'cs_query_span_mismatch',
                                   'parsed_query_bases':query_consumed,'paf_query_bases':qend-qstart})
            variants=[v for v in variants if not (v.get('source')=='paf_cs' and v.get('query')==query)]
    # Indel placement in tandem repeats/homopolymers is often non-unique.
    # This local single-base shift screen does NOT establish global uniqueness.
    for v in variants:
        if v['type'] not in ('INS','DEL'):
            continue
        v['placement_ambiguity']='not_assessed_without_reference'
        if reference is None or v['contig'] not in reference:
            continue
        seq=reference[v['contig']].upper()
        p=v['ref_pos']
        if v['type']=='INS':
            inserted=v['alt']
            shift_left=(p>0 and seq[p-1]==inserted[-1])
            shift_right=(p<len(seq) and seq[p]==inserted[0])
        else:
            deleted=v['ref'];start=p-1;end=start+len(deleted)
            shift_left=(start>0 and seq[start-1]==deleted[-1])
            shift_right=(end<len(seq) and seq[end]==deleted[0])
        v['placement_ambiguity']='repeat_context' if shift_left or shift_right else 'no_single_base_shift_detected'
    return {'variants':variants,'unresolved':unresolved,
            'sequence_validation':'both_fastas' if reference is not None else 'not_evaluated',
            'limitations':'Single primary, sufficient-MAPQ alignments only; when FASTAs are supplied, cs spans are checked against both sequences. Indel placement_ambiguity is a local shift screen, not a proof of uniqueness or biological correctness.'}


def annotate_change_impact(variants,gff):
    cds=defaultdict(list)
    for r in parse_gff(gff):
        if r['type']=='CDS': cds[r['seqid']].append(r)
    out=[]
    for v in variants:
        pos=v['ref_pos']; end=pos+len(v['ref'])-1 if v['type']=='DEL' else pos
        overlap=[r for r in cds[v['contig']] if r['start']<=end and r['end']>=pos]
        if not overlap: effect='no_CDS_overlap_detected'
        elif v['type']=='SNV': effect='CDS_overlap_SNV_effect_unknown'
        elif v['type'] in ('INS','DEL'):
            effect='possible_frameshift' if (len(v['alt'])-len(v['ref']))%3 else 'possible_inframe_indel'
        else: effect='not_evaluated'
        out.append({**v,'coding_context':effect,'overlapping_CDS':len(overlap)})
    return {'variants':out,'limitations':'Coordinates refer to the before/reference assembly; CDS overlap is not a validated transcript-specific functional consequence.'}
