"""GFF3 coordinate/relationship audit and conservative CDS-to-protein checks."""
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote
from .core import _contigs, _TRANS, _open
from Bio.Seq import Seq
from Bio.Data import CodonTable

CODONS = dict(zip(
    [a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'],
    'FFLLSSSSYY**CC*W' 'LLLLPPPPHHQQRRRR' 'IIIMTTTTNNKKSSRR' 'VVVVAAAADDEEGGGG'))


def parse_gff(gff):
    records=[]
    with _open(gff) as fh:
        for ln, raw in enumerate(fh,1):
            s=raw.strip()
            if not s or s.startswith('#'):
                continue
            if s.startswith('>'):  # ##FASTA section follows
                break
            parts=s.split('\t')
            if len(parts)!=9:
                raise ValueError(f'GFF3 line {ln}: expected nine tab-separated fields')
            try:
                start,end=int(parts[3]),int(parts[4])
            except ValueError as e:
                raise ValueError(f'GFF3 line {ln}: invalid coordinates') from e
            attrs={}
            parents=[]
            gtf=False
            if parts[8] not in ('.', ''):
                for field in parts[8].split(';'):
                    field=field.strip()
                    if not field:
                        continue                      # trailing or doubled ';'
                    head=field.split('=',1)[0]
                    if '=' in field and ' ' not in head.strip():
                        k,v=field.split('=',1)
                        key=unquote(k.strip())
                        if key=='Parent':
                            # GFF3 list commas are literal delimiters only BEFORE decoding.
                            # A percent-encoded comma (%2C) belongs to the identifier.
                            parents=[unquote(item) for item in v.split(',')]
                        attrs[key]=unquote(v)
                    elif ' ' in field:                # GTF: key "value"
                        k,v=field.split(None,1)
                        attrs[k]=v.strip().strip('"')
                        gtf=True
                    else:
                        raise ValueError(f'GFF3 line {ln}: invalid attribute {field!r}')
            if gtf:
                tid=attrs.get('transcript_id')
                if parts[2] in ('transcript','mRNA'):
                    attrs.setdefault('ID', tid or attrs.get('gene_id'))
                    if attrs.get('gene_id'): parents=[attrs['gene_id']]
                elif parts[2]=='gene':
                    attrs.setdefault('ID', attrs.get('gene_id'))
                elif tid:
                    parents=[tid]
            records.append({'parents':parents,'line':ln,'seqid':unquote(parts[0]),'source':parts[1],'type':parts[2],
                            'start':start,'end':end,'strand':parts[6],
                            'phase':parts[7],'attributes':attrs,'gtf':gtf})
    return records


def _proteins(path):
    name=None; chunks=[]
    with _open(path) as fh:
        for line in fh:
            s=line.strip()
            if not s: continue
            if s.startswith('>'):
                if name is not None: yield name,''.join(chunks).upper()
                name=s[1:].strip(); chunks=[]
                if not name: raise ValueError('Empty protein FASTA header')
            else:
                if name is None: raise ValueError('Protein sequence before FASTA header')
                s=s.replace('.','*')          # gffread -y writes '.' for a stop codon
                if not all(c.isalpha() or c=='*' for c in s): raise ValueError('Invalid protein sequence')
                chunks.append(s)
        if name is not None: yield name,''.join(chunks).upper()


def _without_terminal_stop(sequence: str) -> str:
    """Ignore one conventional terminal marker, preserving additional stops."""
    return sequence[:-1] if sequence.endswith('*') else sequence


def _translate(seq, table=1, expected=None):
    """Translate under NCBI code, including valid alternative start codons."""
    if len(seq)%3:raise ValueError('CDS length is not a multiple of three')
    translated=_without_terminal_stop(str(Seq(seq).translate(table=table)))
    if expected and expected.startswith('M') and translated and translated[0]!='M':
        start=seq[:3].upper()
        if start in CodonTable.unambiguous_dna_by_id[table].start_codons:
            translated='M'+translated[1:]
    return translated



def audit_annotation(fasta,gff,*,faa=None,cds=None):
    reference={}
    issues=[]
    for name,seq in _contigs(fasta):
        key=name.split()[0]
        if key in reference:
            issues.append({'severity':'error','code':'DUPLICATE_FASTA_ID','detail':key})
        reference[key]=seq
    records=parse_gff(gff)
    ids=set()
    parents_by_id=defaultdict(list)
    for r in records:
        seq=reference.get(r['seqid'])
        if seq is None:
            issues.append({'severity':'error','code':'UNKNOWN_CONTIG','line':r['line']})
        if r['start']<1 or r['end']<r['start'] or (seq is not None and r['end']>len(seq)):
            issues.append({'severity':'error','code':'INVALID_COORDINATES','line':r['line']})
        if r['strand'] not in ('+','-','.','?'):
            issues.append({'severity':'error','code':'INVALID_STRAND','line':r['line']})
        if r['type']=='CDS' and r['phase'] not in ('0','1','2'):
            issues.append({'severity':'error','code':'INVALID_CDS_PHASE','line':r['line']})
        rid=r['attributes'].get('ID')
        if rid:
            ids.add(rid)
            parents_by_id[rid].append(r)
    for rid, group in parents_by_id.items():
        if len(group)<2:
            continue
        # A repeated ID may describe one multipart CDS, never different features.
        signatures={(r['type'],r['seqid'],r['strand'],tuple(sorted(r['parents'])),
                     r['attributes'].get('protein_id')) for r in group}
        coordinates={(r['start'],r['end']) for r in group}
        if (len(signatures)!=1 or group[0]['type']!='CDS'
                or len(coordinates)!=len(group)):
            for r in group:
                issues.append({'severity':'error','code':'DUPLICATE_FEATURE_ID',
                               'line':r['line'],'detail':rid})
    for r in records:
        for parent in r['parents']:
            if not parent:
                continue
            if parent not in ids:
                issues.append({'severity':'error','code':'MISSING_PARENT','line':r['line'],'parent':parent})
                continue
            for pr in parents_by_id[parent]:
                if pr['seqid'] != r['seqid']:
                    issues.append({'severity':'error','code':'PARENT_CONTIG_MISMATCH','line':r['line'],'parent':parent})
                elif r['start'] < pr['start'] or r['end'] > pr['end']:
                    issues.append({'severity':'error','code':'CHILD_OUTSIDE_PARENT','line':r['line'],'parent':parent})
                if pr['strand'] in ('+','-') and r['strand'] in ('+','-') and pr['strand'] != r['strand']:
                    issues.append({'severity':'error','code':'PARENT_STRAND_MISMATCH','line':r['line'],'parent':parent})

    # Check GFF3 phase continuity across multipart CDS for each transcript.
    cds_by_parent=defaultdict(list)
    for r in records:
        if r['type']=='CDS':
            for parent in r['parents']:
                if parent:cds_by_parent[parent].append(r)
    for parent,segments in cds_by_parent.items():
        if len(segments)<2 or len({r['seqid'] for r in segments})!=1 or len({r['strand'] for r in segments})!=1:
            continue
        strand=segments[0]['strand']
        if strand not in ('+','-') or any(r['phase'] not in ('0','1','2') for r in segments):continue
        ordered=sorted(segments,key=lambda r:r['start'],reverse=(strand=='-'))
        translated_bases=(ordered[0]['end']-ordered[0]['start']+1)-int(ordered[0]['phase'])
        for r in ordered[1:]:
            expected=(3-(translated_bases%3))%3
            if int(r['phase'])!=expected:
                issues.append({'severity':'error','code':'INCONSISTENT_CDS_PHASE',
                               'line':r['line'],'parent':parent,'expected_phase':expected})
            translated_bases+=r['end']-r['start']+1

    invalid_lines={x['line'] for x in issues if x['severity']=='error' and 'line' in x}
    proteins={'status':'not_evaluated','matched':0,'mismatched':0,'not_evaluable':0,'not_evaluable_reasons':{}}
    if faa is not None:
        proteins={'status':'evaluated','matched':0,'mismatched':0,'not_evaluable':0,'not_evaluable_reasons':{}}
        reasons=defaultdict(int)
        def skip(reason):
            proteins['not_evaluable']+=1
            reasons[reason]+=1
        observed={}
        for name,seq in _proteins(faa):
            key=name.split()[0]
            if key in observed:
                raise ValueError(f'Duplicate protein FASTA identifier: {key}')
            observed[key]=_without_terminal_stop(seq)
        grouped=defaultdict(list)
        unmapped_cds=set()
        for r in records:
            if r['type']=='CDS':
                pid=r['attributes'].get('protein_id')
                if pid:
                    grouped[pid].append(r)
                else:
                    # Missing mappings are exclusions, not absent evidence. Count
                    # multipart features once by ID (or Parent when ID is absent).
                    rid=r['attributes'].get('ID')
                    if rid:
                        key=('id',rid)
                    elif r['parents']:
                        key=('parent',r['seqid'],r['strand'],tuple(sorted(r['parents'])))
                    else:
                        key=('line',r['line'])
                    unmapped_cds.add(key)
        for _ in unmapped_cds:
            skip('missing_protein_id')
        proteins['unmatched_faa_ids']=sorted(set(observed)-set(grouped))
        proteins['not_evaluable']+=len(proteins['unmatched_faa_ids'])
        reasons['unmatched_faa_id']+=len(proteins['unmatched_faa_ids'])
        if not grouped or proteins['unmatched_faa_ids']:
            proteins['status']='not_evaluable' if not grouped else 'partially_evaluated'
        for pid,segments in grouped.items():
            if any(r['line'] in invalid_lines for r in segments):
                skip('invalid_annotation');continue
            if pid not in observed:
                skip('missing_protein_in_faa');continue
            if len({r['seqid'] for r in segments})!=1 or len({r['strand'] for r in segments})!=1:
                skip('inconsistent_cds_segments');continue
            strand=segments[0]['strand']
            if strand not in ('+','-') or any(r['seqid'] not in reference or r['start']<1 or r['end']>len(reference[r['seqid']]) for r in segments):
                skip('invalid_cds_coordinates');continue
            ordered=sorted(segments,key=lambda r:r['start'],reverse=(strand=='-'))
            attrs=[r['attributes'] for r in ordered]
            if any('.' in a.get(k,'').split(',') for a in attrs for k in ('start_range','end_range')):
                skip('partial_cds_range');continue
            if any('pseudo' in a or 'transl_except' in a or 'exception' in a or a.get('partial')=='true' for a in attrs):
                skip('translation_exception_or_pseudogene');continue
            if ordered[0]['phase'] not in ('0','1','2'):
                skip('invalid_phase');continue
            if ordered[0]['phase']!='0':
                skip('partial_initial_codon');continue
            tables={a.get('transl_table','1') for a in attrs}
            if len(tables)!=1:
                skip('inconsistent_translation_table');continue
            try:
                table=int(next(iter(tables)))
                CodonTable.unambiguous_dna_by_id[table]
            except (KeyError,ValueError):
                skip('unsupported_translation_table');continue
            chunks=[]
            for r in ordered:
                fragment=reference[r['seqid']][r['start']-1:r['end']]
                chunks.append(fragment if strand=='+' else fragment.translate(_TRANS)[::-1])
            nt=''.join(chunks)[int(ordered[0]['phase']):].upper()
            if len(nt)%3:
                skip('partial_cds_frame');continue
            if any(c not in 'ACGT' for c in nt):
                skip('ambiguous_nucleotide');continue
            try:
                translated=_translate(nt,table=table,expected=observed[pid])
            except (ValueError,KeyError):
                skip('translation_failed');continue
            if 'X' in translated or 'X' in observed[pid]:
                skip('ambiguous_protein');continue
            if translated==observed[pid]:
                if '*' in translated:
                    skip('unexpected_internal_stop')
                else:
                    proteins['matched']+=1
            else:
                proteins['mismatched']+=1
                issues.append({'severity':'error','code':'PROTEIN_SEQUENCE_MISMATCH','protein_id':pid,
                               'translation_table':table})
        proteins['not_evaluable_reasons']=dict(reasons)
        if proteins['not_evaluable'] and proteins['status']=='evaluated':
            proteins['status']='partially_evaluated'
    cds_sequences={'status':'not_evaluated','matched':0,'mismatched':0,'not_evaluable':0}
    if cds is not None:
        cds_sequences={'status':'evaluated','matched':0,'mismatched':0,'not_evaluable':0}
        given={}
        for name,seq in _contigs(cds):
            key=name.split()[0]
            if key in given:
                raise ValueError(f'Duplicate CDS FASTA identifier: {key}')
            given[key]=seq
        grouped_cds=defaultdict(list)
        for r in records:
            if r['type']=='CDS':
                for parent in r['parents']:
                    if parent:grouped_cds[parent].append(r)
        for transcript,segments in grouped_cds.items():
            if any(r['line'] in invalid_lines for r in segments):
                cds_sequences['not_evaluable']+=1;continue
            if transcript not in given:
                cds_sequences['not_evaluable']+=1;continue
            if len({r['seqid'] for r in segments})!=1 or len({r['strand'] for r in segments})!=1:
                cds_sequences['not_evaluable']+=1;continue
            strand=segments[0]['strand']
            if strand not in ('+','-') or any(r['seqid'] not in reference or r['start']<1 or r['end']>len(reference[r['seqid']]) for r in segments):
                cds_sequences['not_evaluable']+=1;continue
            ordered=sorted(segments,key=lambda r:r['start'],reverse=(strand=='-'))
            pieces=[]
            for r in ordered:
                nt=reference[r['seqid']][r['start']-1:r['end']]
                pieces.append(nt if strand=='+' else nt.translate(_TRANS)[::-1])
            observed=''.join(pieces)
            if observed==given[transcript]:
                cds_sequences['matched']+=1
            else:
                cds_sequences['mismatched']+=1
                issues.append({'severity':'error','code':'CDS_SEQUENCE_MISMATCH','transcript_id':transcript})
    return {'features':len(records),'errors':sum(x['severity']=='error' for x in issues),
            'warnings':sum(x['severity']=='warning' for x in issues),
            'issues':issues,'proteins':proteins,'cds_sequences':cds_sequences,
            'limitations':'FAA concordance requires protein_id mapping, supported NCBI transl_table and unambiguous complete CDS. Special translation exceptions, pseudo/partial CDS and uncertain models are explicitly not evaluated. Initiator methionine is accepted only for valid alternative starts. CDS FASTA concordance requires exact transcript Parent IDs.'}
