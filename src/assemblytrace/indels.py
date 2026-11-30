"""Reference-anchored equivalence classes for simple indels in tandem repeats.

Coordinates follow AssemblyTrace: INS ref_pos is the number of reference bases
preceding the insertion (0 allowed); DEL ref_pos is a 1-based deleted start.
Normalisation establishes sequence equivalence, not biological truth.
"""

DNA = frozenset('ACGTN')


def canonical_indel(variant, reference, *, max_shift=4096):
    """Return leftmost equivalent indel, its positional span, or a reason.

    The reference is a single contig, not a FASTA path. Repeated shifts rotate
    the allele to preserve the actual alternate haplotype. Fail closed if the
    repeat extends beyond the configured finite normalization window.
    """
    kind = variant.get('type')
    if kind not in ('INS', 'DEL'):
        raise ValueError('canonical_indel supports INS and DEL only')
    refseq = reference.upper()
    pos = variant.get('ref_pos')
    allele = str(variant.get('alt' if kind == 'INS' else 'ref', '')).upper()
    if not isinstance(pos, int) or not allele or set(allele) - DNA:
        return {'status': 'invalid_allele_or_position'}
    if kind == 'INS':
        if not 0 <= pos <= len(refseq) or variant.get('ref', ''):
            return {'status': 'reference_mismatch'}
    else:
        if pos < 1 or pos - 1 + len(allele) > len(refseq) or refseq[pos-1:pos-1+len(allele)] != allele or variant.get('alt', ''):
            return {'status': 'reference_mismatch'}
    left, seq = pos, allele
    shifts = 0
    while (left > (0 if kind == 'INS' else 1)
           and refseq[left-1 if kind == 'INS' else left-2] == seq[-1]):
        if shifts >= max_shift:
            return {'status': 'repeat_span_exceeds_limit', 'max_shift': max_shift}
        left -= 1
        seq = seq[-1] + seq[:-1]
        shifts += 1
    right, rotated = left, seq
    while True:
        next_base = right if kind == 'INS' else right - 1 + len(rotated)
        if next_base >= len(refseq) or refseq[next_base] != rotated[0]:
            break
        if right - left >= max_shift:
            return {'status': 'repeat_span_exceeds_limit', 'max_shift': max_shift}
        right += 1
        rotated = rotated[1:] + rotated[0]
    return {'status': 'normalized', 'type': kind, 'ref_pos': left,
            'ref': seq if kind == 'DEL' else '',
            'alt': seq if kind == 'INS' else '',
            'equivalent_start': left, 'equivalent_end': right,
            'repeat_ambiguous': left != right,
            'coordinate_convention': 'INS after base; DEL first deleted base (1-based)'}


def normalized_key(variant, reference):
    c = canonical_indel(variant, reference)
    if c['status'] != 'normalized':
        return None
    return (c['type'], c['ref_pos'], c['ref'], c['alt'])


def normalize_variants(variants, reference):
    """Normalize indels in a JSON-compatible variant collection.

    This is a representation normalization, NOT a variant caller and not
    independent proof of a change. Unsupported or ambiguous cases are retained
    as explicit unresolved records rather than silently discarded.
    """
    from .core import _contigs
    targets={v.get('contig') for v in variants if v.get('type') in ('INS','DEL')}
    sequences={}
    for header,seq in _contigs(reference):
        name=header.split()[0]
        if name in targets:
            if name in sequences:raise ValueError(f'Duplicate reference contig: {name}')
            sequences[name]=seq.upper()
    normalized=[];unresolved=[]
    for i,v in enumerate(variants):
        if v.get('type') not in ('INS','DEL'):
            normalized.append({**v,'normalization':'not_applicable'});continue
        if v.get('contig') not in sequences:
            unresolved.append({'index':i,'reason':'reference_contig_missing','variant':v});continue
        result=canonical_indel(v,sequences[v['contig']])
        if result['status']!='normalized':
            unresolved.append({'index':i,'reason':result['status'],'variant':v});continue
        normalized.append({**v,'original_ref_pos':v['ref_pos'],
                           'original_ref':v.get('ref',''),'original_alt':v.get('alt',''),
                           **result,'normalization':'reference_left_normalized'})
    return {'variants':normalized,'unresolved':unresolved,
            'reference':str(reference),'limitations':
            'Normalization identifies equivalent local indel haplotypes within 4096 shifts; '
            'it does not establish that a variant is biologically real.'}
