"""Variant collections for ``normalize-indels`` and ``read-evidence``.

Two inputs are accepted: the AssemblyTrace JSON list (a list, or an object
with a ``variants`` list) and VCF (plain or gzip). VCF records are converted
to the internal convention: a simple SNV keeps its position; an insertion
whose REF is the single anchor base becomes INS anchored after that base; a
deletion whose ALT is the single anchor base becomes DEL starting at the
base after the anchor. Multi-allelic records are split; other records are
retained with their original VCF type so they stay reportable as not
evaluated.

Biological representations outside the supported SNV/simple-indel subset
remain reportable as not evaluated. This validates shape and coordinate
types, without claiming that alleles or reference coordinates are
biologically valid.
"""
import gzip
import json
from pathlib import Path


def _vcf_lines(path):
    with open(path, 'rb') as raw:                     # gzip or BGZF by content (.vcf.gz, .vcf.bgz)
        gz = raw.read(2) == b'\x1f\x8b'
    opener = gzip.open if gz else open
    with opener(path, 'rt', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            yield line.rstrip('\n').split('\t')


def load_vcf(path):
    variants = []
    for n, f in enumerate(_vcf_lines(path), 1):
        if len(f) < 5:
            raise ValueError(f'VCF record {n}: fewer than five columns')
        contig, pos0, ref0 = f[0], int(f[1]), f[3].upper()
        for alt in f[4].upper().split(','):
            if alt in ('.', '*') or alt.startswith('<') or any(c not in 'ACGTN' for c in alt + ref0):
                variants.append({'type': 'VCF_' + ('SYMBOLIC' if alt.startswith('<') else 'OTHER'),
                                 'contig': contig, 'ref_pos': pos0, 'ref': ref0, 'alt': alt, 'vcf_id': f[2]})
                continue
            # a split multi-allelic record keeps the padding of the longest allele: trim it per ALT
            # (VCF 4.3 5.1.3: TCG -> TG,T,TCAG is a deletion of C, of CG and an insertion of A)
            ref, pos = ref0, pos0
            while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
                ref, alt = ref[:-1], alt[:-1]
            while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0] and (len(ref) > 2 or len(alt) > 2) \
                    and ref[1] == alt[1]:
                ref, alt, pos = ref[1:], alt[1:], pos + 1
            if len(ref) == 1 and len(alt) == 1:
                variants.append({'type': 'SNV', 'contig': contig, 'ref_pos': pos, 'ref': ref, 'alt': alt, 'vcf_id': f[2]})
            elif len(ref) == 1 and alt.startswith(ref):
                variants.append({'type': 'INS', 'contig': contig, 'ref_pos': pos, 'ref': '', 'alt': alt[1:], 'vcf_id': f[2],
                                 'coordinate_convention': 'insertion_after_ref_pos; 0 denotes before first base'})
            elif len(alt) == 1 and ref.startswith(alt):
                variants.append({'type': 'DEL', 'contig': contig, 'ref_pos': pos + 1, 'ref': ref[1:], 'alt': '', 'vcf_id': f[2]})
            else:
                variants.append({'type': 'COMPLEX', 'contig': contig, 'ref_pos': pos, 'ref': ref, 'alt': alt, 'vcf_id': f[2]})
    return variants


def load_variants(path):
    """Read a JSON variant list, an object with a ``variants`` list, or a VCF.

    Each record requires string type/contig/ref/alt and integer ref_pos. INS
    uses an insertion-after anchor (zero allowed); other positions are 1-based.
    Extra fields and unsupported biological variant types are retained.
    """
    low = str(path).lower()
    if low.endswith(('.vcf', '.vcf.gz', '.vcf.bgz')):
        return load_vcf(path)
    data=json.loads(Path(path).read_text(encoding='utf-8'))
    variants=data.get('variants') if isinstance(data,dict) else data
    if not isinstance(variants,list):
        raise ValueError('Variant JSON must be a list or an object with a variants list')
    for index,variant in enumerate(variants):
        prefix=f'Variant {index+1}'
        if not isinstance(variant,dict):
            raise ValueError(f'{prefix} must be an object')
        for key in ('type','contig','ref','alt'):
            if not isinstance(variant.get(key),str):
                raise ValueError(f'{prefix} requires string {key}')
        if not variant['type'] or not variant['contig']:
            raise ValueError(f'{prefix} type and contig must be nonempty strings')
        pos=variant.get('ref_pos')
        minimum=0 if variant['type']=='INS' else 1
        if isinstance(pos,bool) or not isinstance(pos,int) or pos<minimum:
            raise ValueError(f'{prefix} ref_pos must be an integer >= {minimum}')
    return variants
