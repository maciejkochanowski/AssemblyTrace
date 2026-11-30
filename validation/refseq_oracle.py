"""Validation-only strict full-CDS oracle; own GFF parsing, shared Biopython backend.

A strict oracle can exclude a model the auditor compares. This is independent
file concordance evidence, not experimental validation of gene function.
"""
from collections import Counter
import gzip
from pathlib import Path
from urllib.parse import unquote
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data.CodonTable import TranslationError


def read_text(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        return handle.read()


def read_fasta(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        yield from SeqIO.parse(handle, 'fasta')


def independent_inventory(fa, gff, faa):
    refs = {r.id: str(r.seq).upper() for r in read_fasta(fa)}
    proteins = {r.id: (str(r.seq).upper()[:-1] if str(r.seq).endswith('*') else str(r.seq).upper()) for r in read_fasta(faa)}
    rows = []; grouped = {}
    for lineno, line in enumerate(read_text(gff).splitlines(), 1):
        if line.startswith('>'): break
        if not line or line.startswith('#'): continue
        p = line.split('\t')
        a = {unquote(k): unquote(v) for k, v in (f.split('=', 1) for f in p[8].split(';') if '=' in f)}
        rows.append((p, a))
        if p[2] != 'CDS': continue
        if a.get('protein_id'): key = ('protein', a['protein_id'])
        elif a.get('ID'): key = ('id', a['ID'])
        elif a.get('Parent'): key = ('parent', p[0], p[6], tuple(sorted(a['Parent'].split(','))))
        else: key = ('line', lineno)
        grouped.setdefault(key, []).append((p, a))
    counts = Counter(); reasons = Counter(); table = []
    for key, segments in grouped.items():
        pid = key[1] if key[0] == 'protein' else None
        reason = None
        if pid is None: reason = 'missing_protein_id'
        elif pid not in proteins: reason = 'missing_protein_in_faa'
        elif any(any(k in a for k in ('pseudo', 'exception', 'transl_except')) for p, a in segments): reason = 'translation_exception_or_pseudogene'
        elif any(a.get('partial') == 'true' or 'start_range' in a or 'end_range' in a for p,a in segments): reason = 'partial_model'
        elif len(segments) != 1: reason = 'multipart_not_supported_by_strict_oracle'
        elif segments[0][0][7] != '0': reason = 'nonzero_or_invalid_phase'
        elif segments[0][0][6] not in ('+', '-'): reason = 'invalid_strand'
        elif segments[0][0][0] not in refs: reason = 'missing_reference'
        elif not (1 <= int(segments[0][0][3]) <= int(segments[0][0][4]) <= len(refs[segments[0][0][0]])): reason = 'invalid_coordinates'
        else:
            p, a = segments[0]
            nt = Seq(refs[p[0]][int(p[3])-1:int(p[4])])
            if p[6] == '-': nt = nt.reverse_complement()
            try: aa = str(nt.translate(table=int(a.get('transl_table', 1)), cds=True))
            except (ValueError, KeyError, TranslationError): reason = 'strict_translation_failed'
        state = 'NOT_EVALUABLE' if reason else ('PASS' if aa == proteins[pid] else 'FAIL')
        counts[state] += 1
        if reason: reasons[reason] += 1
        table.append({'group': list(key), 'protein_id': pid, 'state': state, 'exclusion_reason': reason})
    return {'features': len(rows), 'feature_types': dict(Counter(p[2] for p,a in rows)),
            'groups': len(grouped), 'mapped_groups': sum(k[0]=='protein' for k in grouped),
            'cds_without_protein_id': sum(p[2]=='CDS' and not a.get('protein_id') for p,a in rows),
            'faa_records': len(proteins), 'protein_states': dict(counts),
            'exclusion_reasons': dict(reasons), 'per_protein': table}

