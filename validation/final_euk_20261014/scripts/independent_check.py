#!/usr/bin/env python3
"""Independent full-reference GFF3/FASTA/FAA check, using only Python stdlib.

No AssemblyTrace or BioPython imports. This is an independently implemented
parser, strand extraction, phase check, and codon lookup, not an independent
biological annotation. NCBI's published FAA is the comparison reference.
Genetic codes 1 and 3 are transcribed from NCBI's genetic-code definitions:
https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
import platform
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
PREFIX = ROOT / 'raw' / 'GCF_000146045.2_R64'
# Column ordering follows NCBI Base1/Base2/Base3, including stop as '*'.
CODON_ORDER = [''.join(c) for c in product('TCAG', repeat=3)]
TABLES = {
    1: dict(zip(CODON_ORDER, 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')),
    3: dict(zip(CODON_ORDER, 'FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG')),
}
STARTS = {1: {'ATG', 'TTG', 'CTG'}, 3: {'ATG', 'ATA', 'GTG'}}
COMPLEMENT = dict(zip('ACGT', 'TGCA'))


def read_fasta(path):
    result = {}
    with gzip.open(path, 'rt') as source:
        key = None
        for raw in source:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                key = line[1:].split()[0]
                assert key not in result, ('duplicate FASTA ID', key)
                result[key] = []
            else:
                assert key is not None
                result[key].append(line.upper())
    return {k: ''.join(v) for k, v in result.items()}


def read_gff(path):
    result = []
    directives = []
    with gzip.open(path, 'rt') as source:
        for line_number, line in enumerate(source, 1):
            if line.startswith('#'):
                directives.append(line.rstrip())
                continue
            if not line.strip():
                continue
            fields = next(csv.reader([line], delimiter='\t', quoting=csv.QUOTE_NONE))
            assert len(fields) == 9, line_number
            attributes = {}
            parents = []
            for item in fields[8].split(';'):
                if item == '.':
                    continue
                key, value = item.split('=', 1)
                if key == 'Parent':
                    parents = [unquote(x) for x in value.split(',')]
                attributes[unquote(key)] = unquote(value)
            result.append({'line': line_number, 'contig': unquote(fields[0]),
                           'kind': fields[2], 'start': int(fields[3]), 'end': int(fields[4]),
                           'strand': fields[6], 'phase': fields[7],
                           'attributes': attributes, 'parents': parents})
    return result, directives


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--assemblytrace-json', type=Path)
    parser.add_argument('--raw-dir', type=Path, default=ROOT/'raw')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    PREFIX=args.raw_dir/'GCF_000146045.2_R64'
    dna = read_fasta(str(PREFIX) + '_genomic.fna.gz')
    proteins = read_fasta(str(PREFIX) + '_protein.faa.gz')
    features, directives = read_gff(str(PREFIX) + '_genomic.gff.gz')
    features_by_id = defaultdict(list)
    cds_by_id = defaultdict(list)
    structural_errors = []
    for row in features:
        ident = row['attributes'].get('ID')
        if ident:
            features_by_id[ident].append(row)
        if row['kind'] == 'CDS':
            assert ident, ('unidentified CDS outside this validator scope', row['line'])
            cds_by_id[ident].append(row)
        if row['contig'] not in dna or not 1 <= row['start'] <= row['end'] <= len(dna.get(row['contig'], '')):
            structural_errors.append({'line': row['line'], 'reason': 'bounds_or_contig'})
    for row in features:
        for parent in row['parents']:
            targets = features_by_id.get(parent, [])
            if not targets:
                structural_errors.append({'line': row['line'], 'reason': 'missing_parent'})
            elif not any(p['contig'] == row['contig'] and p['start'] <= row['start'] <= row['end'] <= p['end']
                         and (p['strand'] not in '+-' or row['strand'] not in '+-' or p['strand'] == row['strand'])
                         for p in targets):
                structural_errors.append({'line': row['line'], 'reason': 'parent_disagrees'})

    ledger = []
    phase_checks = []
    pid_to_cds = defaultdict(list)
    all_feature_ids_unique_or_multipart_cds = True
    for ident, rows in features_by_id.items():
        if len(rows) > 1 and not all(x['kind'] == 'CDS' for x in rows):
            all_feature_ids_unique_or_multipart_cds = False
    for ident, rows in sorted(cds_by_id.items()):
        assert len({(r['contig'], r['strand']) for r in rows}) == 1
        assert len({r['attributes'].get('protein_id', '') for r in rows}) == 1
        assert len({tuple(r['parents']) for r in rows}) == 1
        assert len({(r['start'], r['end']) for r in rows}) == len(rows)
        negative = rows[0]['strand'] == '-'
        assert rows[0]['strand'] in '+-'
        rows.sort(key=lambda r: r['start'], reverse=negative)
        attrs = [r['attributes'] for r in rows]
        pid = attrs[0].get('protein_id', '')
        if pid:
            pid_to_cds[pid].append(ident)
        lengths = [r['end'] - r['start'] + 1 for r in rows]
        phases = [int(r['phase']) for r in rows]
        phase_ok = True
        for j in range(1, len(rows)):
            # Independently derive the offset of the next full codon from the
            # cumulative number of coding bases in preceding segments.
            expected = (phases[0] - sum(lengths[:j])) % 3
            passed = phases[j] == expected
            phase_ok &= passed
            phase_checks.append({'cds_id': ident, 'line': rows[j]['line'],
                                 'observed': phases[j], 'expected': expected, 'passed': passed})
        exception = ';'.join(sorted({a.get('exception', '') for a in attrs} - {''}))
        pseudo = any(a.get('pseudo') == 'true' or 'pseudogene' in a for a in attrs)
        table_values = {a.get('transl_table', '1') for a in attrs}
        assert len(table_values) == 1
        table = int(next(iter(table_values)))
        reason = ''
        if not pid:
            reason = 'missing_protein_id'
        elif pid not in proteins:
            reason = 'missing_protein_in_faa'
        elif exception or pseudo or any('transl_except' in a for a in attrs):
            reason = 'translation_exception_or_pseudogene'
        elif any(a.get('partial') == 'true' or any('.' in a.get(k, '').split(',') for k in ('start_range', 'end_range')) for a in attrs):
            reason = 'partial_cds'
        elif phases[0] != 0:
            reason = 'partial_initial_codon'
        elif not phase_ok:
            reason = 'inconsistent_cds_phase'
        elif table not in TABLES:
            reason = 'unsupported_translation_table'

        fragments = []
        for row in rows:
            fragment = dna[row['contig']][row['start'] - 1:row['end']]
            if negative:
                fragment = ''.join(COMPLEMENT.get(base, 'N') for base in reversed(fragment))
            fragments.append(fragment)
        nt = ''.join(fragments)[phases[0]:]
        if not reason and (len(nt) % 3 or not set(nt) <= set('ACGT')):
            reason = 'partial_frame_or_ambiguous_nucleotide'
        if not reason and (nt[:3] not in STARTS[table] or TABLES[table][nt[-3:]] != '*'):
            reason = 'incomplete_start_or_stop'
        translated = ''
        status = 'not_evaluable' if reason else 'matched'
        if not reason:
            codons = [nt[i:i+3] for i in range(0, len(nt), 3)]
            amino_acids = [TABLES[table][codon] for codon in codons]
            amino_acids[0] = 'M'
            # Require exactly one terminal stop and no premature stops.
            if '*' in amino_acids[:-1]:
                status = 'mismatched'
                reason = 'premature_stop'
            translated = ''.join(amino_acids[:-1])
            if translated != proteins[pid].removesuffix('*'):
                status = 'mismatched'
                reason = reason or 'protein_sequence_mismatch'
        gaps = [(rows[j]['start'] - rows[j-1]['end'] - 1) if not negative
                else (rows[j-1]['start'] - rows[j]['end'] - 1)
                for j in range(1, len(rows))]
        ledger.append({'cds_id': ident, 'protein_id': pid, 'contig': rows[0]['contig'],
                       'strand': rows[0]['strand'], 'segments': len(rows),
                       'phases': ','.join(map(str, phases)), 'phase_ok': phase_ok,
                       'gaps_in_bases': ','.join(map(str, gaps)), 'translation_table': table,
                       'status': status, 'reason': reason, 'exception': exception, 'pseudo': pseudo,
                       'nucleotide_length': len(nt), 'start_codon': nt[:3], 'stop_codon': nt[-3:],
                       'faa_length': len(proteins.get(pid, '')), 'translated_length': len(translated),
                       'translated_sha256': hashlib.sha256(translated.encode()).hexdigest() if translated else '',
                       'gff_lines': ','.join(str(r['line']) for r in rows)})

    # This reference has a one-to-one CDS-feature-ID/protein-ID mapping wherever
    # a protein ID exists. It is not assumed to hold for other organisms.
    assert all(len(ids) == 1 for ids in pid_to_cds.values())
    unmatched_faa = sorted(set(proteins) - set(pid_to_cds))
    multipart = [r for r in ledger if r['segments'] > 1]
    accepted = [r for r in ledger if r['status'] == 'matched']
    summary = {
        'validator': 'independent_check.py; Python standard library only; no shared parsing or translation library',
        'python': platform.python_version(), 'assembly': 'GCF_000146045.2',
        'annotation_directives': [d for d in directives if d.startswith('#!')],
        'genome_contigs': len(dna), 'genome_bases': sum(map(len, dna.values())),
        'feature_count': len(features), 'feature_types': dict(Counter(r['kind'] for r in features)),
        'structural_errors': structural_errors,
        'feature_ids_unique_or_multipart_cds': all_feature_ids_unique_or_multipart_cds,
        'cds_rows': sum(len(rows) for rows in cds_by_id.values()),
        'cds_feature_groups': len(cds_by_id), 'protein_id_groups': len(pid_to_cds),
        'faa_records': len(proteins), 'unmatched_faa_ids': unmatched_faa,
        'status_counts': dict(Counter(r['status'] for r in ledger)),
        'exclusion_reasons': dict(Counter(r['reason'] for r in ledger if r['status'] == 'not_evaluable')),
        'multipart_groups': len(multipart),
        'multipart_segment_distribution': dict(Counter(r['segments'] for r in multipart)),
        'multipart_status_counts': dict(Counter(r['status'] for r in multipart)),
        'multipart_by_strand_and_status': dict(Counter(r['strand'] + ':' + r['status'] for r in multipart)),
        'multipart_matched_groups_with_positive_gaps': sum(r['status'] == 'matched' and all(int(g) > 0 for g in r['gaps_in_bases'].split(',')) for r in multipart),
        'phase_boundaries_checked': len(phase_checks),
        'phase_boundary_errors': sum(not r['passed'] for r in phase_checks),
        'cds_phase_counts': dict(Counter(r['phase'] for r in features if r['kind'] == 'CDS')),
        'accepted_translation_tables': dict(Counter(r['translation_table'] for r in accepted)),
        'accepted_strands': dict(Counter(r['strand'] for r in accepted)),
        'all_accepted_start_stop_complete': all(r['start_codon'] in STARTS[r['translation_table']] and TABLES[r['translation_table']][r['stop_codon']] == '*' for r in accepted),
        'excluded_groups': [{k:r[k] for k in ('cds_id', 'protein_id', 'segments', 'reason', 'exception', 'pseudo')} for r in ledger if r['status'] == 'not_evaluable'],
    }
    if args.assemblytrace_json:
        actual = json.loads(args.assemblytrace_json.read_text())
        agreement = {
            'feature_count': actual['features'] == len(features),
            'matched': actual['proteins']['matched'] == summary['status_counts'].get('matched', 0),
            'mismatched': actual['proteins']['mismatched'] == summary['status_counts'].get('mismatched', 0),
            'not_evaluable': actual['proteins']['not_evaluable'] == summary['status_counts'].get('not_evaluable', 0) + len(unmatched_faa),
            'unmatched_faa': actual['proteins']['unmatched_faa_ids'] == unmatched_faa,
            'zero_structural_errors': actual['errors'] == len(structural_errors) == 0,
        }
        summary['assemblytrace_agreement'] = agreement
        summary['all_aggregate_checks_agree'] = all(agreement.values())
    results = args.out
    results.mkdir(parents=True,exist_ok=True)
    with (results / 'independent_cds_ledger.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(ledger[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(ledger)
    (results / 'independent_phase_checks.json').write_text(json.dumps(phase_checks, indent=2) + '\n')
    (results / 'independent_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k:v for k,v in summary.items() if k != 'excluded_groups'}, indent=2))
    assert not structural_errors and not summary['phase_boundary_errors']
    assert summary['status_counts'].get('mismatched', 0) == 0
    assert summary.get('all_aggregate_checks_agree', True)


if __name__ == '__main__':
    main()
