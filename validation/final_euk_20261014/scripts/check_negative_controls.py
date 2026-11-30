#!/usr/bin/env python3
"""Two deterministic negative controls using full, untrimmed yeast files."""
import csv
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / 'raw'
RESULTS = ROOT / 'results'
PREFIX = 'GCF_000146045.2_R64'


def run_annotation(gff, faa, name):
    output = RESULTS / (name + '.json')
    command = [sys.executable, '-m', 'assemblytrace', 'annotation',
               '--assembly', str(RAW / (PREFIX + '_genomic.fna.gz')),
               '--gff', str(gff), '--faa', str(faa), '--output', str(output)]
    result = subprocess.run(command, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    return json.loads(output.read_text()), command


def main():
    global RAW, RESULTS
    parser=argparse.ArgumentParser()
    parser.add_argument('--raw-dir',type=Path,default=RAW)
    parser.add_argument('--results-dir',type=Path,required=True)
    parser.add_argument('--controls-dir',type=Path,required=True)
    args=parser.parse_args();RAW=args.raw_dir;RESULTS=args.results_dir
    ledger = list(csv.DictReader((RESULTS / 'independent_cds_ledger.tsv').open(), delimiter='\t'))
    selected = [next(r for r in ledger if r['strand'] == strand and r['status'] == 'matched'
                     and int(r['segments']) > 1 and r['translation_table'] == '1') for strand in '+-']
    control_dir = args.controls_dir
    control_dir.mkdir(parents=True,exist_ok=False)
    original_gff = RAW / (PREFIX + '_genomic.gff.gz')
    original_faa = RAW / (PREFIX + '_protein.faa.gz')
    # Change exactly one downstream phase in each orientation, leaving genomic
    # bases, coordinates, protein mapping and FAA untouched.
    phase_lines = {int(r['gff_lines'].split(',')[1]): r for r in selected}
    mutated_gff = control_dir / 'two_wrong_phases.gff3.gz'
    edits = []
    with gzip.open(original_gff, 'rt') as source, gzip.open(mutated_gff, 'wt') as destination:
        for n, line in enumerate(source, 1):
            if n in phase_lines:
                fields = line.rstrip('\n').split('\t')
                previous = fields[7]
                fields[7] = str((int(previous) + 1) % 3)
                edits.append({'kind': 'phase', 'line': n, 'cds_id': phase_lines[n]['cds_id'],
                              'strand': phase_lines[n]['strand'], 'before': previous, 'after': fields[7]})
                line = '\t'.join(fields) + '\n'
            destination.write(line)
    phase_result, phase_command = run_annotation(mutated_gff, original_faa, 'negative_wrong_phases')
    assert phase_result['errors'] == 2, phase_result
    assert {i['code'] for i in phase_result['issues']} == {'INCONSISTENT_CDS_PHASE'}
    assert phase_result['proteins']['matched'] == 5972
    assert phase_result['proteins']['mismatched'] == 0
    assert phase_result['proteins']['not_evaluable'] == 55
    assert phase_result['proteins']['not_evaluable_reasons']['invalid_annotation'] == 2

    # Independently alter one internal FAA residue in each selected protein.
    targets = {r['protein_id'] for r in selected}
    mutated_faa = control_dir / 'two_wrong_proteins.faa.gz'
    active_id = None
    pending = False
    with gzip.open(original_faa, 'rt') as source, gzip.open(mutated_faa, 'wt') as destination:
        for line in source:
            if line.startswith('>'):
                active_id = line[1:].split()[0]
                pending = active_id in targets
            elif pending:
                text = line.rstrip('\n')
                previous = text[5]
                replacement = 'A' if previous != 'A' else 'G'
                line = text[:5] + replacement + text[6:] + '\n'
                edits.append({'kind': 'protein_residue', 'protein_id': active_id,
                              'amino_acid_position_1based': 6, 'before': previous, 'after': replacement})
                pending = False
            destination.write(line)
    faa_result, faa_command = run_annotation(original_gff, mutated_faa, 'negative_wrong_proteins')
    assert faa_result['errors'] == 2, faa_result
    assert {i['code'] for i in faa_result['issues']} == {'PROTEIN_SEQUENCE_MISMATCH'}
    assert {i['protein_id'] for i in faa_result['issues']} == targets
    assert faa_result['proteins']['matched'] == 5972
    assert faa_result['proteins']['mismatched'] == 2
    assert faa_result['proteins']['not_evaluable'] == 53
    report = {'passed': True, 'selected_cds_ids': [r['cds_id'] for r in selected],
              'edits': edits, 'phase_command': phase_command, 'faa_command': faa_command,
              'phase_check': phase_result['proteins'], 'protein_check': faa_result['proteins']}
    (RESULTS / 'negative_controls_summary.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
