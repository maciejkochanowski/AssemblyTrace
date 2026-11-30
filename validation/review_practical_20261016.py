"""Additional black-box review cases, independent of the shipped test suite.

Writes only fresh synthetic inputs/results. A FAIL records a counterexample;
it never modifies the installed auditor or conceals the existing test result.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    inputs = out / 'wejścia ze spacją'; inputs.mkdir()
    results = []

    def put(name, value):
        path = inputs / name
        path.write_text(value, encoding='utf-8')
        return path

    def run(name, argv, expected, verify, reason):
        destination = out / (name + '.json')
        command = [sys.executable, '-m', 'assemblytrace', *map(str, argv), '--output', str(destination)]
        result = subprocess.run(command, capture_output=True, text=True)
        (out / (name + '.stdout.log')).write_text(result.stdout)
        (out / (name + '.stderr.log')).write_text(result.stderr)
        data = json.loads(destination.read_text()) if destination.exists() else None
        ok = verify(result.returncode, data)
        results.append(dict(case=name, status='PASS' if ok else 'FAIL', expected=expected,
                            reason=reason, command=command, exit_code=result.returncode,
                            observed=data, output_exists=destination.exists()))

    ref = put('genom źródłowy.fa', '>ctg description\r\nacgtacga\r\n')
    same = inputs / 'ten sam genom.fa.gz'
    with gzip.open(same, 'wt') as handle:
        handle.write('>renamed\nTCGTACGT\n')
    run('unicode_spaces_gzip_reverse_complement', ['identity', ref, same],
        'equivalent sequences, different bytes',
        lambda code, r: code == 0 and r['sequence_equivalent'] and not r['byte_identical'],
        'Normal filenames, CRLF/lowercase and compressed FASTA must remain usable.')
    run('legacy_positional_identity', [ref, same], 'equivalent sequences',
        lambda code, r: code == 0 and r['sequence_equivalent'],
        'The documented legacy syntax must still execute.')
    damaged = inputs / 'damaged.fa.gz'; damaged.write_bytes(same.read_bytes()[:-8])
    run('truncated_gzip_fasta', ['identity', ref, damaged], 'exit 2, no new output',
        lambda code, r: code == 2 and r is None,
        'A truncated compressed input must not produce a normal result.')

    empty1 = put('empty1.fa', '')
    empty2 = put('empty2.fa', '# no FASTA records\n')
    empty3 = put('empty3.fa', '\n\n')
    run('empty_identity_control', ['identity', empty1, empty3], 'exit 2, no new output',
        lambda code, r: code == 2 and r is None,
        'Identity already rejects zero FASTA records; this is a positive rejection control.')
    run('empty_changes_both_inputs', ['changes', empty1, empty3], 'exit 2, no new output',
        lambda code, r: code == 2 and r is None,
        'Two zero-record FASTAs must not look like a successfully completed no-change comparison.')
    run('invalid_fasta_control', ['changes', empty2, ref], 'exit 2, no new output',
        lambda code, r: code == 2 and r is None,
        'Control: malformed nonempty FASTA is already rejected.')

    def annotation(name, nt, protein, expected_match, note):
        fasta = put(name + '.fa', '>ctg\n' + nt + '\n')
        gff = put(name + '.gff3', '##gff-version 3\n'
                  + f'ctg\t.\tgene\t1\t{len(nt)}\t.\t+\t.\tID=g\n'
                  + f'ctg\t.\tCDS\t1\t{len(nt)}\t.\t+\t0\tID=c;Parent=g;protein_id=p;transl_table=11\n')
        faa = put(name + '.faa', '>p\n' + protein + '\n')
        if expected_match:
            check = lambda code, r: code == 0 and r['errors'] == 0 and r['proteins']['matched'] == 1
            expected = 'one protein concordance match'
        else:
            check = lambda code, r: code == 2 or (r is not None and r['proteins']['matched'] == 0)
            expected = 'no protein concordance match (mismatch, exclusion or controlled error)'
        run(name, ['annotation', '--assembly', fasta, '--gff', gff, '--faa', faa], expected, check, note)

    annotation('single_terminal_stop_control', 'ATGAAATAA', 'MK', True,
               'A conventional single terminal stop omitted from FAA is acceptable.')
    annotation('faa_single_terminal_stop_control', 'ATGAAATAA', 'MK*', True,
               'A single terminal FAA stop marker is a conventional representation.')
    annotation('internal_stop_control', 'ATGTAAGCTTAA', 'MA', False,
               'An internal translated stop must not disappear from concordance.')
    annotation('two_terminal_stop_codons', 'ATGTAATAA', 'M', False,
               'Translation is M**. Removing one terminal stop still leaves M*, not M; this is file concordance, not gene-function validation.')
    annotation('multiple_faa_terminal_markers', 'ATGAAATAA', 'MK**', False,
               'Removing an optional single terminal marker must not silently remove every stop from the supplied protein.')

    manifest = {str(p.relative_to(inputs)): {'bytes': p.stat().st_size,
                 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
                for p in inputs.iterdir() if p.is_file()}
    (out / 'INPUT_MANIFEST.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + '\n')
    report = dict(status='PASS' if all(x['status'] == 'PASS' for x in results) else 'COUNTEREXAMPLES_FOUND',
                  cases=len(results), passed=sum(x['status'] == 'PASS' for x in results),
                  failed=sum(x['status'] == 'FAIL' for x in results), results=results)
    (out / 'review_results.json').write_text(json.dumps(report, indent=2, ensure_ascii=False) + '\n')
    print(json.dumps({k: report[k] for k in ('status', 'cases', 'passed', 'failed')}, indent=2))
    return int(report['failed'] != 0)


if __name__ == '__main__':
    raise SystemExit(main())
