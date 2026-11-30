"""Rerunnable project artifact acceptance; no biological truth or generation claims.

Usage: python validation/validate_project_acceptance.py --inputs project_inputs.json --out NEW_DIR
The selected interpreter must have AssemblyTrace and Biopython installed. Each child
runs outside the source tree; final-package validation can select its own interpreter.
"""
from __future__ import annotations
import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile

HERE = Path(__file__).resolve().parent


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n')


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_header_copy(source, destination):
    """Publish a complete transformed copy once, avoiding visible partial files."""
    destination = Path(destination)
    temporary = None
    records = 0; bases = 0
    try:
        with Path(source).open() as src, tempfile.NamedTemporaryFile(
                mode='w', dir=destination.parent, suffix='.tmp', delete=False) as dest:
            temporary = Path(dest.name)
            for line in src:
                if line.startswith('>'):
                    records += 1; dest.write('>audit_header_' + str(records) + '\n')
                else:
                    bases += len(line.strip()); dest.write(line)
            dest.flush(); os.fsync(dest.fileno())
        os.replace(temporary, destination)
        return {'records': records, 'bases': bases}
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def inventory(manifest):
    """Hash first: historical sequence-count expectations are gated on these bytes."""
    records = []
    seen = set()
    for item in manifest['artifacts']:
        if item['id'] in seen:
            raise ValueError('Duplicate artifact ID: ' + item['id'])
        seen.add(item['id'])
        path = Path(item['path']).resolve()
        present = path.is_file()
        observed = sha256(path) if present else None
        good = present and observed == item['sha256'] and path.stat().st_size == item['size_bytes']
        records.append({**item, 'path': str(path), 'present': present,
                        'observed_sha256': observed, 'integrity': 'verified' if good else 'conflict'})
    return records


def child(command, out, name):
    """Measure this child with wait4, never the cumulative RUSAGE_CHILDREN maximum."""
    stdout = out / (name + '.stdout.log')
    stderr = out / (name + '.stderr.log')
    start = time.monotonic()
    usage = None
    with stdout.open('wb') as so, stderr.open('wb') as se:
        proc = subprocess.Popen(command, cwd=out, stdout=so, stderr=se)
        if hasattr(os, 'wait4'):
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        else:                                      # Windows: no per-child resource usage
            proc.wait()
    record = {'name': name, 'argv': list(map(str, command)), 'cwd': str(out),
              'exit_code': proc.returncode, 'wall_seconds': time.monotonic() - start,
              'user_seconds': usage.ru_utime if usage else None, 'system_seconds': usage.ru_stime if usage else None,
              'max_rss_kib': usage.ru_maxrss if usage else None,
              'resource_method': 'os.wait4 per child (Linux KiB)' if usage else 'not measured on this platform',
              'stdout': str(stdout), 'stderr': str(stderr)}
    dump(out / (name + '.command.json'), record)
    return record


def worker(kind, paths, output):
    import assemblytrace
    if kind == 'environment':
        import Bio
        package_root = Path(assemblytrace.__file__).resolve().parent
        modules = [{'module': str(p.relative_to(package_root)), 'sha256': sha256(p)}
                   for p in sorted(package_root.rglob('*.py'))]
        package_digest = hashlib.sha256()
        for item in modules:
            package_digest.update((item['module'] + ':' + item['sha256'] + '\n').encode())
        result = {'python': sys.executable, 'python_version': sys.version,
                  'assemblytrace_version': assemblytrace.__version__,
                  'assemblytrace_file': assemblytrace.__file__, 'biopython_version': Bio.__version__,
                  'assemblytrace_code_sha256': package_digest.hexdigest(), 'assemblytrace_module_hashes': modules,
                  'recorded_utc': datetime.now(timezone.utc).isoformat()}
    elif kind == 'comparison':
        spec = importlib.util.spec_from_file_location('existing_validate_real', HERE / 'validate_real.py')
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        result, _ = module.validate_real(*paths)
        result['scope'] = 'Existing validate_real exact-content comparison only; spike-ins not run.'
    elif kind == 'annotation_inventory':
        from Bio import SeqIO
        fa, gff, cds = paths
        lengths = {r.id: len(r.seq) for r in SeqIO.parse(fa, 'fasta')}
        types = Counter(); seqids = set(); rows = 0; invalid_bounds = 0; malformed = 0
        with open(gff) as handle:
            for line in handle:
                if not line.strip() or line.startswith('#'): continue
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 9:
                    malformed += 1; continue
                rows += 1; seqids.add(fields[0]); types[fields[2]] += 1
                if fields[0] in lengths:
                    invalid_bounds += not (1 <= int(fields[3]) <= int(fields[4]) <= lengths[fields[0]])
        cds_count = 0; cds_bp = 0; cds_ids = set(); duplicate_cds_ids = 0
        for r in SeqIO.parse(cds, 'fasta'):
            cds_count += 1; cds_bp += len(r.seq); duplicate_cds_ids += r.id in cds_ids; cds_ids.add(r.id)
        result = {'method': 'Independent Biopython FASTA lengths plus direct nine-column GFF inventory',
                  'gff_feature_rows': rows, 'feature_types': dict(types), 'gff_seqids': len(seqids),
                  'seqids_missing_from_assembly': sorted(seqids - lengths.keys()),
                  'invalid_coordinate_rows': invalid_bounds, 'malformed_rows': malformed,
                  'cds_records': cds_count, 'cds_total_bp': cds_bp, 'duplicate_cds_ids': duplicate_cds_ids,
                  'scope': 'Artifact inventory and coordinate consistency; no biological validation or sequence design.'}
    elif kind == 'auxiliary_inventory':
        longest, full_table = paths
        rows = 0; seqids = set(); types = Counter()
        with open(longest) as handle:
            for line in handle:
                if line.strip() and not line.startswith('#'):
                    fields = line.rstrip('\n').split('\t')
                    if len(fields) != 9:
                        raise ValueError('Malformed longest-isoform GFF row')
                    rows += 1; seqids.add(fields[0]); types[fields[2]] += 1
        groups = set(); states = Counter(); table_rows = 0
        with open(full_table) as handle:
            for line in handle:
                if line.strip() and not line.startswith('#'):
                    fields = line.rstrip('\n').split('\t')
                    table_rows += 1; groups.add(fields[0]); states[fields[1]] += 1
        result = {'longest_isoform_gff': {'feature_rows': rows, 'seqids': len(seqids), 'feature_types': dict(types)},
                  'annotation_busco_table': {'rows': table_rows, 'unique_busco_groups': len(groups), 'row_status_counts': dict(states)},
                  'scope': 'Direct file inventories; reporting a BUSCO row is not verification of its biological prediction or assembly input binding.'}
    else:
        raise ValueError(kind)
    dump(output, result)


def run(inputs, out):
    manifest = json.loads(inputs.read_text())
    if manifest.get('schema') != 'assemblytrace.project_inputs.v1':
        raise ValueError('Unsupported project inputs schema')
    if out.exists():
        raise ValueError('Output directory must be new: ' + str(out))
    records = inventory(manifest)
    if any(Path(r['path']).is_relative_to(out.resolve()) for r in records):
        raise ValueError('Output directory contains an input')
    out.mkdir(parents=True)
    dump(out / 'input_inventory.json', records)
    shutil.copyfile(inputs, out / 'project_inputs.json')
    dump(out / 'validation_code_hashes.json', [{'path': str(p), 'sha256': sha256(p)} for p in
         (Path(__file__).resolve(), HERE / 'validate_real.py', HERE / 'independent_pseudoterranova_v061.py')])
    dump(out / 'control_expectations.json', {
        'fixed_before_commands': True,
        'baseline_snapshot': 'review; no authenticated input binding',
        'header_change': 'sequence equivalent; raw hash conflict against original snapshot; fail',
        'same_length_change': 'length equal; sequence non-equivalent; raw hash conflict; fail',
        'missing_requested_report': 'fail; REQUESTED_FILE_MISSING',
        'unlisted_report': 'review; manifest coverage not_listed',
        'changed_report_bytes': 'fail; PROVENANCE_ARTIFACT_CONFLICT',
    })
    cases = []; commands = []
    summary = {'schema': 'assemblytrace.project_acceptance.v1', 'created_utc': datetime.now(timezone.utc).isoformat(),
               'inputs_manifest_sha256': sha256(inputs), 'cases': cases, 'commands': commands,
               'missing_materials': manifest.get('missing_materials', []),
               'scope': 'Artifact identity, provenance and consistency only. Unmatched contig records are not mutation counts.'}
    if any(r['integrity'] != 'verified' for r in records):
        summary.update(status='not_reproduced', reason='Input integrity gate failed before executing comparisons', expectations_met=False)
        dump(out / 'acceptance.json', summary)
        return 2
    byid = {r['id']: r for r in records}
    def path(key): return byid[key]['path']
    def execute(name, argv):
        r = child(list(map(str, argv)), out, name); commands.append(r); dump(out / 'execution_ledger.json', commands); return r
    def work(name, kind, paths=()):
        target = out / (name + '.json')
        r = execute(name, [sys.executable, __file__, '--worker', kind, '--worker-paths', json.dumps(list(map(str, paths))), '--worker-output', target])
        if r['exit_code'] != 0: raise RuntimeError('Child failed: ' + name)
        return json.loads(target.read_text())
    def cli(name, args):
        r = execute(name, [sys.executable, '-m', 'assemblytrace', *args])
        return r
    def case(name, expected, observed, ok):
        cases.append({'case': name, 'expected': expected, 'observed': observed, 'expectation_met': bool(ok)})
        dump(out / 'case_records.json', cases)
    def audit(name, assembly, expected_status, code=None, **options):
        target = out / name
        args = ['audit', '--assembly', str(assembly), '--out-dir', str(target)]
        for key, value in options.items(): args += ['--' + key, str(value)]
        rc = cli(name, args)
        report = json.loads((target / 'audit.json').read_text())
        codes = sorted({x['code'] for x in report['issues']})
        observed = {'status': report['status'], 'issue_codes': codes, 'provenance': report['provenance'],
                    'components': report.get('components', {}), 'exit_code': rc['exit_code'], 'audit': str(target / 'audit.json')}
        ok = report['status'] == expected_status and rc['exit_code'] == (2 if expected_status == 'fail' else 0)
        if code: ok &= code in codes
        ok &= report['provenance'].get('relationship') != 'verified_input_binding'
        case(name, {'status': expected_status, 'required_code': code, 'authenticated_input_binding': False}, observed, ok)
        return report
    try:
        if 'historical_hashes' in byid:
            historic = json.loads(Path(path('historical_hashes')).read_text())
            for key, name in [('polished', '6polished.fasta.bin'), ('KO1', 'Pseudoterranova_decipiensKO1.fasta.bin'), ('later', 'Pseudoterranova_decipiens_genome.fasta.txt')]:
                reference = next(x for x in historic if x['source_filename'] == name)
                good = (byid[key]['observed_sha256'] == reference['sha256'] and
                        byid[key]['size_bytes'] == reference['size_bytes'])
                case('historical_raw_hash_' + key, reference,
                     {'sha256': byid[key]['observed_sha256'], 'size_bytes': byid[key]['size_bytes']}, good)
                if not good:
                    raise ValueError('Historical raw hash gate failed: ' + key)
        summary['environment'] = work('environment', 'environment')
        target = out / 'independent_sequences.json'
        r = execute('independent_sequences', [sys.executable, HERE / 'independent_pseudoterranova_v061.py', '--polished', path('polished'), '--ko1', path('KO1'), '--later', path('later'), '--output', target])
        if r['exit_code']: raise RuntimeError('Independent parser failed')
        independent = json.loads(target.read_text())
        for pair, a, b in [('polished_vs_KO1', 'polished', 'KO1'), ('KO1_vs_later', 'KO1', 'later')]:
            expected = manifest['expected_pairs'][pair]
            observed = independent['pairs'][pair]
            real = work(pair + '_validate_real', 'comparison', [path(a), path(b)])
            identity_out = out / (pair + '_identity.json')
            ir = cli(pair + '_identity', ['identity', path(a), path(b), '--output', str(identity_out)])
            ident = json.loads(identity_out.read_text())
            ok = all(observed.get(k) == v for k, v in expected.items())
            ok &= real['assemblytrace_exact_intersection'] == observed['shared_sequence_copies']
            ok &= real['unmatched_before'] == observed['unmatched_a'] and real['unmatched_after'] == observed['unmatched_b']
            ok &= ir['exit_code'] == 0 and ident['sequence_equivalent'] == observed['sequence_multisets_equal']
            case(pair, expected, {'independent': observed, 'validate_real': real, 'sequence_equivalent': ident['sequence_equivalent']}, ok)
        if 'historical_independent' in byid:
            hist = json.loads(Path(path('historical_independent')).read_text())
            match = independent['pairs'] == hist['pairs'] and all(all(independent['files'][k][f] == hist['files'][k][f] for f in ('contigs', 'total_bp', 'ordered_sequence_digest')) for k in ('polished', 'KO1', 'later'))
            case('historical_content_reference', {'hash_gate_passed': True, 'all_content_counts_and_digests_equal': True}, {'all_content_counts_and_digests_equal': match}, match)
        audit('KO1_busco', path('KO1'), 'review', busco=path('ko1_busco'))
        audit('later_busco', path('later'), 'review', busco=path('annotation_busco'))
        if all(k in byid for k in ('gff', 'cds', 'annotation_fasta')):
            target = out / 'annotation_fasta_vs_later_identity.json'
            rc = cli('annotation_fasta_vs_later_identity', ['identity', path('annotation_fasta'), path('later'), '--output', str(target)])
            ident = json.loads(target.read_text())
            case('annotation_directory_fasta_equivalence', {'sequence_equivalent': True, 'byte_identical': False},
                 {k: ident[k] for k in ('sequence_equivalent', 'byte_identical')},
                 rc['exit_code'] == 0 and ident['sequence_equivalent'] and not ident['byte_identical'])
            inv = work('annotation_independent', 'annotation_inventory', [path('annotation_fasta'), path('gff'), path('cds')])
            exp = manifest.get('expected_annotation_inventory', {})
            case('annotation_independent_inventory', exp, inv, all(inv.get(k) == v for k, v in exp.items()))
            # Compatibility is inspected on the version explicitly accompanying annotation;
            # historical execution/input binding remains unknown.
            annotation_report = audit('annotation_artifacts', path('annotation_fasta'), manifest.get('expected_annotation_audit_status', 'review'), gff=path('gff'), cds=path('cds'), busco=path('annotation_busco'))
        if 'filtered_gff' in byid:
            eq = byid['filtered_gff']['sha256'] == byid['gff']['sha256']
            case('filtered_gff_byte_identity', {'same_bytes': True}, {'same_bytes': eq}, eq)
        if all(k in byid for k in ('longest_gff', 'annotation_busco_table')):
            extra = work('auxiliary_independent', 'auxiliary_inventory', [path('longest_gff'), path('annotation_busco_table')])
            expected = manifest.get('expected_auxiliary_inventory', {})
            if expected:
                ok = all(all(extra[section].get(k) == v for k, v in values.items()) for section, values in expected.items())
                case('auxiliary_independent_inventory', expected, extra, ok)
        if 'gvolante' in byid:
            with zipfile.ZipFile(path('gvolante')) as archive:
                names = archive.namelist()
                faa_members = [n for n in names if n.endswith('.faa')]
                result = {'members': len(names), 'faa_members': faa_members,
                          'faa_record_counts': {n: sum(line.startswith(b'>') for line in archive.open(n)) for n in faa_members},
                          'faa_unique_identifier_counts': {n: len({line[1:].split()[0] for line in archive.open(n) if line.startswith(b'>')}) for n in faa_members},
                          'scope': 'Archive inventory only; BUSCO/MetaEuk subsets do not replace a complete annotation FAA.'}
            dump(out / 'gvolante_inventory.json', result)
        controls = out / 'controlled_copies'; controls.mkdir()
        assembly = controls / 'KO1.fasta'; report = controls / 'busco.json'
        shutil.copyfile(path('KO1'), assembly); shutil.copyfile(path('ko1_busco'), report)
        snapshot = controls / 'snapshot.json'
        rc = cli('control_snapshot', ['snapshot', '--assembly', str(assembly), '--artifact', str(report), '--output', str(snapshot)])
        if rc['exit_code']: raise RuntimeError('Snapshot failed')
        audit('control_baseline_snapshot', assembly, 'review', busco=report, manifest=snapshot)
        headers = controls / 'renamed_headers.fasta'
        written = write_header_copy(assembly, headers)
        from Bio import SeqIO
        header_records = 0; bases = 0
        for record in SeqIO.parse(headers, 'fasta'):
            header_records += 1; bases += len(record.seq)
        copy_counts = {'records': header_records, 'bases': bases}
        dump(out / 'control_header_copy_inventory.json', {'written': written, 'independently_parsed': copy_counts})
        expected_counts = {'records': independent['files']['KO1']['contigs'], 'bases': independent['files']['KO1']['total_bp']}
        if copy_counts != expected_counts or written != expected_counts:
            raise RuntimeError('Controlled header copy incomplete before CLI; see control_header_copy_inventory.json')
        target = out / 'control_headers_identity.json'
        rc = cli('control_headers_identity', ['identity', str(assembly), str(headers), '--output', str(target)])
        ident = json.loads(target.read_text())
        case('control_header_equivalence', {'sequence_equivalent': True, 'byte_identical': False}, {k: ident[k] for k in ('sequence_equivalent', 'byte_identical')}, rc['exit_code'] == 0 and ident['sequence_equivalent'] and not ident['byte_identical'])
        audit('control_header_raw_hash_conflict', headers, 'fail', 'PROVENANCE_ASSEMBLY_CONFLICT', busco=report, manifest=snapshot)
        changed = controls / 'same_length_changed.fasta'
        shutil.copyfile(assembly, changed)
        with changed.open('r+b') as handle:
            handle.readline()
            pos = handle.tell(); old = handle.read(1); handle.seek(pos); handle.write(b'C' if old.upper() != b'C' else b'A')
        target = out / 'control_same_length_identity.json'
        rc = cli('control_same_length_identity', ['identity', str(assembly), str(changed), '--output', str(target)])
        ident = json.loads(target.read_text())
        case('control_same_length_non_equivalence', {'sequence_equivalent': False, 'length_equal': True}, {'sequence_equivalent': ident['sequence_equivalent'], 'length_equal': ident['total_bp_a'] == ident['total_bp_b']}, rc['exit_code'] == 0 and not ident['sequence_equivalent'] and ident['total_bp_a'] == ident['total_bp_b'])
        audit('control_same_length_hash_conflict', changed, 'fail', 'PROVENANCE_ASSEMBLY_CONFLICT', busco=report, manifest=snapshot)
        audit('control_missing_report', assembly, 'fail', 'REQUESTED_FILE_MISSING', busco=controls / 'missing_busco.json', manifest=snapshot)
        unlisted = controls / 'unlisted_busco.json'; shutil.copyfile(report, unlisted)
        r = audit('control_unlisted_report', assembly, 'review', busco=unlisted, manifest=snapshot)
        cov = r['components']['busco']['manifest_coverage']['status']
        case('control_unlisted_report_coverage', {'manifest_coverage': 'not_listed'}, {'manifest_coverage': cov}, cov == 'not_listed')
        with report.open('a') as handle: handle.write('\n')
        audit('control_artifact_hash_conflict', assembly, 'fail', 'PROVENANCE_ARTIFACT_CONFLICT', busco=report, manifest=snapshot)
        post = inventory(manifest)
        unchanged = all(r['integrity'] == 'verified' for r in post)
        dump(out / 'input_inventory_after.json', post)
        case('original_inputs_unchanged', {'all_hashes_unchanged': True}, {'all_hashes_unchanged': unchanged}, unchanged)
        matrix = []
        for item in records:
            role = item['role']
            result = ('Retained historical reference; hash checked' if role == 'historical_reference' else
                      'Raw bytes recovered and verified; version relation assessed by exact sequence comparison' if role == 'assembly' else
                      ('Annotation consistency evaluated; CDS concordance ' + str(annotation_report['annotation'].get('cds_sequences', {})) + '; historical generation unverified') if item['id'] in ('gff', 'cds') and 'annotation_report' in locals() else
                      'Byte-identical to final GFF; historical generation unverified' if item['id'] == 'filtered_gff' else
                      'Archive inventory only; incomplete annotation protein subsets' if item['id'] == 'gvolante' else
                      'Report/annotation inventory available; historical generation unverified')
            matrix.append({'artifact': item['id'], 'path': item['path'], 'role': role,
                           'assembly_version_association': item['version'], 'sha256': item['observed_sha256'],
                           'available_evidence': item.get('source', {'provider': 'retained project evidence'}),
                           'audit_result': result, 'authenticated_historical_input_binding': False})
        dump(out / 'artifact_version_matrix.json', matrix)
        summary.update(status='completed', expectations_met=all(x['expectation_met'] for x in cases),
                       n_cases=len(cases), n_expectations_met=sum(x['expectation_met'] for x in cases),
                       completed_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:
        summary.update(status='incomplete', expectations_met=False, error=type(exc).__name__ + ': ' + str(exc))
        dump(out / 'acceptance.json', summary)
        raise
    dump(out / 'acceptance.json', summary)
    return 0 if summary['expectations_met'] else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path); parser.add_argument('--out', type=Path)
    parser.add_argument('--worker', choices=['environment', 'comparison', 'annotation_inventory', 'auxiliary_inventory'])
    parser.add_argument('--worker-paths', default='[]'); parser.add_argument('--worker-output', type=Path)
    args = parser.parse_args()
    if args.worker:
        worker(args.worker, json.loads(args.worker_paths), args.worker_output)
        return 0
    if not args.inputs or not args.out: parser.error('--inputs and --out are required')
    return run(args.inputs.resolve(), args.out.resolve())


if __name__ == '__main__':
    raise SystemExit(main())
