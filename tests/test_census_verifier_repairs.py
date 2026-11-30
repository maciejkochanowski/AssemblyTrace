"""Independent-check coverage, unknown candidates, tool failure and input preservation."""
import gzip
import json
from pathlib import Path
import subprocess

import pytest

from validation import census_verify as verify


def write_fasta(path, sequences):
    path.write_text(''.join(f'>{name}\n{sequence}\n' for name, sequence in sequences.items()))
    return path


@pytest.mark.parametrize('outcomes,expected', [
    ([False, None], 'unverifiable'), ([True, None], 'not_confirmed'),
    ([False, False], 'confirmed'), ([None, None], 'unverifiable'), ([], 'unverifiable'),
    ([True, RuntimeError('candidate unavailable')], 'not_confirmed')])
def test_main_aggregates_every_candidate_without_promoting_unknowns(tmp_path, monkeypatch, outcomes, expected):
    project = tmp_path / 'deposits' / 'd1' / 'project'
    project.mkdir(parents=True)
    for i in range(len(outcomes)):
        write_fasta(project / f'{i}.fa', {f'c{i}': 'ACGT' * 10})
    (project / 'intervals.bed').write_text('missing\t0\t4\n')
    census = tmp_path / 'census.json'
    census.write_text(json.dumps({'deposits': [{'deposit': 'd1', 'included': True, 'flagged': [
        {'file': 'intervals.bed', 'kind': 'bed', 'status': 'matches_no_version'}]}]}))
    checks = iter(outcomes)
    def check(*args):
        result = next(checks)
        if isinstance(result, Exception):
            raise result
        return result, 'controlled independent check'
    monkeypatch.setattr(verify, 'bed_fits', check)
    output = tmp_path / 'verify.json'
    verify.main(['--census', str(census), '--deposits', str(tmp_path / 'deposits'), '--output', str(output)])
    rows = json.loads(output.read_text())
    assert len(rows) == 1
    assert rows[0]['verdict'] == expected
    assert [r['fits'] for r in rows[0]['checks']] == [None if isinstance(x, Exception) else x for x in outcomes]
    assert rows[0]['verification_protocol'] == verify.PROTOCOL_VERSION


def protein_fixture(tmp_path, total):
    query = write_fasta(tmp_path / 'query.faa', {f'p{i}': 'M' * 40 for i in range(total)})
    reference = write_fasta(tmp_path / 'reference.fa', {'c': 'ACGT' * 100})
    gff = tmp_path / 'models.gff'
    gff.write_text('candidate')
    return query, reference, gff


def translated(matches, mismatches):
    return {f'p{i}': ('M' * 40 if i < matches else 'K' * 40) for i in range(matches + mismatches)}


def fake_translation(monkeypatch, outputs):
    def run(command, **kwargs):
        assert isinstance(command, list) and command[0] == 'gffread'
        label = Path(command[-1]).read_text()
        sequences, code = outputs[label]
        write_fasta(Path(command[command.index('-y') + 1]), sequences)
        return subprocess.CompletedProcess(command, code, '', 'simulated tool failure' if code else '')
    monkeypatch.setattr(verify.subprocess, 'run', run)


@pytest.mark.parametrize('total,matches,mismatches,expected', [
    (1000, 10, 0, None), (100, 90, 0, True), (100, 89, 11, False),
    (100, 89, 10, None), (9, 9, 0, None), (50, 0, 6, False)])
def test_protein_agreement_bounds_use_the_whole_query(tmp_path, monkeypatch, total, matches, mismatches, expected):
    query, reference, gff = protein_fixture(tmp_path, total)
    fake_translation(monkeypatch, {'candidate': (translated(matches, mismatches), 0)})
    result, detail = verify.protein_fits(query, [reference], [gff])
    assert result is expected
    assert f'{matches}/{total} query proteins identical' in detail
    assert f'{matches + mismatches}/{total} identifiers checked' in detail


@pytest.mark.parametrize('second,expected', [('unknown', None), ('fits', True), ('fails', False)])
def test_protein_candidates_use_existential_tri_state(tmp_path, monkeypatch, second, expected):
    query, reference, first = protein_fixture(tmp_path, 100)
    first.write_text('fails')
    other = tmp_path / 'second.gff'
    other.write_text(second)
    fake_translation(monkeypatch, {'fails': (translated(80, 20), 0),
                                  'unknown': (translated(10, 0), 0), 'fits': (translated(90, 10), 0)})
    result, detail = verify.protein_fits(query, [reference], [first, other])
    assert result is expected
    assert first.name in detail and other.name in detail


def test_failed_gffread_partial_output_is_not_positive_or_negative_evidence(tmp_path, monkeypatch):
    query, reference, gff = protein_fixture(tmp_path, 100)
    fake_translation(monkeypatch, {'candidate': (translated(100, 0), 1)})
    assert verify.protein_fits(query, [reference], [gff])[0] is None
    assert verify.gff_frames(gff, reference)[0] is None


@pytest.mark.parametrize('tool,stderr,expected', [
    ('samtools', 'index failed', None), ('bcftools', 'file truncated', None),
    ('bcftools', 'Reference allele mismatch at c:2', False)])
def test_vcf_tool_failure_is_not_a_reference_mismatch(tmp_path, monkeypatch, tool, stderr, expected):
    reference = write_fasta(tmp_path / 'reference.fa', {'c': 'ACGT' * 10})
    vcf = tmp_path / 'variants.vcf'
    vcf.write_text('##fileformat=VCFv4.2\n')
    def run(command, **kwargs):
        failed = command[0] == tool
        return subprocess.CompletedProcess(command, int(failed), '', stderr if failed else '')
    monkeypatch.setattr(verify.subprocess, 'run', run)
    assert verify.vcf_fits(vcf, reference)[0] is expected


def test_failed_alignment_header_check_is_unknown(monkeypatch):
    monkeypatch.setattr(verify.subprocess, 'run', lambda command, **kwargs:
                        subprocess.CompletedProcess(command, 1, '@SQ\tSN:c\tLN:10\n', 'failed'))
    assert verify.bam_fits(Path('alignment.bam'), {'c': 10})[0] is None


@pytest.mark.parametrize('compressed', [False, True])
def test_external_translation_indexes_private_staged_paths(tmp_path, monkeypatch, compressed):
    reference, gff = tmp_path / 'reference.fa', tmp_path / 'models.gff'
    reference.write_text('>c\n' + 'ACGT' * 100 + '\n')
    gff.write_text('c\ttest\tCDS\t1\t120\t.\t+\t0\tID=p\n')
    if compressed:
        for original in (reference, gff):
            with gzip.open(str(original) + '.gz', 'wb') as stream:
                stream.write(original.read_bytes())
        reference, gff = Path(str(reference) + '.gz'), Path(str(gff) + '.gz')
    original = {p.name: p.read_bytes() for p in tmp_path.iterdir()}
    def run(command, **kwargs):
        staged = Path(command[command.index('-g') + 1])
        assert staged.parent != tmp_path
        assert Path(command[-1]).parent == staged.parent
        Path(str(staged) + '.fai').write_text('temporary tool index\n')
        write_fasta(Path(command[command.index('-y') + 1]), {'p': 'M' * 40})
        return subprocess.CompletedProcess(command, 0, '', '')
    monkeypatch.setattr(verify.subprocess, 'run', run)
    assert verify.gff_frames(gff, reference)[0] is True
    assert {p.name: p.read_bytes() for p in tmp_path.iterdir()} == original


def test_duplicate_query_identifiers_are_unverifiable(tmp_path, monkeypatch):
    query, reference, gff = protein_fixture(tmp_path, 100)
    query.write_text('>p same\nMMM\n>p repeated\nKKK\n')
    monkeypatch.setattr(verify.subprocess, 'run', lambda *args, **kwargs: pytest.fail('Invalid query must not invoke gffread'))
    result, detail = verify.protein_fits(query, [reference], [gff])
    assert result is None and 'duplicate FASTA identifier' in detail


def verify_bed_candidates(tmp_path, candidates, *, query='ctg', match=False):
    project = tmp_path / 'deposits' / 'd1' / 'project'
    project.mkdir(parents=True)
    write_fasta(project / 'valid.fna', {'ctg' if match else 'other': 'ACGT' * 10})
    for filename, content in candidates.items():
        (project / filename).write_bytes(content)
    (project / 'query.bed').write_text(f'{query}\t0\t4\n')
    census = tmp_path / 'census.json'
    census.write_text(json.dumps({'deposits': [{'deposit': 'd1', 'included': True, 'flagged': [
        {'file': 'query.bed', 'kind': 'bed', 'status': 'matches_no_version'}]}]}))
    output = tmp_path / 'verification.json'
    verify.main(['--census', str(census), '--deposits', str(tmp_path / 'deposits'), '--output', str(output)])
    return json.loads(output.read_text())[0]


@pytest.mark.parametrize('filename,content', [
    ('unreadable.fna.gz', b'not a gzip file'),
    ('truncated.fna.gz', gzip.compress(b'>ctg\nACGT\n')[:-5]),
    ('empty.fna', b''),
    ('no_header.fna', b'ACGTACGT\n'),
    ('header_only.fna', b'>ctg\n'),
    ('invalid.fna', b'>ctg\nACGTXCGT\n'),
    ('invalid_encoding.fna', b'>ctg\nACGT\xffCGT\n'),
    ('non_ascii_bases.fa', '>ctg\nACGTßCGT\n'.encode('utf-8')),
    ('duplicate.fna', b'>ctg\nACGT\n>ctg\nACGT\n'),
    ('late_corruption.fna', b'>ctg\n' + b'ACGT\n' * 220 + b'X\n'),
    ('incompatible.fna', b'>ctg\nMELPQIF\n'),
    ('incompatible.fsa', b'>ctg\nMELPQIF\n'),
    ('ambiguous.fa', b'>ctg\nACGTXCGT\n'),
    ('malformed.fa', b'not a FASTA\n'),
])
def test_discovery_retains_unreadable_or_malformed_candidates(tmp_path, filename, content):
    row = verify_bed_candidates(tmp_path, {filename: content})
    assert row['verdict'] == 'unverifiable'
    assert row['reason'] is None
    checks = {check['fasta']: check for check in row['checks']}
    assert checks['valid.fna']['fits'] is False
    assert checks[filename]['fits'] is None
    assert 'could not be checked' in checks[filename]['detail']
    discovery = {item['fasta']: item for item in row['reference_discovery']}
    assert discovery[filename]['classification'] == 'unknown'
    assert discovery['valid.fna']['classification'] == 'nucleotide'


def test_positive_candidate_survives_unreadable_candidate(tmp_path):
    row = verify_bed_candidates(tmp_path, {'unreadable.fna.gz': b'not gzip'}, match=True)
    assert row['verdict'] == 'not_confirmed'
    assert sorted((x['fits'] is True, x['fits'] is None) for x in row['checks']) == [(False, True), (True, False)]


def test_complete_iupac_nucleotide_reference_is_not_discarded_by_sniffing(tmp_path):
    row = verify_bed_candidates(tmp_path, {'ambiguous_bases.fa': b'>ctg\nRYSWKMBDHVNACGTU\n'})
    assert row['verdict'] == 'not_confirmed'
    assert {x['fasta']: x['fits'] for x in row['checks']}['ambiguous_bases.fa'] is True


def test_well_formed_clear_protein_fasta_is_excluded(tmp_path):
    row = verify_bed_candidates(tmp_path, {'proteins.fa': b'>ctg\nMELPQIFAEKLLPIFQ\n'})
    assert row['verdict'] == 'confirmed'
    assert row['reason'] == 'sequences_not_deposited'
    assert [x['fasta'] for x in row['checks']] == ['valid.fna']
    assert {x['fasta']: x['classification'] for x in row['reference_discovery']}['proteins.fa'] == 'protein'


def test_malformed_protein_like_fasta_is_not_excluded(tmp_path):
    row = verify_bed_candidates(tmp_path, {'broken_proteins.fa': b'>ctg\nMELPQIFAEKLLPIFQ\n>empty\n'})
    assert row['verdict'] == 'unverifiable'
    assert {x['fasta']: x['fits'] for x in row['checks']}['broken_proteins.fa'] is None


def test_unreadable_candidate_is_recorded_even_when_stat_succeeds(tmp_path, monkeypatch):
    original = verify.opener
    def guarded_opener(path):
        if Path(path).name == 'unreadable.fna':
            raise PermissionError('controlled unreadable reference')
        return original(path)
    monkeypatch.setattr(verify, 'opener', guarded_opener)
    row = verify_bed_candidates(tmp_path, {'unreadable.fna': b'>ctg\nACGT\n'})
    assert row['verdict'] == 'unverifiable'
    unknown = next(x for x in row['checks'] if x['fasta'] == 'unreadable.fna')
    assert unknown['fits'] is None and 'PermissionError' in unknown['detail']


def test_missing_symlink_reference_is_unknown(tmp_path):
    # Verify the same deposit a second time after adding an unresolved reference.
    verify_bed_candidates(tmp_path, {})
    linked = tmp_path / 'deposits' / 'd1' / 'project' / 'missing.fna'
    try:
        linked.symlink_to(tmp_path / 'absent_reference')
    except (OSError, NotImplementedError):
        pytest.skip('Symlink creation is unavailable')
    output = tmp_path / 'verification.json'
    verify.main(['--census', str(tmp_path / 'census.json'), '--deposits', str(tmp_path / 'deposits'),
                 '--output', str(output)])
    row = json.loads(output.read_text())[0]
    assert row['verdict'] == 'unverifiable'
    assert {x['fasta']: x['fits'] for x in row['checks']}['missing.fna'] is None


def test_uppercase_compressed_extension_is_read_as_gzip(tmp_path):
    row = verify_bed_candidates(tmp_path, {'reference.FNA.GZ': gzip.compress(b'>ctg\nACGT\n')})
    assert row['verdict'] == 'not_confirmed'
    assert {x['fasta']: x['fits'] for x in row['checks']}['reference.FNA.GZ'] is True


@pytest.mark.parametrize('sequence,expected', [
    ('ACGTRYMKBDHVNU', True), ('ACGTXCGT', None), ('MELPQIFAEKLLPIFQ', False),
    ('ACGTACGTACGTE', None), ('MMMM', True)])
def test_generic_fasta_classification_preserves_molecule_ambiguity(tmp_path, sequence, expected):
    path = write_fasta(tmp_path / 'generic.fa', {'seq': sequence})
    assert verify.is_nucleotide(path) is expected
