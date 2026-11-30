"""Behavioral regressions for stale sequence caches and ambiguous FASTA IDs."""
import os
import random

import pytest

from assemblytrace import seqcol, versions
from assemblytrace.cli import _pair_from_files, cli_entry
from assemblytrace.core import compare, load
from assemblytrace.scan import describe


def dna(seed, length=1000):
    rng = random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(length))


def change(sequence, position):
    base = next(x for x in 'ACGT' if x != sequence[position])
    return sequence[:position] + base + sequence[position + 1:]


def fasta(path, sequence, name='ctg'):
    path.write_text(f'>{name}\n{sequence}\n', encoding='utf-8')
    return path


def descriptor(path):
    return {**describe(path, 'assembly'), 'relpath': path.name}


def test_repeated_diff_reads_same_size_edit_even_with_restored_mtime(tmp_path):
    sequence = dna(787)
    a = fasta(tmp_path / 'a.fa', sequence)
    b = fasta(tmp_path / 'b.fa', change(sequence, 300))
    original_stat = b.stat()
    first, _, first_b = _pair_from_files(a, b, with_kmers=False)
    assert [e['ref_pos'] for e in first['events']] == [301]

    fasta(b, change(sequence, 700))
    os.utime(b, ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns))
    second, _, second_b = _pair_from_files(a, b, with_kmers=False)
    assert b.stat().st_size == original_stat.st_size
    assert b.stat().st_mtime_ns == original_stat.st_mtime_ns
    assert second_b['sha256'] != first_b['sha256']
    assert [e['ref_pos'] for e in second['events']] == [701]
    assert second['events'][0]['ref'] == sequence[700]
    assert second['events'][0]['alt'] == change(sequence, 700)[700]


def test_graph_reuses_reads_only_within_one_invocation(tmp_path, monkeypatch):
    sequence = dna(821)
    paths = [fasta(tmp_path / 'a.fa', sequence),
             fasta(tmp_path / 'b.fa', change(sequence, 300)),
             fasta(tmp_path / 'c.fa', change(sequence, 700))]
    for index, path in enumerate(paths):
        os.utime(path, (1_700_000_000 + index, 1_700_000_000 + index))
    loaded = []
    original_load = load

    def recording_load(path):
        loaded.append(path)
        return original_load(path)

    monkeypatch.setattr(versions, 'load', recording_load)
    first = versions.version_graph([descriptor(p) for p in paths], with_kmers=False)
    assert len(first['pairs']) == 3
    assert len(loaded) == 3, 'Three related assemblies need only three reads in this graph run'
    assert first['pairs'][0]['events'][0]['ref_pos'] == 301

    old_stat = paths[1].stat()
    fasta(paths[1], change(sequence, 500))
    os.utime(paths[1], ns=(old_stat.st_atime_ns, old_stat.st_mtime_ns))
    second = versions.version_graph([descriptor(p) for p in paths], with_kmers=False)
    assert len(loaded) == 6, 'A second invocation must not reuse the first run\'s sequences'
    assert second['pairs'][0]['events'][0]['ref_pos'] == 501


@pytest.mark.parametrize('edited', [False, True])
def test_duplicate_ids_are_rejected_before_diff_shortcuts(tmp_path, edited):
    first, second = dna(374), dna(375)
    a = tmp_path / 'a.fa'
    b = tmp_path / 'b.fa'
    a.write_text(f'>c first\n{first}\n>c second\n{second}\n')
    b.write_text(f'>c first\n{change(first, 400) if edited else first}\n>c second\n{second}\n')
    with pytest.raises(ValueError, match='Duplicate FASTA sequence identifier.*unique identifiers'):
        _pair_from_files(a, b, with_kmers=False)


@pytest.mark.parametrize('second_sequence', ['ACGT', 'TTAA'])
def test_coordinate_loader_rejects_duplicate_first_word(tmp_path, second_sequence):
    path = tmp_path / 'ambiguous.fa'
    path.write_text(f'>c first\nACGT\n>c second\n{second_sequence}\n')
    with pytest.raises(ValueError, match="Duplicate FASTA sequence identifier 'c'"):
        load(path)


def test_duplicate_ids_do_not_break_multiset_identity(tmp_path):
    a, b = tmp_path / 'a.fa', tmp_path / 'b.fa'
    a.write_text('>c first\nACGT\n>c second\nACGT\n')
    b.write_text('>first\nACGT\n>second\nACGT\n')
    identity = compare(a, b)
    assert identity['sequence_equivalent']
    assert identity['contigs_a'] == identity['contigs_b'] == 2
    collection = seqcol.level2(a)
    assert collection['names'] == ['c', 'c']
    assert len(collection['sequences']) == 2
    assert seqcol.level1(collection)['sorted_sequences'] == seqcol.level1(seqcol.level2(b))['sorted_sequences']


def test_unique_ids_preserve_repeated_sequences_and_detect_change(tmp_path):
    sequence, other = dna(374), dna(375)
    a, b = tmp_path / 'a.fa', tmp_path / 'b.fa'
    a.write_text(f'>c first\n{sequence}\n>c2 second\n{other}\n')
    b.write_text(f'>c first\n{change(sequence, 400)}\n>c2 second\n{other}\n')
    result, _, _ = _pair_from_files(a, b, with_kmers=False)
    assert len(result['events']) == 1
    assert result['events'][0]['ref_pos'] == 401
    assert result['events'][0]['contig'] == 'c'


def test_crosswalk_preserves_sequence_multiplicity_and_remaining_length_uniqueness():
    a = {'id': 'a', 'names': ['a1', 'a2', 'a3', 'a4'],
         'sequence_digests': ['same', 'same', 'old3', 'old4'],
         'lengths': [100, 100, 100, 101]}
    b = {'id': 'b', 'names': ['b2', 'b1', 'b3', 'b4'],
         'sequence_digests': ['same', 'same', 'new3', 'new4'],
         'lengths': [100, 100, 100, 101]}
    pairs, rem_a, rem_b = versions.crosswalk(a, b)
    assert pairs == [('a1', 'b2', 'identical_sequence'), ('a2', 'b1', 'identical_sequence'),
                     ('a3', 'b3', 'unique_length'), ('a4', 'b4', 'unique_length')]
    assert rem_a == rem_b == []


def test_crosswalk_does_not_resolve_ambiguous_length_matches():
    a = {'id': 'a', 'names': ['a1', 'a2', 'a3'],
         'sequence_digests': ['old1', 'old2', 'old3'], 'lengths': [100, 100, 101]}
    b = {'id': 'b', 'names': ['b1', 'b2', 'b3'],
         'sequence_digests': ['new1', 'new2', 'new3'], 'lengths': [100, 100, 101]}
    pairs, rem_a, rem_b = versions.crosswalk(a, b)
    assert pairs == [('a3', 'b3', 'unique_length')]
    assert rem_a == ['a1', 'a2'] and rem_b == ['b1', 'b2']


@pytest.mark.parametrize('command', ['diff', 'lift', 'scan'])
def test_cli_rejects_ambiguous_ids_without_traceback_or_coordinate_output(tmp_path, capsys, command):
    project = tmp_path / 'project'
    project.mkdir()
    a, b = project / 'a.fa', project / 'b.fa'
    a.write_text('>c first\nACGTACGT\n>c second\nACGTACGA\n')
    b.write_text('>c first\nACGTACGT\n>c second\nACGTACGG\n')
    output = tmp_path / 'coordinates.json'
    if command == 'diff':
        argv = ['diff', str(a), str(b), '--output', str(output)]
    elif command == 'lift':
        bed = project / 'features.bed'
        bed.write_text('c\t1\t4\n')
        argv = ['lift', str(bed), '--from', str(a), '--to', str(b), '--output', str(output)]
    else:
        # A single assembly must be validated even though there are no pairs.
        b.unlink()
        argv = ['scan', str(project), '--out-dir', str(tmp_path / 'out'), '--quiet']
    original = a.read_bytes()
    assert cli_entry(argv) == 2
    message = capsys.readouterr().err
    assert 'Duplicate FASTA sequence identifier' in message
    assert 'Traceback' not in message
    assert not output.exists()
    assert a.read_bytes() == original
