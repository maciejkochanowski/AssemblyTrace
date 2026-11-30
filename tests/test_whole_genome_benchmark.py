from collections import Counter
from Bio.Align import PairwiseAligner
import pytest

from validation.benchmark_bouras_full import discover, paf_line, author_truth


def aligner():
    return PairwiseAligner(mode='global', match_score=2, mismatch_score=-3,
                           open_gap_score=-5, extend_gap_score=-1)


@pytest.mark.parametrize('old,new,expected', [
    ('ACGTACGT', 'ACGTACGT', []),
    ('ACGTACGT', 'ACGAACGT', [('SNV', 1)]),
    ('ACGTACGT', 'ACGTTACGT', [('INS', 1)]),
    ('ACGTACGT', 'ACGACGT', [('DEL', 1)]),
    ('AAAACCGGTTAA', 'AAAATCGGCTAA', [('SNV', 1), ('SNV', 1)]),
])
def test_discover_reconstructs(old, new, expected):
    events = discover(old, new, aligner(), anchor=4, maxlook=20)
    assert Counter((x['type'], max(len(x['ref']), len(x['alt']))) for x in events) == Counter(expected)
    line = paf_line('x', old, new, events)
    assert len(line.split('\t')) == 13
    assert line.split('\t')[-1].startswith('cs:Z:')


def test_fail_closed_for_large_structural_difference():
    old = 'ACGT' * 300
    new = old[:200] + ('N' * 300) + old[200:]
    with pytest.raises(ValueError, match='No reliable anchor'):
        discover(old, new, aligner(), anchor=32, maxlook=100)


def test_author_truth_two_snv():
    text = ('  chromosome 100-133: CTCCCCAAAAGCATTAATTGAAATAGGAAATATT\n'
            '  chromosome 100-133: CTCCCCAAAAGCATTGATCGAAATAGGAAATATT\n')
    ev = author_truth(text, 's')
    assert len(ev) == 2
    assert all(x['type'] == 'SNV' for x in ev)


def test_paf_detects_inconsistent_event():
    with pytest.raises(ValueError):
        paf_line('x', 'ACGT', 'ATGT',
                 [{'type': 'SNV', 'old_pos0': 1, 'new_pos0': 1, 'ref': 'C', 'alt': 'A'}])
