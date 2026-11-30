"""Exact sketch containment against a deliberately separate brute-force oracle."""
from collections import Counter
import random

import pytest

from assemblytrace.sparsediff import canonical, rc
from assemblytrace.versions import _sketch_scores


def oracle(A, B, k):
    sketches = {}
    for name, sequence in A.items():
        step = max(1, (len(sequence) - k) // 500)
        sketches[name] = {canonical(sequence[p:p + k])
                          for p in range(0, len(sequence) - k + 1, step)
                          if 'N' not in sequence[p:p + k]}
    ownership = Counter(token for tokens in sketches.values() for token in tokens)
    result = []
    for target, sequence in B.items():
        present = {canonical(sequence[p:p + k]) for p in range(len(sequence) - k + 1)}
        for source, tokens in sketches.items():
            informative = {token for token in tokens if ownership[token] == 1}
            fraction = len(informative & present) / len(tokens) if tokens else 0.0
            if fraction >= 0.5:
                result.append((fraction, source, target))
    return sorted(result, reverse=True)


@pytest.mark.parametrize('k', [7, 21, 31, 41])
def test_sketch_scores_match_exact_window_oracle_for_custom_k(k):
    rng = random.Random(20261111)
    a = ''.join(rng.choices('ACGT', k=1200))
    b = ''.join(rng.choices('ACGT', k=1800))
    A = {'a': a, 'b': b, 'copy_of_a': a, 'short': 'ACG', 'unknown': 'N' * 100}
    B = {'forward': b, 'reverse': rc(b), 'mixed': a + 'N' * 20 + b,
         'partial': b[:600], 'unrelated': ''.join(rng.choices('ACGT', k=1000))}
    assert _sketch_scores(list(A), list(B), A, B, k=k) == oracle(A, B, k)


def test_shared_tokens_are_not_counted_as_unique_contig_support():
    A = {'a': 'ACGT' * 100, 'copy': 'ACGT' * 100}
    B = {'target': 'ACGT' * 10000}
    assert _sketch_scores(list(A), list(B), A, B) == []


def test_small_token_set_uses_exact_presence_on_either_strand():
    A = {'a': 'AACGT' * 100, 'b': 'ACCTT' * 100}
    B = {'a': 'N' * 90 + A['a'], 'reverse_b': rc(A['b']), 'both': A['a'] + A['b'],
         'short': 'AACGT', 'missing': 'N' * 100}
    assert _sketch_scores(list(A), list(B), A, B) == oracle(A, B, 31)


def test_no_informative_tokens_need_no_target_sequence_access():
    class UnreadTarget(dict):
        def __getitem__(self, key):
            pytest.fail('No target scan is needed without informative source tokens')
    assert _sketch_scores(['missing'], ['target'], {'missing': 'N' * 100}, UnreadTarget()) == []
