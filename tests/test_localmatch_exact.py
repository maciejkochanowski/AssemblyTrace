"""The acceleration must preserve difflib's exact matching and tie ordering."""
from difflib import SequenceMatcher
import random
import sys

import pytest

from assemblytrace.localmatch import _ArrayMatcher, local_opcodes


@pytest.mark.parametrize('seed', range(12))
def test_opcodes_identical_to_standard_library(seed):
    rng = random.Random(seed)
    a = ''.join(rng.choices('ACGTN', k=600))
    b = a[:170] + ''.join(rng.choices('ACGTN', k=80)) + a[210:400] + a[450:]
    expected = SequenceMatcher(None, a, b, autojunk=False).get_opcodes()
    assert local_opcodes(a, b) == expected


@pytest.mark.parametrize('a,b', [('ACGT' * 512, 'AGGT' * 512), ('A' * 1000, 'A' * 1200),
                               ('AC' * 1000, 'CA' * 1000), ('A' * 800, 'T' * 900)])
def test_repeated_sequences_keep_exact_tie_order(a, b):
    assert local_opcodes(a, b) == SequenceMatcher(None, a, b, autojunk=False).get_opcodes()


def test_longest_match_respects_subrange_boundaries():
    np = pytest.importorskip('numpy')
    a, b = 'ACGT' * 400, 'TGCA' * 100 + 'ACGT' * 350
    expected = SequenceMatcher(None, a, b, autojunk=False)
    actual = _ArrayMatcher(a, b, np)
    for bounds in [(13, 1200, 23, 1300), (0, 1200, 0, 1500), (120, 900, 413, 1200)]:
        assert actual.find_longest_match(*bounds) == expected.find_longest_match(*bounds)


def test_numpy_absence_uses_exact_standard_fallback(monkeypatch):
    monkeypatch.setitem(sys.modules, 'numpy', None)
    a, b = 'ACGT' * 100, 'ACGA' * 100
    assert local_opcodes(a, b) == SequenceMatcher(None, a, b, autojunk=False).get_opcodes()
