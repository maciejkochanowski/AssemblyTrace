"""Exact acceleration of the no-junk difflib recurrence for bounded strings.

The dynamic program, tie ordering and resulting opcodes are unchanged. NumPy
updates a row's matching positions in C; the standard implementation remains
the fallback for small regions and installations without NumPy.
"""
from difflib import Match, SequenceMatcher


class _ArrayMatcher(SequenceMatcher):
    def __init__(self, a, b, np):
        super().__init__(None, a, b, autojunk=False)
        self._np = np
        self._positions = {key: np.asarray(value, dtype=np.intp) for key, value in self.b2j.items()}

    def find_longest_match(self, alo=0, ahi=None, blo=0, bhi=None):
        ahi = len(self.a) if ahi is None else ahi
        bhi = len(self.b) if bhi is None else bhi
        if (ahi - alo) * (bhi - blo) < 65536:
            return super().find_longest_match(alo, ahi, blo, bhi)
        np = self._np
        previous = np.zeros(len(self.b) + 1, dtype=np.int32)
        current = np.zeros_like(previous)
        best_i, best_j, best_size = alo, blo, 0
        positions = {}
        for key, indices in self._positions.items():
            positions[key] = indices[indices.searchsorted(blo):indices.searchsorted(bhi)]
        for i in range(alo, ahi):
            current.fill(0)
            indices = positions.get(self.a[i])
            if indices is not None and len(indices):
                lengths = previous[indices] + 1
                current[indices + 1] = lengths
                where = int(lengths.argmax())
                size = int(lengths[where])
                if size > best_size:
                    best_i, best_j, best_size = i - size + 1, int(indices[where]) - size + 1, size
            previous, current = current, previous
        return Match(best_i, best_j, best_size)


def local_opcodes(a, b):
    """Return the same opcodes as SequenceMatcher(None, a, b, autojunk=False)."""
    if len(a) * len(b) >= 65536:
        try:
            import numpy as np
        except ImportError:
            pass
        else:
            return _ArrayMatcher(a, b, np).get_opcodes()
    return SequenceMatcher(None, a, b, autojunk=False).get_opcodes()
