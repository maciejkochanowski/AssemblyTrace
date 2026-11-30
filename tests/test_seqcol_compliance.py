"""seqcol digests and comparisons against the refget 0.12.0 compliance vectors."""
import json
from pathlib import Path

import pytest

from assemblytrace.seqcol import level0, level1, compare

DATA = Path(__file__).parent / 'data' / 'refget_compliance'
VECTORS = json.loads((DATA / 'test_fasta_digests.json').read_text())


def _obj(name):
    l2 = VECTORS[name]['level2']
    return {'names': l2['names'], 'lengths': l2['lengths'], 'sequences': l2['sequences']}


@pytest.mark.parametrize('name', sorted(VECTORS))
def test_level0_and_level1_digests(name):
    v = VECTORS[name]
    l1 = level1(_obj(name))
    for key in ('lengths', 'names', 'sequences', 'sorted_sequences', 'sorted_name_length_pairs'):
        assert l1[key] == v['level1'][key], key
    assert level0(_obj(name)) == v['top_level_digest']


PAIRS = sorted(p for p in DATA.glob('compare_*.fa_*.fa.json'))


@pytest.mark.parametrize('path', PAIRS, ids=[p.stem for p in PAIRS])
def test_comparison_arrays(path):
    a_name, b_name = path.stem[len('compare_'):].split('.fa_')
    a_name += '.fa'
    b_name = b_name if b_name.endswith('.fa') else b_name + '.fa'
    if b_name not in VECTORS:
        pytest.skip('vector without level-2 data')
    exp = json.loads(path.read_text())
    got = compare(_obj(a_name), _obj(b_name))
    assert got['digests'] == exp['digests']
    for field in ('a_count', 'b_count', 'a_and_b_count', 'a_and_b_same_order'):
        for key in ('lengths', 'names', 'sequences'):
            assert got['array_elements'][field][key] == exp['array_elements'][field][key], (field, key)
