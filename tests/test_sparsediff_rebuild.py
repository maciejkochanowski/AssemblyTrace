import random

from assemblytrace.sparsediff import _spans, diff_sequences, reverse_events


def apply(a, events):
    """Rebuild B from A; every event replaces its A span by its alt and must match its ref."""
    out, at = [], 0
    for e in sorted(events, key=lambda e: _spans(e)[:2]):
        s0, s1, _, _ = _spans(e)
        assert s0 >= at, 'events overlap or touch with an undefined order'
        assert a[s0:s1] == e['ref']
        out.append(a[at:s0]); out.append(e['alt']); at = s1
    out.append(a[at:])
    return ''.join(out)


def check(a, b):
    r = diff_sequences(a, b)
    assert r['unresolved'] is None
    ev = r['events']
    assert apply(a, ev) == b
    assert apply(b, reverse_events(ev)) == a
    starts = [_spans(e)[0] for e in sorted(ev, key=lambda e: _spans(e)[:2])]
    ends = [_spans(e)[1] for e in sorted(ev, key=lambda e: _spans(e)[:2])]
    for e0, s1, x, y in zip(ends, starts[1:], sorted(ev, key=lambda e: _spans(e)[:2]), sorted(ev, key=lambda e: _spans(e)[:2])[1:]):
        if 'INS' in (x['type'], y['type']) or 'DEL' in (x['type'], y['type']):
            assert s1 > e0, (x, y)
    return ev


def test_adjacent_deletions_in_a_repeat_become_one_event():
    rng = random.Random(1)
    flank = lambda: ''.join(rng.choice('ACGT') for _ in range(200))
    left, right = flank(), flank()
    a = left + 'TT' + 'TCTT' * 6 + 'GA' + right
    b = left + 'TCTT' * 4 + 'GA' + right
    ev = check(a, b)
    assert len(ev) == 1 and ev[0]['type'] == 'DEL'


def test_random_edits_in_tandem_repeats_rebuild_both_ways():
    rng = random.Random(7)
    for trial in range(300):
        unit = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 5)))
        core = unit * rng.randint(3, 20)
        flank = lambda: ''.join(rng.choice('ACGT') for _ in range(rng.randint(50, 150)))
        a = flank() + core + flank() + core + flank()
        s = list(a)
        for _ in range(rng.randint(1, 8)):
            p = rng.randrange(len(s))
            op = rng.random()
            if op < 0.35:
                del s[p:p + rng.randint(1, 6)]
            elif op < 0.7:
                s[p:p] = list(rng.choice([unit, unit * 2, 'A', 'GT']))
            else:
                s[p] = rng.choice('ACGT')
        check(a, ''.join(s))



def test_unit_insertion_in_the_hg002_yq12_array_stays_one_change():
    """The cheapest anchor follows the old diagonal through a satellite array; the long exact match wins."""
    import gzip
    from pathlib import Path
    d = Path(__file__).parent / 'data' / 'hg002_dyz'
    rd = lambda p: ''.join(l.strip() for l in gzip.open(p, 'rt') if not l.startswith('>')).upper()
    a, b = rd(d / 'v1.0.1.fa.gz'), rd(d / 'v1.1.fa.gz')
    ev = check(a, b)
    inside = [e for e in ev if 45000 < e['ref_pos'] < 46500]
    assert len(ev) <= 8, len(ev)                      # one replacement plus the window edges; 1,588 events before
    assert sum(len(e['alt']) - len(e['ref']) for e in inside) == 3579


def test_small_differences_inside_bacterial_repeats_are_not_jumped_over():
    """A rescue is an indel: it must not skip 16 kb of ordinary differences as one replacement."""
    import gzip
    from pathlib import Path
    d = Path(__file__).parent / 'data' / 'bouras_ecoli'
    rd = lambda p: ''.join(l.strip() for l in gzip.open(p, 'rt') if not l.startswith('>')).upper()
    ev = check(rd(d / 'draft.fa.gz'), rd(d / 'polypolish_50.fa.gz'))
    assert max(max(len(e['ref']), len(e['alt'])) for e in ev) <= 4 and len(ev) == 39


def _rand(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def _snvs(rng, s, n):
    x = list(s)
    for p in rng.sample(range(len(x)), n):
        x[p] = rng.choice([c for c in 'ACGT' if c != x[p]])
    return ''.join(x)


def test_a_rebuilt_stretch_beyond_the_window_is_crossed_and_the_rest_compared():
    rng = random.Random(11)
    left, right = _rand(rng, 600_000), _rand(rng, 900_000)
    old, new = _rand(rng, 300_000), _rand(rng, 360_000)            # rebuilt, nothing shared
    a = left + old + right
    b = _snvs(rng, left, 20) + new + _snvs(rng, right, 30)
    ev = check(a, b)
    stretch = [e for e in ev if e.get('stretch')]
    assert len(stretch) == 1 and len(ev) == 51
    s0, s1, t0, t1 = _spans(stretch[0])
    assert 600_000 <= s0 and s1 <= 900_000 + 5000 and s1 - s0 <= 300_000 * 1.06


def test_a_rebuilt_satellite_array_is_crossed():
    rng = random.Random(12)
    unit_a, unit_b = _rand(rng, 171), _rand(rng, 171)
    arr_a = ''.join(_snvs(rng, unit_a, 2) for _ in range(1200))         # about 205 kb, units differ slightly
    arr_b = ''.join(_snvs(rng, unit_b, 2) for _ in range(1500))
    left, right = _rand(rng, 200_000), _rand(rng, 400_000)
    a = left + arr_a + right
    b = left + arr_b + _snvs(rng, right, 10)
    ev = check(a, b)
    assert sum(1 for e in ev if e.get('stretch')) == 1 and len(ev) == 11


def test_no_shared_anchor_at_all_is_still_unresolved():
    rng = random.Random(13)
    a, b = _rand(rng, 400_000), _rand(rng, 400_000)
    r = diff_sequences(a, b)
    assert r['unresolved'] is not None
