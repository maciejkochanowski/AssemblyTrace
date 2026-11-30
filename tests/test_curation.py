"""The changes VCF of a transition applied to the earlier version gives the later one."""
import random

from assemblytrace.curation import changes_bed, changes_vcf
from assemblytrace.sparsediff import diff_sequences


def _apply(vcf, A):
    out = dict(A)
    rows = [l.split('\t') for l in vcf.splitlines() if l and not l.startswith('#')]
    for c, pos, _, ref, alt, *_ in sorted(rows, key=lambda r: (r[0], -int(r[1]))):
        s, p = out[c], int(pos) - 1
        assert s[p:p + len(ref)] == ref
        out[c] = s[:p] + alt + s[p + len(ref):]
    return out


def test_changes_vcf_rebuilds_the_later_version():
    rng = random.Random(3)
    A = {'c1': ''.join(rng.choice('ACGT') for _ in range(20000)), 'c2': 'AAAA' + ''.join(rng.choice('ACGT') for _ in range(5000))}
    B = {}
    for c, s in A.items():
        x = list(s)
        for p in sorted(rng.sample(range(1, len(x) - 1), 40), reverse=True):
            r = rng.random()
            if r < 0.5:
                x[p] = rng.choice([b for b in 'ACGT' if b != x[p]])
            elif r < 0.75:
                del x[p]
            else:
                x.insert(p, rng.choice('ACGT'))
        B[c] = ''.join(x)
    B['c2'] = B['c2'][1:]                                # a deletion at the contig start
    events = [e for c in A for e in diff_sequences(A[c], B[c], contig=c)['events']]
    assert _apply(changes_vcf(events, A), A) == B
    bed = changes_bed(events, side='b').splitlines()[1:]
    assert len(bed) == len(events)
