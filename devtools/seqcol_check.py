import sys, tempfile, pathlib, json, itertools
sys.path.insert(0, 'src')
from assemblytrace import seqcol
import refget
p = pathlib.Path(tempfile.mkdtemp()) / 'x.fa'
p.write_text('>chr1 desc\nACGTACGTAC\nGTAC\n>chr2\nTTTTGGGGCCCCAAAA\n')
ours = seqcol.digest_fasta(p)
l1 = dict(ours['level1'])
obj = ours['level2']
pairs = [seqcol.canonical_json({'length': l, 'name': n}).decode() for n, l in zip(obj['names'], obj['lengths'])]
l1['name_length_pairs'] = seqcol.sha512t24u(seqcol.canonical_json(pairs))
pairs_obj = [{'length': l, 'name': n} for n, l in zip(obj['names'], obj['lengths'])]
l1['name_length_pairs_obj'] = seqcol.sha512t24u(seqcol.canonical_json(pairs_obj))
l1['sorted_name_length_pairs_obj'] = seqcol.sha512t24u(seqcol.canonical_json(sorted(pairs_obj, key=lambda d: (d['name'], d['length']))))
l1['sorted_name_length_pairs_str'] = seqcol.sha512t24u(seqcol.canonical_json(sorted(pairs)))
target = refget.digest_fasta(str(p)).digest
print('target', target)
keys = list(l1)
found = False
for n in range(1, 5):
    for combo in itertools.combinations(keys, n):
        for order in itertools.permutations(combo):
            for sep in ((',', ':'), (', ', ': ')):
                s = json.dumps({k: l1[k] for k in order}, separators=sep).encode()
                if seqcol.sha512t24u(s) == target:
                    print('MATCH keys', order, 'sep', sep); found = True
print('found', found)
try:
    import gtars.refget as g
    print([n for n in dir(g) if not n.startswith('_')])
except Exception as e:
    print('gtars', e)
import refget, inspect
src = inspect.getsource(refget.digest_fasta)
print(src[:1500])
