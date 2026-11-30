"""Lineage precedence, liftover links and joint inference over derivation links."""
import os
import random

from assemblytrace.claims import Resolver, parse_command, derive, joint_attribution
from assemblytrace.project import run_project

RNG = random.Random(31)


def _rand(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


def _edit(s, n, rng):
    s = list(s)
    for p in rng.sample(range(100, len(s) - 100), n):
        s[p] = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[s[p]]
    return ''.join(s)


def _fa(path, seqs, mtime):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(''.join(f'>{n}\n{s}\n' for n, s in seqs.items()))
    os.utime(path, (mtime, mtime))


def test_liftover_commands_claim_their_target_and_make_no_same_version_link():
    r = Resolver(['asm/v1.fa', 'asm/v2.fa', 'ann/ref.gff3', 'ann/v2.gff3', 'ann/p.faa'], 'p')
    st = parse_command('liftoff -g ann/ref.gff3 -o ann/v2.gff3 asm/v2.fa asm/v1.fa  # transfer', r)
    assert st['lift'] and st['lift_target'] == 'asm/v2.fa'
    st2 = parse_command('assemblytrace lift ann/ref.gff3 --from asm/v1.fa --to asm/v2.fa --output ann/v2.gff3 2> log.txt', r)
    assert st2['lift'] and st2['lift_target'] == 'asm/v2.fa' and ('file', 'ann/v2.gff3') in st2['outputs']
    arts = [{'relpath': x, 'kind': k} for x, k in (('asm/v1.fa', 'assembly'), ('asm/v2.fa', 'assembly'),
                                                  ('ann/ref.gff3', 'gff'), ('ann/v2.gff3', 'gff'))]
    for s_, st_ in ((st, 'run.sh'), (st2, 'run.sh')):
        s_.update(source=st_, line=1, command='x')
    claims, lineage, links, copies = derive([st, st2], arts, {'asm/v1.fa': 'v1', 'asm/v2.fa': 'v2'}, lambda a, b: a == b)
    assert {c['version'] for c in claims['ann/v2.gff3']} == {'v2'}
    assert links and all(l['kind'] == 'lifted' for l in links)


def test_joint_inference_needs_both_ends_and_reports_the_link():
    def att(name, ll):
        return {'relpath': name, 'attribution': {'status': 'decisive', 'log_likelihood': ll, 'groups': {}}}
    A = att('a.vcf', {'v1': 0.0, 'v2': -20.0})
    B = att('b.bam', {'v1': -20.0, 'v2': 0.0})
    C = {'relpath': 'c.gff', 'attribution': {'status': 'no_evidence'}}
    j = joint_attribution([A, B, C], [{'a': 'a.vcf', 'b': 'b.bam', 'kind': 'derived_from'},
                                      {'a': 'c.gff', 'b': 'b.bam', 'kind': 'derived_from'}], lambda x, y: x == y)
    assert j['breaks'][0]['files'] == ['a.vcf', 'b.bam'] and j['breaks'][0]['level'] == 'break'
    assert j['inherited']['c.gff']['version'] == 'v2'
    lifted = joint_attribution([A, B], [{'a': 'a.vcf', 'b': 'b.bam', 'kind': 'lifted'}], lambda x, y: x == y)
    assert lifted['breaks'] == []


def test_branches_make_the_latest_ambiguous_and_declaring_it_settles(tmp_path):
    root = tmp_path / 'p'
    base = {'c': _rand(20000)}
    rng = random.Random(4)
    medaka = {'c': _edit(base['c'], 20, rng)}
    racon = {'c': _edit(base['c'], 25, rng)}                    # an abandoned branch from the draft
    final = {'c': _edit(medaka['c'], 5, rng)}
    _fa(root / 'asm' / 'draft.fa', base, 1000)
    _fa(root / 'asm' / 'racon.fa', racon, 2000)
    _fa(root / 'asm' / 'medaka.fa', medaka, 3000)
    _fa(root / 'asm' / 'final.fa', final, 1500)                 # copied later without -p: an older time
    r = run_project(root, tmp_path / 'o1', quiet=True)
    assert r['graph']['latest_status'] == 'ambiguous' and r['verdict']['status'] != 'pass'
    r2 = run_project(root, tmp_path / 'o2', quiet=True, latest='asm/final.fa')
    vid = {f: v['id'] for v in r2['graph']['versions'] for f in v['files']}
    assert r2['graph']['latest'] == vid['asm/final.fa'] and r2['graph']['latest_status'] == 'declared'
    # one contig, same name and no header marks: the sequences do not tell which version was made from which,
    # so no parent is claimed; the true source is among the candidates of each
    g = {v['id']: v for v in r2['graph']['versions']}
    assert all(v['parent'] is None for v in g.values())
    assert vid['asm/medaka.fa'] in g[vid['asm/final.fa']]['parent_candidates']
    assert vid['asm/draft.fa'] in g[vid['asm/medaka.fa']]['parent_candidates']


def test_recorded_lineage_orients_against_file_times(tmp_path):
    root = tmp_path / 'p'
    base = {'c': _rand(20000)}
    pol = {'c': _edit(base['c'], 10, random.Random(5))}
    _fa(root / 'asm' / 'draft.fa', base, 5000)                  # times reversed by a copy
    _fa(root / 'asm' / 'polished.fa', pol, 1000)
    (root / 'run.sh').write_text('medaka_consensus -i reads.fq -d asm/draft.fa -o asm/polished.fa\n')
    r = run_project(root, tmp_path / 'o', quiet=True)
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    assert r['graph']['latest'] == vid['asm/polished.fa'] and r['graph']['latest_status'] == 'recorded'


def test_nextflow_task_directories_record_lineage_and_published_copies(tmp_path):
    root = tmp_path / 'p'
    base = {'c': _rand(20000)}
    pol = {'c': _edit(base['c'], 10, random.Random(6))}
    _fa(root / 'asm' / 'draft.fa', base, 5000)                   # file times would orient the lineage wrongly
    task = root / 'work' / 'a1' / '0f3c9e2d4b5a6978'
    task.mkdir(parents=True)
    (task / '.command.sh').write_text('#!/bin/bash -ue\nmedaka_consensus -i reads.fq -d draft.fa -o out -t 4\ncp out/consensus.fasta polished.fa\n')
    (task / '.command.run').write_text('#!/bin/bash\n# NEXTFLOW TASK: POLISH:MEDAKA (sample1)\n')
    (task / '.exitcode').write_text('0')
    try:
        os.symlink(root / 'asm' / 'draft.fa', task / 'draft.fa')     # Nextflow stages inputs as links
    except OSError as exc:
        import pytest
        pytest.skip(f'symlink unsupported: {exc}')
    _fa(task / 'polished.fa', pol, 1000)
    (root / 'results').mkdir()
    (root / 'results' / 'polished.fa').write_bytes((task / 'polished.fa').read_bytes())   # publishDir, mode copy
    os.utime(root / 'results' / 'polished.fa', (1000, 1000))
    r = run_project(root, tmp_path / 'o', quiet=True)
    kinds = {a['relpath']: a['kind'] for a in r['scan']['artefacts']}
    assert kinds['work/a1/0f3c9e2d4b5a6978/.command.sh'] == 'nextflow_task'
    assert not any(k.startswith('work/') and not k.endswith('.command.sh') for k in kinds)   # nothing else of work/
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    assert r['graph']['latest'] == vid['results/polished.fa'] and r['graph']['latest_status'] == 'recorded'


def _fa_h(path, contigs, t, desc=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(''.join(f'>{n}{(" " + desc[n]) if desc and desc.get(n) else ""}\n{s}\n' for n, s in contigs.items()))
    os.utime(path, (t, t))


def test_inherited_layout_narrows_the_sources_but_never_names_one(tmp_path):
    rng = random.Random(11)
    draft = {f'contig_{i}': _rand(4000 + 1000 * i) for i in range(1, 6)}
    racon = {n: _edit(s, 8, rng) for n, s in draft.items() if n != 'contig_5'}          # Racon dropped contig_5
    tags = {n: f'LN:i:{len(s)} RC:i:40 XC:f:0.990000' for n, s in racon.items()}
    medaka = dict(sorted(((n, _edit(s, 6, rng)) for n, s in racon.items()), key=lambda x: -len(x[1])))  # reordered
    poly = {n: _edit(s, 3, rng) for n, s in medaka.items()}
    root = tmp_path / 'p'
    _fa_h(root / 'asm' / 'flye.fa', draft, 5000)
    _fa_h(root / 'asm' / 'racon.fa', racon, 1000, tags)       # file times reversed on purpose
    _fa_h(root / 'asm' / 'medaka.fa', medaka, 3000)
    _fa_h(root / 'asm' / 'final.fa', poly, 2000, {n: 'polypolish' for n in poly})
    r = run_project(root, tmp_path / 'o', quiet=True, latest='asm/final.fa')
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    g = {v['id']: v for v in r['graph']['versions']}
    assert all(v['parent'] is None for v in g.values())                       # nothing records a step
    assert g[vid['asm/racon.fa']]['parent_candidates'] == [vid['asm/flye.fa']]  # it lacks a contig: not the other way
    assert g[vid['asm/final.fa']]['parent_candidates'] == [vid['asm/medaka.fa']]  # Polypolish keeps order and headers
    assert vid['asm/racon.fa'] in g[vid['asm/medaka.fa']]['parent_candidates']
    # a record the layout rules out is reported
    (root / 'polish.sh').write_text('racon -t 4 reads.fq.gz r.paf asm/racon.fa > asm/flye.fa\n')
    r3 = run_project(root, tmp_path / 'o3', quiet=True, latest='asm/final.fa')
    g3 = {v['id']: v for v in r3['graph']['versions']}
    assert g3[vid['asm/flye.fa']]['parent'] == vid['asm/racon.fa']
    assert g3[vid['asm/flye.fa']]['layout_check'] == 'not_supported_by_layout'
    assert any('check the record' in f for f in r3['verdict']['findings'])
    # two versions with one layout: either could have been made from the other
    root2 = tmp_path / 'q'
    a = {'c': _rand(20000)}
    _fa_h(root2 / 'asm' / 'a.fa', a, 1000)
    _fa_h(root2 / 'asm' / 'b.fa', {'c': _edit(a['c'], 10, rng)}, 2000)
    r2 = run_project(root2, tmp_path / 'o2', quiet=True)
    assert all(v['parent'] is None for v in r2['graph']['versions'])
    assert r2['graph']['latest_status'] == 'ambiguous'


def test_script_variables_loops_and_work_files_give_the_recorded_lineage(tmp_path):
    rng = random.Random(12)
    flye = {f'contig_{i}': _rand(6000) for i in range(1, 4)}
    r1 = {n: _edit(s, 5, rng) for n, s in flye.items()}
    r2 = {n: _edit(s, 5, rng) for n, s in r1.items()}
    med = {n: _edit(s, 5, rng) for n, s in r2.items()}
    root = tmp_path / 'p'
    _fa_h(root / 'project' / 'assembly' / 'v1_flye.fasta', flye, 4000)       # rewritten on a resumed run
    _fa_h(root / 'project' / 'assembly' / 'v2_racon1.fasta', r1, 1000)
    _fa_h(root / 'project' / 'assembly' / 'v3_racon2.fasta', r2, 2000)
    _fa_h(root / 'project' / 'assembly' / 'v4_medaka.fasta', med, 3000)
    (root / 'project' / 'workflow').mkdir(parents=True)
    (root / 'project' / 'workflow' / 'assemble.sh').write_text("""#!/bin/bash
T=8
flye --nano-hq reads/ont.fq.gz -g 1m -t $T -o work/flye
cp work/flye/assembly.fasta project/assembly/v1_flye.fasta
prev=project/assembly/v1_flye.fasta
for r in 1 2; do
  out=project/assembly/v$((r+1))_racon$r.fasta
  if [ ! -s $out ]; then
    minimap2 -t $T -x map-ont $prev reads/ont.fq.gz > work/racon$r.paf
    racon -t $T reads/ont.fq.gz work/racon$r.paf $prev > $out
  fi
  prev=$out
done
PATH=/opt/medaka/bin:$PATH medaka_consensus -i reads/ont.fq.gz -d $prev -o work/medaka -t $T
cp work/medaka/consensus.fasta project/assembly/v4_medaka.fasta
for v in project/assembly/v*.fasta; do
  n=$(basename $v .fasta)
  echo $n
done
""")
    r = run_project(root / 'project', tmp_path / 'o', quiet=True)
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    g = {v['id']: v for v in r['graph']['versions']}
    p = lambda f: g[vid[f]]['parent']
    assert p('assembly/v2_racon1.fasta') == vid['assembly/v1_flye.fasta']
    assert p('assembly/v3_racon2.fasta') == vid['assembly/v2_racon1.fasta']
    assert p('assembly/v4_medaka.fasta') == vid['assembly/v3_racon2.fasta']       # through work/medaka
    assert p('assembly/v1_flye.fasta') is None and g[vid['assembly/v1_flye.fasta']]['lineage_basis'] == 'recorded_origin'
    assert r['graph']['latest'] == vid['assembly/v4_medaka.fasta'] and r['graph']['latest_status'] == 'recorded'
