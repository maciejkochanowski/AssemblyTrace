"""End-to-end check of scan, version graph, attribution, impact and exports on a
synthetic project with three assembly versions and derived artefacts."""
import gzip
import json
import random
from pathlib import Path

import pytest

from assemblytrace import seqcol
from assemblytrace.sparsediff import diff_sequences, liftover
from assemblytrace.project import run_project
from assemblytrace.prov import verify_lock

RNG = random.Random(7)


def _genome(n, length):
    return {f'ctg{i+1}': ''.join(RNG.choice('ACGT') for _ in range(length)) for i in range(n)}


def _orfs(seq, n, start=500, step=4000, length=900):
    """Plant ORFs (ATG ... TAA, no internal stops) and return the edited sequence and spans."""
    spans = []
    seq = list(seq)
    for i in range(n):
        s = start + i * step
        body = []
        while len(body) < length - 6:
            codon = ''.join(RNG.choice('ACGT') for _ in range(3))
            if codon not in ('TAA', 'TAG', 'TGA'):
                body.append(codon)
        orf = 'ATG' + ''.join(body) + 'TAA'
        seq[s - 1:s - 1 + len(orf)] = orf
        spans.append((s, s + len(orf) - 1))
    return ''.join(seq), spans


def _mutate(seq, snvs, indels, avoid=()):
    """Apply substitutions and single-base indels; return new sequence and truth events."""
    seq = list(seq)
    truth = []
    positions = sorted(RNG.sample(range(100, len(seq) - 100), snvs + indels))
    for i, p in enumerate(positions):
        if i < snvs:
            old = seq[p]
            new = RNG.choice([c for c in 'ACGT' if c != old])
            seq[p] = new
            truth.append(('SNV', p + 1))
        elif i % 3:
            truth.append(('DEL', p + 1))
            seq[p] = ''
        else:
            truth.append(('INS', p + 1))
            seq[p] = seq[p] + RNG.choice('ACGT')
    return ''.join(seq), truth


def _fasta(path, genome, gz=False):
    text = ''.join(f'>{n} synthetic\n' + '\n'.join(s[i:i + 80] for i in range(0, len(s), 80)) + '\n' for n, s in genome.items())
    if gz:
        with gzip.open(path, 'wt') as fh:
            fh.write(text)
    else:
        Path(path).write_text(text)


def _reads(path, genome, n, length=300, error=0.01):
    with gzip.open(path, 'wt') as fh:
        names = list(genome)
        for i in range(n):
            c = RNG.choice(names); s = genome[c]
            start = RNG.randrange(0, len(s) - length)
            read = list(s[start:start + length])
            for j in range(length):
                if RNG.random() < error:
                    read[j] = RNG.choice('ACGT')
            if RNG.random() < 0.5:
                read = [{'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}[x] for x in reversed(read)]
            fh.write(f'@r{i} {c}:{start}\n{"".join(read)}\n+\n{"I" * length}\n')


def _sam(path, genome, n, length=300):
    names = list(genome)
    with open(path, 'w') as fh:
        fh.write('@HD\tVN:1.6\tSO:unsorted\n')
        for c, s in genome.items():
            fh.write(f'@SQ\tSN:{c}\tLN:{len(s)}\n')
        for i in range(n):
            c = RNG.choice(names); s = genome[c]
            start = RNG.randrange(0, len(s) - length)
            fh.write(f'r{i}\t0\t{c}\t{start+1}\t60\t{length}M\t*\t0\t0\t{s[start:start+length]}\t{"I"*length}\n')


def _gff(path, genome, spans_by_contig, faa_path=None):
    lines = ['##gff-version 3']
    for c, s in genome.items():
        lines.append(f'##sequence-region {c} 1 {len(s)}')
    prots = []
    k = 0
    for c, spans in spans_by_contig.items():
        for (a, b) in spans:
            k += 1
            lines.append(f'{c}\t.\tgene\t{a}\t{b}\t.\t+\t.\tID=gene{k}')
            lines.append(f'{c}\t.\tmRNA\t{a}\t{b}\t.\t+\t.\tID=rna{k};Parent=gene{k}')
            lines.append(f'{c}\t.\tCDS\t{a}\t{b}\t.\t+\t0\tID=cds{k};Parent=rna{k};protein_id=prot{k}')
            prots.append((f'prot{k}', c, a, b))
    Path(path).write_text('\n'.join(lines) + '\n')
    return prots


def _faa(path, genome, prots):
    from assemblytrace.annotation import _translate
    with open(path, 'w') as fh:
        for pid, c, a, b in prots:
            nt = genome[c][a - 1:b]
            fh.write(f'>{pid}\n{_translate(nt)}\n')


def _vcf(path, ref_genome, alt_genome, n):
    """Records whose REF is the base of ``ref_genome`` at random positions."""
    with open(path, 'w') as fh:
        fh.write('##fileformat=VCFv4.2\n')
        for c, s in ref_genome.items():
            fh.write(f'##contig=<ID={c},length={len(s)}>\n')
        fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for c, s in ref_genome.items():
            for p in sorted(RNG.sample(range(1, len(s)), n)):
                ref = s[p - 1]
                fh.write(f'{c}\t{p}\t.\t{ref}\t{RNG.choice([x for x in "ACGT" if x != ref])}\t50\tPASS\t.\n')


@pytest.fixture(scope='module')
def project(tmp_path_factory):
    root = tmp_path_factory.mktemp('proj')
    v1 = _genome(3, 60000)
    spans = {}
    for c in v1:
        v1[c], spans[c] = _orfs(v1[c], 8)
    v2 = {}
    truth = {}
    for c in v1:
        v2[c], truth[c] = _mutate(v1[c], 25, 8)
    v3 = {f'chr_{i+1}': v2[c] for i, c in enumerate(v2)}      # renamed copy of v2
    (root / 'assembly').mkdir(); (root / 'annotation').mkdir(); (root / 'reads').mkdir(); (root / 'qc').mkdir()
    _fasta(root / 'assembly' / 'draft_v1.fasta', v1)
    _fasta(root / 'assembly' / 'polished_v2.fa.gz', v2, gz=True)
    _fasta(root / 'assembly' / 'final_renamed.fa', v3)
    _fasta(root / 'assembly' / 'final_copy.fasta', v3)
    prots = _gff(root / 'annotation' / 'genes_v1.gff3', v1, spans)
    _faa(root / 'annotation' / 'proteins_v2.faa', v2, prots)
    _reads(root / 'reads' / 'illumina_v2.fastq.gz', v2, 1500)
    _sam(root / 'reads' / 'aligned_v2.sam', v2, 800)
    _vcf(root / 'reads' / 'calls_v1.vcf', v1, v2, 40)
    first = next(iter(v1))
    _fasta(root / 'qc' / 'draft_v1.mis_contigs.fa', {first: v1[first]})   # QUAST's misassembled contigs: a subset
    (root / 'qc' / 'quast_report.tsv').write_text('Assembly\tdraft_v1\n# contigs (>= 0 bp)\t3\nTotal length (>= 0 bp)\t%d\nN50\t60000\n' % sum(len(s) for s in v1.values()))
    (root / 'qc' / 'short_summary.busco.txt').write_text('# BUSCO version is: 5.8.0\n\tC:95.0%%[S:94.0%%,D:1.0%%],F:2.0%%,M:3.0%%,n:100\n\t3\tNumber of scaffolds\n\t%d\tTotal length\n' % sum(len(s) for s in v2.values()))
    return root, v1, v2, truth


def test_seqcol_digest_is_deterministic_and_name_sensitive(tmp_path):
    g = {'a': 'ACGT' * 10, 'b': 'TTTT' * 10}
    _fasta(tmp_path / 'x.fa', g)
    _fasta(tmp_path / 'y.fa', {'b2': g['b'], 'a2': g['a']})
    dx, dy = seqcol.digest_fasta(tmp_path / 'x.fa'), seqcol.digest_fasta(tmp_path / 'y.fa')
    assert dx['seqcol_digest'] != dy['seqcol_digest']
    assert dx['level1']['sorted_sequences'] == dy['level1']['sorted_sequences']
    assert seqcol.sequence_digest('ACGT' * 10).startswith('SQ.')
    cmp = seqcol.compare(dx['level2'], dy['level2'])
    assert cmp['relation']['kind'] == 'renamed_reordered'


def test_seqcol_matches_ga4gh_reference_implementation(tmp_path):
    """Values produced by refget 0.12.0 (GA4GH reference implementation) for this FASTA."""
    (tmp_path / 'x.fa').write_text('>chr1 desc\nACGTACGTAC\nGTAC\n>chr2\nTTTTGGGGCCCCAAAA\n')
    d = seqcol.digest_fasta(tmp_path / 'x.fa')
    assert d['seqcol_digest'] == '8zbASKyFdeK9Dm2CoaglXTqblDAf8UpO'
    assert d['level1']['sequences'] == 'aKImLsQU5GpfIIXMR0EXEHQWw9zcPBT8'
    assert d['level1']['names'] == 'XEsH8IMZ09CBX17iXEWRagH50VGfARLo'
    assert d['level1']['lengths'] == 'khXs-1XWRUc2vGQ4GxVNOwtGLA95g1fN'
    assert d['level2']['sequences'][0] == 'SQ.qCXr-yryy_MfCbjrkHJQLjnU4BN0QtWX'


def test_sparse_diff_recovers_planted_events():
    base = ''.join(RNG.choice('ACGT') for _ in range(200000))
    mutated, truth = _mutate(base, 40, 20)
    d = diff_sequences(base, mutated, contig='c')
    assert d['unresolved'] is None
    found = {(e['type'], e['ref_pos']) for e in d['events']}
    hits = sum(1 for t in truth if t in found or any(abs(t[1] - e['ref_pos']) <= 8 and e['type'] == t[0] for e in d['events']))
    assert hits == len(truth)              # indels are left-aligned, so a homopolymer indel may sit a few bases left of the planted site
    assert len(d['events']) <= len(truth) + 2
    lift = liftover(d['events'])
    assert lift(1) == 1
    assert lift(len(base)) == len(mutated)


def test_scan_attributes_every_artefact(project):
    root, v1, v2, truth = project
    out = root / 'audit'
    r = run_project(root, out, quiet=True)
    versions = r['graph']['versions']
    assert len(versions) == 3
    by_file = {}
    for v in versions:
        for f in v['files']:
            by_file[f] = v['id']
    assert by_file['assembly/final_renamed.fa'] == by_file['assembly/final_copy.fasta']
    v1id, v2id, v3id = by_file['assembly/draft_v1.fasta'], by_file['assembly/polished_v2.fa.gz'], by_file['assembly/final_renamed.fa']
    kinds = {frozenset((p['a'], p['b'])): p['comparison']['relation']['kind'] for p in r['graph']['pairs']}
    assert kinds[frozenset((v2id, v3id))] == 'renamed'
    pair12 = next(p for p in r['graph']['pairs'] if {p['a'], p['b']} == {v1id, v2id})
    assert sum(len(t) for t in truth.values()) - 6 <= len(pair12['events']) <= sum(len(t) for t in truth.values()) + 6
    att = {a['relpath']: a['attribution'] for a in r['attributions']}
    assert att['annotation/genes_v1.gff3']['best'] == v1id
    # intact frames fit any version without a frame-breaking change: never confident on their own
    assert att['annotation/genes_v1.gff3']['status'] == 'substantial'
    assert att['annotation/genes_v1.gff3']['capped_from'] in ('decisive', 'very_strong', 'strong')
    assert att['annotation/genes_v1.gff3']['basis'] == 'layout_only'
    best = att['annotation/proteins_v2.faa']['best']      # v3 is a renamed copy of v2: both encode the proteins
    assert set(best if isinstance(best, list) else [best]) <= {v2id, v3id}
    assert att['reads/calls_v1.vcf']['best'] == v1id
    assert att['reads/illumina_v2.fastq.gz']['status'] == 'not_version_bound'
    assert att['reads/aligned_v2.sam']['best'] == v2id          # header names decide between the renamed copies
    assert r['graph']['latest'] in (v2id, v3id)
    assert att['qc/quast_report.tsv']['best'] == v1id
    assert att['qc/draft_v1.mis_contigs.fa']['best'] == v1id and att['qc/draft_v1.mis_contigs.fa']['status'] == 'decisive'
    assert r['curation'] and all((out / c).is_file() for c in r['curation'])
    for name in ('scan.json', 'report.html', 'attribution.tsv', 'events.tsv', 'prov.json', 'assemblytrace-ro-crate-metadata.json', 'assemblytrace.lock.json'):
        assert (out / name).is_file()
    crate = json.loads((out / 'assemblytrace-ro-crate-metadata.json').read_text())
    assert {'@id': 'https://w3id.org/ro/crate/1.2'} in crate['@graph'][0]['conformsTo']
    root_ = crate['@graph'][1]
    assert root_['@id'].startswith('file://') and all(h['@id'].startswith('file://') for h in root_['hasPart'])
    assert root_['license']['@id'] == '#license-not-specified'
    lock = json.loads((out / 'assemblytrace.lock.json').read_text())
    assert verify_lock(root, lock)['status'] == 'pass'
    (root / 'assembly' / 'draft_v1.fasta').write_text('>ctg1\nACGT\n')
    assert verify_lock(root, lock)['status'] == 'fail'
    html = (out / 'report.html').read_text()
    assert 'Attribution of artefacts' in html and '·' not in html
