"""Attribution likelihood: grouped evidence, bounded groups, goodness of fit and conflicts."""
import json
import random

from assemblytrace.attribute import (Evidence, vcf_evidence, label_versions, binom_sf, jeffreys,
                                     gff_evidence, transferred_annotation)
from assemblytrace.annotation import parse_gff

RNG = random.Random(5)


def _versions(n=2, classes=None):
    classes = classes or [f'c{i}' for i in range(1, n + 1)]
    return [{'id': f'v{i}', 'content_class': classes[i - 1], 'files': [f'asm/v{i}.fa']} for i in range(1, n + 1)]


def test_many_items_in_one_group_are_bounded():
    vs = _versions(2)
    few, many = Evidence(vs), Evidence(vs)
    few.add('ref_alleles', {'v1'})
    for _ in range(2000):
        many.add('ref_alleles', {'v1'})
    a, b = few.summary(), many.summary()
    assert b['log10_bayes_factor'] < 2.6               # one group cannot exceed about V(1-d)/d
    assert b['log10_bayes_factor'] >= a['log10_bayes_factor']
    json.dumps(b, allow_nan=False)                      # never Infinity or NaN


def test_independent_groups_multiply():
    vs = _versions(2)
    ev = Evidence(vs)
    ev.add('header', {'v1'}, 0.001)
    for _ in range(30):
        ev.add('ref_alleles', {'v1'})
    ev.observe('ref_alleles', 40)                    # records every version fits: no item, but tested places
    s = ev.summary()
    assert s['status'] == 'decisive' and s['best'] == 'v1'
    assert set(s['groups']) == {'header', 'ref_alleles'}


def test_few_tested_places_are_not_confident():
    """30 REF alleles fit v1, but a version that is not listed is seen only where the file tests a base."""
    vs = _versions(2)
    ev = Evidence(vs)
    for _ in range(30):
        ev.add('ref_alleles', {'v1'})
    s = ev.summary()
    assert s['best'] == 'v1' and s['status'] == 'substantial'
    assert s['basis'] == 'content_sparse' and s['capped_from'] == 'decisive'


def test_mixed_file_is_inconsistent_with_every_version():
    vs = _versions(3)
    ev = Evidence(vs)
    for _ in range(90):
        ev.add('ref_alleles', {'v1'})
    for _ in range(60):
        ev.add('ref_alleles', {'v3'})                  # calls against v1 and v3 concatenated
    s = ev.summary()
    assert s['status'] == 'inconsistent_with_every_version' and s['best'] is None
    assert s['closest'] == {'group': 'ref_alleles', 'version': 'v1', 'inconsistent': 60, 'items': 150}


def test_file_made_from_a_version_not_kept_matches_none():
    vs = _versions(2)
    ev = Evidence(vs)
    ev.add('header', {'v1', 'v2'} - {'v1', 'v2'})      # names or lengths fit no version
    for _ in range(20):
        ev.add('ref_alleles', set())
    assert ev.summary()['status'] == 'matches_no_version'


def test_header_digest_against_many_md_bases_is_a_conflict():
    vs = _versions(3)
    ev = Evidence(vs)
    ev.add('header', {'v1'}, 0.001)
    for _ in range(300):
        ev.add('md_bases', {'v3'})
    s = ev.summary()
    assert s['status'] == 'conflicting_evidence' and s['best'] is None
    assert s['conflicting_groups']


def test_jeffreys_scale_and_binomial_tail():
    assert [jeffreys(x) for x in (2.0, 1.6, 1.0, 0.6, 0.1)] == ['decisive', 'very_strong', 'strong', 'substantial', 'weak']
    assert abs(binom_sf(1, 1, 0.01) - 0.01) < 1e-12
    assert binom_sf(0, 10, 0.3) == 1.0
    assert binom_sf(3, 100, 0.01) < 0.1


def test_prior_is_uniform_over_content_classes():
    vs = _versions(3, classes=['a', 'a', 'b'])       # v1 and v2 hold the same sequences under other names
    s = Evidence(vs)
    pri = s.log_prior
    assert abs(sum(2.718281828 ** x for x in pri.values()) - 1) < 1e-6
    assert pri['v1'] == pri['v2'] < pri['v3']


def test_labels_match_path_tokens_not_substrings():
    vs = [{'id': 'v1', 'files': ['flye/assembly.fasta']}, {'id': 'v2', 'files': ['medaka/polished_assembly.fasta']}]
    assert label_versions('minimap2 -ax map-ont /scratch/run7/medaka/polished_assembly.fasta reads.fq.gz', vs) == {'v2'}
    assert label_versions('bwa mem flye/assembly.fasta r1.fq', vs) == {'v1'}
    assert label_versions('polished_assembly', vs, stems=True) == {'v2'}
    assert label_versions('polished_assembly', vs) == set()


def test_vcf_ref_with_reduced_ambiguity_code_is_consistent(tmp_path):
    seqs = {'v1': {'c': 'ACGRTACGTA'}, 'v2': {'c': 'ACGTTACGTA'}}
    vs = [{'id': 'v1', 'names': ['c'], 'lengths': [10], 'files': ['v1.fa'], 'sequence_digests': [], 'md5': []},
          {'id': 'v2', 'names': ['c'], 'lengths': [10], 'files': ['v2.fa'], 'sequence_digests': [], 'md5': []}]
    vcf = tmp_path / 'x.vcf'
    vcf.write_text('##fileformat=VCFv4.2\n##contig=<ID=c,length=10>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                   'c\t4\t.\tA\tG\t.\t.\t.\n')
    ev = Evidence(vs)
    out = vcf_evidence(vcf, {'names': ['c'], 'lengths': [10]}, vs, ev, lambda v: seqs[v], {'v1', 'v2'})
    assert out['consistent'] == {'v1': 1}               # R is written as A in VCF (VCF 4.3 1.6.1)


def test_transferred_gene_models_give_no_frame_evidence(tmp_path):
    g = tmp_path / 'lifted.gff3'
    g.write_text('##gff-version 3\nc\tLiftoff\tgene\t1\t9\t.\t+\t.\tID=g1;coverage=1.0;valid_ORF=False\n'
                 'c\tLiftoff\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=g1\n')
    recs = parse_gff(g)
    assert transferred_annotation(recs)
    vs = [{'id': 'v1', 'names': ['c'], 'lengths': [9]}, {'id': 'v2', 'names': ['c'], 'lengths': [9]}]
    graph = {'pairs': [{'a': 'v1', 'b': 'v2', 'events': [{'contig': 'c', 'ref_pos': 4, 'alt_pos': 4, 'ref': 'A', 'alt': 'C', 'type': 'SNV'}]}]}
    ev = Evidence(vs)
    out = gff_evidence(g, vs, graph, ev, lambda v: {'c': 'ATGTAACCC' if v == 'v1' else 'ATGCAACCC'}, {'v1', 'v2'}, records=recs)
    assert 'not_used' in out['cds_frame'] and not ev


def test_gtf_attributes_parse(tmp_path):
    g = tmp_path / 'a.gtf'
    g.write_text('c\tsrc\ttranscript\t1\t9\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
                 'c\tsrc\tCDS\t1\t9\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
                 'c\tsrc\tgene\t1\t9\t.\t+\t.\tID=g2;Name=x;\n')
    recs = parse_gff(g)
    assert recs[1]['parents'] == ['t1'] and recs[0]['attributes']['ID'] == 't1'
    assert recs[2]['attributes'] == {'ID': 'g2', 'Name': 'x'}


def _bam(path, seqs, n, rng, length=100):
    import pysam
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': c, 'LN': len(s)} for c, s in seqs.items()]}
    c = next(iter(seqs))
    starts = sorted(rng.randrange(0, len(seqs[c]) - length) for _ in range(n))
    with pysam.AlignmentFile(str(path), 'wb', header=header) as out:
        for i, st in enumerate(starts):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f'r{i}'; a.query_sequence = seqs[c][st:st + length]; a.flag = 0
            a.reference_id = 0; a.reference_start = st; a.mapping_quality = 60; a.cigar = [(0, length)]
            a.query_qualities = pysam.qualitystring_to_array('I' * length); a.set_tag('MD', str(length))
            out.write(a)
    pysam.index(str(path))


def test_md_tags_attribute_bams_between_substitution_only_versions(tmp_path):
    pytest = __import__('pytest')
    pytest.importorskip('pysam')
    from assemblytrace.attribute import md_evidence, _version_seqs
    from assemblytrace.sparsediff import diff_sequences
    rng = random.Random(9)
    base = ''.join(rng.choice('ACGT') for _ in range(20000))
    def mutate(s, k, adjacent=False):
        x = list(s)
        for p in rng.sample(range(100, len(s) - 100), k):
            for q in ((p, p + 1) if adjacent else (p,)):
                x[q] = rng.choice([b for b in 'ACGT' if b != x[q]])
        return ''.join(x)
    seqs = {'v1': {'c': base}}
    seqs['v2'] = {'c': mutate(base, 40, adjacent=True)}
    seqs['vx'] = {'c': mutate(seqs['v2']['c'], 60)}             # never listed: a negative control
    versions = []
    for v in ('v1', 'v2'):
        p = tmp_path / f'{v}.fa'
        p.write_text(f'>c\n{seqs[v]["c"]}\n')
        versions.append({'id': v, 'names': ['c'], 'lengths': [20000], 'representative': str(p), 'content_class': v,
                         'files': [str(p)]})
    d = diff_sequences(base, seqs['v2']['c'], contig='c')
    graph = {'pairs': [{'a': 'v1', 'b': 'v2', 'events': d['events']}]}
    got = {}
    for v in ('v1', 'v2', 'vx'):
        _bam(tmp_path / f'{v}.bam', seqs[v], 600, rng)
        ev = Evidence(versions)
        out = md_evidence(tmp_path / f'{v}.bam', 'bam', versions, graph, ['v1', 'v2'], ev, _version_seqs(versions))
        got[v] = (ev.summary(), out)
    assert got['v1'][0]['best'] == 'v1' and got['v2'][0]['best'] == 'v2'
    assert got['v1'][1]['sites_checked'] > 20
    assert got['vx'][0]['status'] == 'inconsistent_with_every_version' and got['vx'][1]['reads_fitting_no_version'] > 3


def test_md_tags_separate_equal_length_versions_that_differ_by_an_indel_pair(tmp_path):
    """Equal names and lengths, no substitution: only the numbering between an insertion and a deletion differs."""
    pytest = __import__('pytest')
    pytest.importorskip('pysam')
    from assemblytrace.attribute import md_evidence, _version_seqs
    from assemblytrace.sparsediff import diff_sequences
    rng = random.Random(12)
    r = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    r1, r2, r3 = r(90000), r(6000), r(200000 - 96000 - 1200)
    base = r1 + 'TAAA' * 150 + r2 + 'GGAA' * 150 + r3          # the indels sit in repeats longer than a read
    shifted = r1 + 'TAAA' * 151 + r2 + 'GGAA' * 149 + r3
    seqs = {'v1': {'c': base}, 'v2': {'c': shifted}}
    versions = []
    for v in ('v1', 'v2'):
        p = tmp_path / f'{v}.fa'
        p.write_text(f'>c\n{seqs[v]["c"]}\n')
        versions.append({'id': v, 'names': ['c'], 'lengths': [200000], 'representative': str(p), 'content_class': v,
                         'files': [str(p)]})
    d = diff_sequences(base, shifted, contig='c')
    assert {e['type'] for e in d['events']} <= {'INS', 'DEL', 'COMPLEX'}
    graph = {'pairs': [{'a': 'v1', 'b': 'v2', 'events': d['events']}]}
    for v in ('v1', 'v2'):
        _bam(tmp_path / f'{v}.bam', seqs[v], 4000, rng)
        ev = Evidence(versions)
        out = md_evidence(tmp_path / f'{v}.bam', 'bam', versions, graph, ['v1', 'v2'], ev, _version_seqs(versions))
        assert ev.summary()['best'] == v and out['sites_checked'] > 10, (v, out, ev.summary())


def test_same_coordinate_follows_net_indels():
    from assemblytrace.attribute import _same_coordinate
    ev = [{'contig': 'c', 'type': 'INS', 'ref_pos': 10, 'ref': '', 'alt': 'AA'},
          {'contig': 'c', 'type': 'DEL', 'ref_pos': 50, 'ref': 'GG', 'alt': ''},
          {'contig': 'c', 'type': 'COMPLEX', 'ref_pos': 80, 'ref': 'ACG', 'alt': 'TTT'}]
    f = _same_coordinate(ev)
    assert f('c', 10) and not f('c', 11) and not f('c', 49)       # shifted by the insertion
    assert not f('c', 50) and not f('c', 51)                        # deleted bases
    assert f('c', 52) and f('c', 81) and f('c', 200) and f('d', 11)  # the deletion cancels it; equal-length changes keep numbers


def test_merqury_per_scaffold_totals_pick_the_version(tmp_path):
    from assemblytrace.formats import describe_merqury
    from assemblytrace.attribute import kmer_total_evidence
    vs = [{'id': 'v1', 'names': ['c1', 'c2', 'c3'], 'lengths': [1000, 2000, 3000], 'content_class': 'a'},
          {'id': 'v2', 'names': ['c1', 'c2', 'c3'], 'lengths': [1000, 2001, 3000], 'content_class': 'b'}]
    q = tmp_path / 'run.v2.qv'
    q.write_text(''.join(f'{n}\t3\t{L - 20}\t55.1\t3e-6\n' for n, L in (('c1', 1000), ('c2', 2001), ('c3', 3000))))
    d = describe_merqury(q)
    assert d['kmer_totals'] == {'c1': 980, 'c2': 1981, 'c3': 2980} and d['sides'][0]['names'] == ['c1', 'c2', 'c3']
    ev = Evidence(vs)
    assert kmer_total_evidence(d['kmer_totals'], vs, ev, {'v1', 'v2'})['versions'] == ['v2']
    s = (tmp_path / 'run.qv'); s.write_text('asm_v2\t120\t5000000\t52.3\t5e-6\n')
    assert describe_merqury(s)['sides'][0]['labels'] == ['asm_v2'] and 'kmer_totals' not in describe_merqury(s)


def test_prodigal_proteins_link_to_their_gff_through_the_id_field(tmp_path):
    from assemblytrace.project import run_project
    rng = random.Random(5)
    codons = [c for c in (a + b + d for a in 'ACGT' for b in 'ACGT' for d in 'ACGT') if c not in ('TAA', 'TAG', 'TGA')]
    genes, gff = [], ['##gff-version 3']
    seq = ''.join(rng.choice('ACGT') for _ in range(300))
    for g in range(6):
        start = len(seq) + 1
        cds = 'ATG' + ''.join(rng.choice(codons) for _ in range(150)) + 'TAA'
        seq += cds + ''.join(rng.choice('ACGT') for _ in range(200))
        genes.append((start, start + len(cds) - 1))
        gff.append(f'contig_1\tProdigal_v2.6.3\tCDS\t{start}\t{start + len(cds) - 1}\t50.0\t+\t0\tID=1_{g + 1};partial=00')
    v1 = seq
    x = list(seq)
    for s, _ in genes:                                    # first base of codon 10 in every gene: amino acid changes
        p = s - 1 + 30
        x[p] = {'A': 'C', 'C': 'G', 'G': 'C', 'T': 'G'}[x[p]]
    v2 = ''.join(x)
    from assemblytrace.annotation import _translate
    (tmp_path / 'assembly').mkdir(); (tmp_path / 'annotation').mkdir()
    (tmp_path / 'assembly' / 'draft.fasta').write_text(f'>contig_1\n{v1}\n')
    (tmp_path / 'assembly' / 'polished.fasta').write_text(f'>contig_1\n{v2}\n')
    (tmp_path / 'annotation' / 'genes.gff').write_text('\n'.join(gff) + '\n')
    faa = []
    for g, (s, e) in enumerate(genes):
        prot = _translate(v2[s - 1:e]) + '*'
        faa.append(f'>contig_1_{g + 1} # {s} # {e} # 1 # ID=1_{g + 1};partial=00;start_type=ATG\n{prot}')
    (tmp_path / 'annotation' / 'proteins.faa').write_text('\n'.join(faa) + '\n')
    r = run_project(tmp_path, tmp_path / 'audit', quiet=True)
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    att = {a['relpath']: a for a in r['attributions']}
    p = att['annotation/proteins.faa']
    assert p['detail']['protein']['proteins_linked'] == 6
    assert p['attribution']['best'] == vid['assembly/polished.fasta']


def test_gffread_proteins_of_spliced_lifted_models_pick_their_version(tmp_path):
    """gffread -y writes '.' for a stop codon; proteins named by transcript ID link to a Liftoff GFF of
    spliced models (gene, mRNA, exon, CDS) and are compared with what each version encodes."""
    from assemblytrace.project import run_project
    from assemblytrace.annotation import _translate
    rng = random.Random(7)
    codons = [c for c in (a + b + d for a in 'ACGT' for b in 'ACGT' for d in 'ACGT') if c not in ('TAA', 'TAG', 'TGA')]
    seq = ''.join(rng.choice('ACGT') for _ in range(400))
    gff, models = ['##gff-version 3'], []
    for g in range(6):
        e1 = 'ATG' + ''.join(rng.choice(codons) for _ in range(60))
        intron = 'GT' + ''.join(rng.choice('ACGT') for _ in range(80)) + 'AG'
        e2 = ''.join(rng.choice(codons) for _ in range(90)) + 'TAA'
        s1 = len(seq) + 1; seq += e1; s2 = len(seq) + len(intron) + 1; seq += intron + e2
        end = len(seq); seq += ''.join(rng.choice('ACGT') for _ in range(300))
        models.append(((s1, s1 + len(e1) - 1), (s2, end)))
        t = f'rna-{g + 1}'
        gff += [f'c1\tLiftoff\tgene\t{s1}\t{end}\t.\t+\t.\tID=gene-{g + 1};coverage=1.0;valid_ORFs=1',
                f'c1\tLiftoff\tmRNA\t{s1}\t{end}\t.\t+\t.\tID={t};Parent=gene-{g + 1};valid_ORF=True',
                f'c1\tLiftoff\texon\t{s1}\t{s1 + len(e1) - 1}\t.\t+\t.\tParent={t}',
                f'c1\tLiftoff\texon\t{s2}\t{end}\t.\t+\t.\tParent={t}',
                f'c1\tLiftoff\tCDS\t{s1}\t{s1 + len(e1) - 1}\t.\t+\t0\tID=cds-{t};Parent={t}',
                f'c1\tLiftoff\tCDS\t{s2}\t{end}\t.\t+\t0\tID=cds-{t};Parent={t}']
    x = list(seq)
    for (s1, _), _ in models:                              # codon 10 of every gene changes its amino acid
        p = s1 - 1 + 30
        x[p] = {'A': 'C', 'C': 'G', 'G': 'C', 'T': 'G'}[x[p]]
    v1, v2 = seq, ''.join(x)
    (tmp_path / 'assembly').mkdir(); (tmp_path / 'annotation').mkdir()
    (tmp_path / 'assembly' / 'draft.fasta').write_text(f'>c1\n{v1}\n')
    (tmp_path / 'assembly' / 'polished.fasta').write_text(f'>c1\n{v2}\n')
    (tmp_path / 'annotation' / 'genes.gff3').write_text('\n'.join(gff) + '\n')
    faa = []
    for g, ((a1, b1), (a2, b2)) in enumerate(models):
        prot = _translate(v2[a1 - 1:b1] + v2[a2 - 1:b2]) + '.'
        faa.append(f'>rna-{g + 1}\n{prot}')
    (tmp_path / 'annotation' / 'proteins.faa').write_text('\n'.join(faa) + '\n')
    r = run_project(tmp_path, tmp_path / 'audit', quiet=True)
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    p = {a['relpath']: a for a in r['attributions']}['annotation/proteins.faa']
    assert 'error' not in p['detail']
    assert p['detail']['protein']['proteins_linked'] == 6
    assert p['attribution']['best'] == vid['assembly/polished.fasta']


def test_protein_alignments_give_no_frame_evidence(tmp_path):
    """miniprot (compleasm) alignments carry Target= and keep frameshifts: not gene predictions."""
    g = tmp_path / 'miniprot_output.gff'
    g.write_text('##gff-version 3\nc\tminiprot\tmRNA\t1\t9\t50\t+\t.\tID=MP1;Frameshift=1;Target=p1 1 3\n'
                 'c\tminiprot\tCDS\t1\t9\t50\t+\t0\tParent=MP1;Target=p1 1 3\n')
    recs = parse_gff(g)
    assert transferred_annotation(recs)
    vs = [{'id': 'v1', 'names': ['c'], 'lengths': [9]}, {'id': 'v2', 'names': ['c'], 'lengths': [9]}]
    graph = {'pairs': [{'a': 'v1', 'b': 'v2', 'events': [{'contig': 'c', 'ref_pos': 4, 'alt_pos': 4, 'ref': 'A', 'alt': 'C', 'type': 'SNV'}]}]}
    ev = Evidence(vs)
    out = gff_evidence(g, vs, graph, ev, lambda v: {'c': 'ATGTAACCC' if v == 'v1' else 'ATGCAACCC'}, {'v1', 'v2'}, records=recs)
    assert 'not_used' in out['cds_frame'] and not ev


def test_quast_transposed_misassembly_report_is_one_file(tmp_path):
    from assemblytrace.scan import _quast_descriptor
    t = tmp_path / 'transposed_report_misassemblies.tsv'
    t.write_text('Assembly\t# misassemblies\t# contig misassemblies\t# local misassemblies\n'
                 'v1_flye\t97\t97\t351\n')
    d = _quast_descriptor(t)
    assert 'sides' not in d and d['report_label'] == 'v1_flye'


def test_gffread_protein_of_a_frameshifted_model_is_compared_by_its_complete_codons():
    """A Liftoff model carried onto a draft with an indel has a CDS length that is not a multiple of three;
    gffread writes the translation of its complete codons, so the protein is compared with that."""
    from assemblytrace.attribute import protein_evidence, Evidence
    from assemblytrace.annotation import _translate
    rng = random.Random(11)
    codons = [c for c in (a + b + d for a in 'ACGT' for b in 'ACGT' for d in 'ACGT') if c not in ('TAA', 'TAG', 'TGA')]
    cds = 'ATG' + ''.join(rng.choice(codons) for _ in range(40))
    seq = ''.join(rng.choice('ACGT') for _ in range(50)) + cds + 'AG' + ''.join(rng.choice('ACGT') for _ in range(60))
    s1 = 51; end = 50 + len(cds) + 2                      # the model ends two bases past its last codon
    gff = ['##gff-version 3', f'c\tLiftoff\tmRNA\t{s1}\t{end}\t.\t+\t.\tID=rna-1',
           f'c\tLiftoff\tCDS\t{s1}\t{end}\t.\t+\t0\tID=cds-1;Parent=rna-1']
    import tempfile, os
    g = tempfile.NamedTemporaryFile('w', suffix='.gff3', delete=False); g.write('\n'.join(gff) + '\n'); g.close()
    f = tempfile.NamedTemporaryFile('w', suffix='.faa', delete=False)
    f.write('>rna-1\n' + _translate(cds) + '.\n'); f.close()
    try:
        vs = [{'id': 'v1', 'names': ['c'], 'lengths': [len(seq)]}]
        graph = {'pairs': []}
        ev = Evidence(vs)
        out = protein_evidence(f.name, g.name, vs, graph, ev, lambda v: {'c': seq}, {'v1'})
        assert out['proteins_linked'] == 1 and out['numbering_fit'] == {'v1': 1.0}
        assert out['elsewhere_checked'] == 1 and out['elsewhere_fit_no_version'] == 0
    finally:
        os.unlink(g.name); os.unlink(f.name)


def test_cached_descriptor_of_an_earlier_version_is_recomputed(tmp_path):
    """A descriptor cached by an earlier build (the freeze-9 QUAST reader never ran on the C. elegans project
    because version-4 descriptors were reused) is replaced once DESCRIPTOR_VERSION moves on."""
    from assemblytrace.scan import scan, Cache, quick_key, DESCRIPTOR_VERSION
    (tmp_path / 'qc').mkdir()
    t = tmp_path / 'qc' / 'transposed_report_misassemblies.tsv'
    t.write_text('Assembly\t# misassemblies\t# contig misassemblies\t# local misassemblies\n'
                 'v1_flye\t97\t97\t351\n')
    cache = Cache(tmp_path)
    stale = {'path': str(t), 'kind': 'quast', 'size': t.stat().st_size, 'mtime': t.stat().st_mtime,
             'descriptor_version': DESCRIPTOR_VERSION - 1,
             'sides': [{'side': f'# col{i}', 'report_label': f'# col{i}', 'metrics': {}} for i in range(3)]}
    cache.put(quick_key(t), stale)
    r = scan(tmp_path, threads=1)
    d = [a for a in r['artefacts'] if a['kind'] == 'quast'][0]
    assert not d.get('cached') and 'sides' not in d and d['report_label'] == 'v1_flye'
    assert d['descriptor_version'] == DESCRIPTOR_VERSION
