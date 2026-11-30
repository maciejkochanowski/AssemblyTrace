"""Reading-frame fit of real-world annotations: per-exon CDS IDs, a mis-written phase, another genetic code and the
few broken models a correct annotation carries must not make a GFF fit no version."""
import random

from assemblytrace.annotation import parse_gff
from assemblytrace.attribute import Evidence, gff_evidence

STOPS = {'TAA', 'TAG', 'TGA'}
CODONS = [a + b + c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT' if a + b + c not in STOPS]


def _genome(tmp_path, n_genes=80, *, broken=0, exons=1, phase='zero', tga_sense=False, seed=1):
    rnd = random.Random(seed)
    seq, lines = ['GCGC' * 10], ['##gff-version 3']
    pos = len(seq[0]) + 1
    for i in range(n_genes):
        codons = ['ATG'] + [rnd.choice(CODONS) for _ in range(60)] + ['TAA']
        if tga_sense:                                  # code 4: TGA reads as tryptophan
            codons[20] = codons[40] = 'TGA'
        if i < broken:
            codons[30] = 'TAG'
        cds = ''.join(codons)
        cut = 50 if exons == 2 else len(cds)
        parts = [cds[:cut], cds[cut:]] if exons == 2 else [cds]
        lines.append(f'c\tsrc\tgene\t{pos}\t.\t.\t+\t.\tID=g{i}')
        lines.append(f'c\tsrc\tmRNA\t{pos}\t.\t.\t+\t.\tID=g{i}.t1;Parent=g{i}')
        done = 0
        for k, part in enumerate(parts, 1):
            start, end = pos, pos + len(part) - 1
            ph = (3 - done % 3) % 3 if phase == 'zero' else start % 3
            lines.append(f'c\tsrc\tCDS\t{start}\t{end}\t.\t+\t{ph}\tID=g{i}.t1.CDS{k};Parent=g{i}.t1')
            seq.append(part)
            done += len(part)
            pos = end + 1
            if k < len(parts):
                intron = 'GTAAGT' + 'T' * 40 + 'TTTCAG'
                seq.append(intron)
                pos += len(intron)
        spacer = 'GCGC' * 5
        seq.append(spacer)
        pos += len(spacer)
    seq.append('GCGC' * 10)
    contig = ''.join(seq)
    lines = [l.replace('\t.\t.\t+', f'\t{len(contig)}\t.\t+') for l in lines]
    g = tmp_path / 'a.gff3'
    g.write_text('\n'.join(lines) + '\n')
    vs = [{'id': 'v1', 'names': ['c'], 'lengths': [len(contig)]}]
    ev = Evidence(vs)
    out = gff_evidence(g, vs, {'pairs': []}, ev, lambda v: {'c': contig}, {'v1'}, records=parse_gff(g))
    return out, ev.summary()['status'] if ev else 'no_evidence'


def test_per_exon_cds_ids_form_one_model(tmp_path):
    out, status = _genome(tmp_path, exons=2)
    assert out['elsewhere_checked'] == 80 and out['elsewhere_broken_under_every_version'] == 0
    assert status == 'no_evidence'


def test_a_few_broken_models_still_fit_but_many_do_not(tmp_path):
    out, status = _genome(tmp_path, broken=1)
    assert out['elsewhere_broken_under_every_version'] == 1
    assert status not in ('inconsistent_with_every_version', 'matches_no_version')
    out, status = _genome(tmp_path, broken=30)
    assert out['elsewhere_broken_under_every_version'] == 30 and status == 'inconsistent_with_every_version'


def test_phase_column_holding_the_contig_frame(tmp_path):
    out, status = _genome(tmp_path, phase='contig')
    assert out['elsewhere_broken_under_every_version'] == 0


def test_mycoplasma_code(tmp_path):
    out, status = _genome(tmp_path, tga_sense=True)
    assert out['genetic_code'] == 4 and out['elsewhere_broken_under_every_version'] == 0


def test_hard_masked_bases_are_no_observation(tmp_path):
    from assemblytrace.attribute import _open_frame
    seg = [{'seqid': 'c', 'start': 1, 'end': 9, 'strand': '+', 'phase': '0', 'attributes': {}}]
    assert _open_frame(seg, 'ATGNNNTAA', 1) is None
    assert _open_frame(seg, 'ATGTAGTAA', 1) is False
    assert _open_frame(seg, 'ATGCCCTAA', 1) is True


def test_stop_split_by_an_intron_and_models_of_no_whole_codons():
    from assemblytrace.attribute import _open_frame
    # exon 1 ends with TA, exon 2 starts with G...: TAG split by the intron (AUGUSTUS writes such models)
    seq = 'ATGCCCTA' + 'GTAAGTTTTTTTTTTTTTCAG' + 'GCCCTAA'
    segs = [{'seqid': 'c', 'start': 1, 'end': 8, 'strand': '+', 'phase': '0', 'attributes': {}},
            {'seqid': 'c', 'start': 30, 'end': 36, 'strand': '+', 'phase': '1', 'attributes': {}}]
    assert _open_frame(segs, seq, 1) is True
    one = [{'seqid': 'c', 'start': 1, 'end': 10, 'strand': '+', 'phase': '0', 'attributes': {}}]
    assert _open_frame(one, 'ATGCCCCCCTAA', 1) is None          # 10 bases: no whole number of codons


def test_sequence_regions_written_as_feature_spans_are_bounds(tmp_path):
    g = tmp_path / 'tritryp.gff'
    g.write_text('##gff-version 3\n##sequence-region c 1 40\n##sequence-region d 5 30\n'
                 'c\tsrc\tgene\t1\t40\t.\t+\t.\tID=a\nd\tsrc\tgene\t5\t30\t.\t+\t.\tID=b\n')
    vs = [{'id': 'v1', 'names': ['c', 'd'], 'lengths': [100, 50]}]
    ev = Evidence(vs)
    out = gff_evidence(g, vs, {'pairs': []}, ev, lambda v: {'c': 'A' * 100, 'd': 'A' * 50}, {'v1'},
                       records=parse_gff(g))
    assert out['coordinate_versions'] == ['v1']
