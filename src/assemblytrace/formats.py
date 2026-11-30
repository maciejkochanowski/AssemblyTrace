"""Recognition and description of every file class of a genome project.

Each recognised file gets a kind and a stage. Descriptors are reduced to a
small common vocabulary so that one evidence function can attribute them:

  sides     list of {'side', 'names', 'lengths', 'max_pos', 'digests', 'md5', 'labels'}
            describing the reference coordinate system(s) a file refers to.
            Files that join two versions (PAF, chain, MUMmer delta, AGP) have
            two sides, attributed separately.
  reads     for read files: count, bases, validity, a deterministic sketch of
            read names (names whose hash falls in 1/1000 of the hash space,
            so that sketches of different files are directly comparable)
  integrity 'ok', 'empty', 'truncated', 'invalid: <reason>' or absent
  claims    command lines (for workflow records and headers)
"""
from __future__ import annotations

import os
import base64
import csv
import gzip
import hashlib
import io
import json
import re
import struct
import zlib
from pathlib import Path

SKETCH_MOD = 1000
ALL_NAMES_LIMIT = 20000          # small read files keep every name, so small projects link exactly too
FIRST_NAMES = 2000
BGZF_EOF = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')

STAGES = ('raw_reads', 'run_metadata', 'read_qc', 'assembly', 'assembly_graph', 'index', 'alignment',
          'coverage', 'variants', 'annotation', 'derived_sequences', 'functional_annotation', 'repeats',
          'scaffolding', 'assembly_qc', 'contig_tables', 'workflow', 'environment', 'metadata', 'checksums', 'other')

STAGE_OF = {
    'fastq': 'raw_reads', 'reads_fasta': 'raw_reads', 'ubam': 'raw_reads', 'raw_signal': 'raw_reads',
    'sequencing_summary': 'run_metadata', 'run_report': 'run_metadata', 'samplesheet': 'run_metadata',
    'fastqc': 'read_qc', 'fastp': 'read_qc', 'nanostats': 'read_qc', 'multiqc': 'read_qc',
    'assembly': 'assembly', 'gfa': 'assembly_graph', 'assembly_info': 'assembly_graph',
    'fai': 'index', 'dict': 'index', 'bwa_index': 'index', 'mmi': 'index', 'star_index': 'index',
    'hts_index': 'index', 'other_index': 'index',
    'bam': 'alignment', 'cram': 'alignment', 'sam': 'alignment', 'paf': 'alignment', 'chain': 'alignment',
    'delta': 'alignment',
    'bigwig': 'coverage', 'bedgraph': 'coverage',
    'vcf': 'variants', 'bcf': 'variants',
    'gff': 'annotation', 'genbank': 'annotation', 'ncbi_tbl': 'annotation', 'bed': 'annotation',
    'protein': 'derived_sequences', 'cds_fasta': 'derived_sequences', 'assembly_subset': 'derived_sequences',
    'interproscan': 'functional_annotation', 'id_table': 'functional_annotation',
    'repeatmasker_out': 'repeats', 'repeatmasker_tbl': 'repeats',
    'agp': 'scaffolding', 'pairs': 'scaffolding', 'hic': 'scaffolding',
    'busco': 'assembly_qc', 'busco_table': 'assembly_qc', 'quast': 'assembly_qc', 'merqury': 'assembly_qc',
    'workflow_script': 'workflow', 'workflow_log': 'workflow', 'snakemake_record': 'workflow', 'nextflow_task': 'workflow',
    'nextflow_trace': 'workflow', 'tool_params': 'workflow',
    'environment': 'environment', 'readme': 'metadata', 'metadata_table': 'metadata',
    'checksums': 'checksums', 'contig_table': 'contig_tables', 'msa': 'other', 'transcripts': 'other', 'other': 'other',
}

VERSION_BOUND = {'gff', 'genbank', 'ncbi_tbl', 'bed', 'protein', 'cds_fasta', 'assembly_subset', 'interproscan', 'vcf', 'bcf',
                 'bam', 'cram', 'sam', 'paf', 'chain', 'delta', 'agp', 'pairs', 'bigwig', 'bedgraph',
                 'fai', 'dict', 'bwa_index', 'mmi', 'star_index', 'gfa', 'assembly_info',
                 'repeatmasker_out', 'repeatmasker_tbl', 'busco', 'busco_table', 'quast', 'merqury', 'contig_table'}

READS = {'fastq', 'reads_fasta', 'ubam'}

_READ_NAME = re.compile(r'^([0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}'   # ONT
                        r'|m\d+[A-Za-z]?_\d+_\d+(?:_s\d+)?(?:/\d+)+(?:/ccs(?:/(?:fwd|rev))?)?.*'  # PacBio (Sequel, Revio)
                        r'|[SED]RR\d+\.\d+.*'                                                  # SRA
                        r'|[^:\s]+:\d+:[^:\s]+:\d+:\d+:\d+:\d+.*)$')                           # Illumina


def opener(path):
    with open(path, 'rb') as fh:
        magic = fh.read(2)
    if magic == b'\x1f\x8b':
        return lambda: gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return lambda: open(path, 'r', encoding='utf-8', errors='replace')


def is_bgzf(path):
    with open(path, 'rb') as fh:
        head = fh.read(18)
    return len(head) >= 16 and head[:4] == b'\x1f\x8b\x08\x04' and head[12:14] == b'BC'


def bgzf_eof_ok(path):
    with open(path, 'rb') as fh:
        fh.seek(0, 2)
        if fh.tell() < 28:
            return False
        fh.seek(-28, 2)
        return fh.read() == BGZF_EOF


def name_hash(name: str) -> int:
    return int.from_bytes(hashlib.blake2b(name.encode('utf-8', 'replace'), digest_size=8).digest(), 'little')


def normalise_read_name(name: str) -> str:
    name = name.split()[0] if name.split() else name
    return name[:-2] if name.endswith(('/1', '/2')) else name


# ---------------------------------------------------------------- detection

NAMED = [
    (re.compile(r'^sequencing_summary.*\.txt(\.gz)?$', re.I), 'sequencing_summary'),
    (re.compile(r'^(final_summary|report_).*\.(txt|json|html|md)$', re.I), 'run_report'),
    (re.compile(r'^(samplesheet|sample_sheet).*\.(csv|tsv)$|^runinfo\.xml$|^runparameters\.xml$', re.I), 'samplesheet'),
    (re.compile(r'_fastqc\.(zip|html)$', re.I), 'fastqc'),
    (re.compile(r'^nanostats.*\.txt$', re.I), 'nanostats'),
    (re.compile(r'^multiqc.*\.(html|json|txt)$', re.I), 'multiqc'),
    (re.compile(r'^assembly_info\.txt$', re.I), 'assembly_info'),
    (re.compile(r'^chrnamelength\.txt$', re.I), 'star_index'),
    (re.compile(r'^params\.json$', re.I), 'tool_params'),
    (re.compile(r'^(execution_)?trace.*\.txt$', re.I), 'nextflow_trace'),
    (re.compile(r'^(environment|env|conda).*\.ya?ml$|^requirements.*\.txt$|^dockerfile$|\.def$|^singularity', re.I), 'environment'),
    (re.compile(r'^readme(\.\w+)?$|^changelog(\.\w+)?$', re.I), 'readme'),
    (re.compile(r'^(md5sums?|sha256sums?|checksums?)(\.txt|\.md5|\.sha256)?$', re.I), 'checksums'),
    (re.compile(r'\.(md5|sha256)$', re.I), 'checksums'),
    (re.compile(r'^\.command\.(sh|run|log|err|out)$'), 'workflow_log'),
    (re.compile(r'^snakefile$', re.I), 'workflow_script'),
    (re.compile(r'^slurm-\d+.*\.(out|err)$', re.I), 'workflow_log'),
]

EXT = [
    ('.fastq.gz', 'fastq'), ('.fq.gz', 'fastq'), ('.fastq', 'fastq'), ('.fq', 'fastq'),
    ('.pod5', 'raw_signal'), ('.fast5', 'raw_signal'), ('.blow5', 'raw_signal'), ('.slow5', 'raw_signal'),
    ('.gfa.gz', 'gfa'), ('.gfa', 'gfa'),
    ('.fai', 'fai'), ('.dict', 'dict'), ('.mmi', 'mmi'), ('.ann', 'bwa_index'),
    ('.amb', 'other_index'), ('.bwt', 'other_index'), ('.pac', 'other_index'), ('.sa', 'other_index'),
    ('.bt2', 'other_index'), ('.ht2', 'other_index'), ('.nhr', 'other_index'), ('.nin', 'other_index'),
    ('.nsq', 'other_index'), ('.phr', 'other_index'), ('.pin', 'other_index'), ('.psq', 'other_index'),
    ('.bai', 'hts_index'), ('.csi', 'hts_index'), ('.crai', 'hts_index'), ('.tbi', 'hts_index'), ('.gzi', 'hts_index'),
    ('.bcf', 'bcf'), ('.bw', 'bigwig'), ('.bigwig', 'bigwig'), ('.bb', 'bigwig'), ('.bigbed', 'bigwig'),
    ('.bedgraph.gz', 'bedgraph'), ('.bedgraph', 'bedgraph'), ('.bdg', 'bedgraph'),
    ('.chain.gz', 'chain'), ('.chain', 'chain'), ('.over.chain', 'chain'), ('.delta', 'delta'),
    ('.gbk', 'genbank'), ('.gbff', 'genbank'), ('.gb', 'genbank'), ('.embl', 'genbank'),
    ('.gbk.gz', 'genbank'), ('.gbff.gz', 'genbank'), ('.embl.gz', 'genbank'),
    ('.tbl', None),  # NCBI feature table or RepeatMasker summary, decided by content
    ('.out', None),  # RepeatMasker .out or a log, decided by content
    ('.pairs.gz', 'pairs'), ('.pairs', 'pairs'), ('.hic', 'hic'), ('.mcool', 'hic'), ('.cool', 'hic'),
    ('.qv', 'merqury'), ('.completeness.stats', 'merqury'),
    ('.sh', 'workflow_script'), ('.bash', 'workflow_script'), ('.sbatch', 'workflow_script'),
    ('.slurm', 'workflow_script'), ('.pbs', 'workflow_script'), ('.smk', 'workflow_script'),
    ('.nf', 'workflow_script'), ('.wdl', 'workflow_script'), ('.cwl', 'workflow_script'),
    ('.log', 'workflow_log'), ('.err', 'workflow_log'),
    ('.yml', None), ('.yaml', None), ('.json', None), ('.xml', 'metadata_table'),
    ('.md', 'readme'), ('.rst', 'readme'),
]


def detect(path: Path, head: bytes, relparts=()):
    """Kind for files that extension or name alone identifies; None to defer."""
    name = path.name
    low = name.lower()
    if '.snakemake' in relparts and 'metadata' in relparts:
        return 'snakemake_record'
    if name == '.command.sh' and 'work' in relparts:
        return 'nextflow_task'
    for rx, kind in NAMED:
        if rx.search(name):
            return kind
    if low.endswith(('.fastq.gz', '.fq.gz', '.fastq', '.fq')):
        return 'fastq'
    for ext, kind in sorted(EXT, key=lambda x: -len(x[0])):
        if low.endswith(ext):
            if kind:
                return kind
            text = head.decode('utf-8', 'replace')
            if ext == '.tbl':
                if text.startswith('>Feature'):
                    return 'ncbi_tbl'
                if 'file name:' in text and 'sequences:' in text:
                    return 'repeatmasker_tbl'
                return None
            if ext == '.out':
                if 'SW' in text.split('\n')[0] and 'perc' in text.split('\n')[0]:
                    return 'repeatmasker_out'
                return 'workflow_log'
            if ext in ('.yml', '.yaml'):
                return 'environment' if re.search(r'^\s*(dependencies|channels)\s*:', text, re.M) else 'metadata_table'
            if ext == '.json':
                if '"summary"' in text and '"before_filtering"' in text:
                    return 'fastp'
                if '"busco' in text.lower() or ('"results"' in text and '"one_line_summary"' in text):
                    return 'busco'
                return 'metadata_table'
    if head.startswith(b'\x8bPOD') or head.startswith(b'\x89HDF\r\n\x1a\n') and low.endswith(('.fast5', '.hdf5')):
        return 'raw_signal'
    if head.startswith(b'MMI\x02'):
        return 'mmi'
    if head[:4] in (b'\x26\xfc\x8f\x88', b'\xeb\xf2\x89\x87'):
        return 'bigwig'
    return None


TRANSCRIPT_NAME = re.compile(r'^(TRINITY_DN\d+|NODE_\d+_length_\d+_cov_[\d.]+_g\d+_i\d+|STRG\.\d+|transcript[_:])', re.I)


def fasta_subtype(path, sniff=2000):
    """'reads_fasta', 'cds_fasta', 'transcripts', 'msa' or 'assembly' from the extension and the first records."""
    low = str(path).lower()
    for ext, kind in (('.ffn', 'cds_fasta'), ('.frn', 'other'), ('.cds.fa', 'cds_fasta'), ('.cds.fasta', 'cds_fasta'),
                      ('.aln', 'msa'), ('.afa', 'msa')):
        if low.endswith(ext) or low.endswith(ext + '.gz'):
            return kind
    names, seqs, cur = [], [], []
    with opener(path)() as fh:
        for line in fh:
            if line.startswith('>'):
                if names:
                    seqs.append(''.join(cur)); cur = []
                if len(names) >= sniff:
                    break
                names.append(line[1:].strip())
            else:
                cur.append(line.strip())
        else:
            if names:
                seqs.append(''.join(cur))
    seqs = seqs[:len(names)]
    if not names:
        return 'assembly'
    if seqs and any(c in seqs[0] for c in '-.'):
        return 'msa'                                   # gapped alignment, not an assembly
    readlike = sum(bool(_READ_NAME.match(n.split()[0])) for n in names) / len(names)
    if readlike >= 0.9 and len(names) >= 20:
        return 'reads_fasta'
    if sum(bool(TRANSCRIPT_NAME.match(n)) for n in names) / len(names) >= 0.9 and len(names) >= 20:
        return 'transcripts'
    if len(names) >= 50:
        starts = ('ATG', 'GTG', 'TTG', 'CTG')           # bacterial genes start with alternative codons too
        orf = sum(1 for s in seqs if len(s) % 3 == 0 and s[:3].upper() in starts
                  and s[-3:].upper() in ('TAA', 'TAG', 'TGA')) / len(seqs)
        if orf >= 0.7:
            return 'cds_fasta'
    return 'assembly'


# ---------------------------------------------------------------- reads

def describe_fastq(path):
    """Full validating pass: counts, bases, mean length, name sketch, pairing key."""
    n = bases = 0
    sketch, every = [], []
    first = None
    problem = None
    try:
        with opener(path)() as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                if not h.strip():
                    continue                      # a blank line between or after records
                s = fh.readline(); p = fh.readline(); q = fh.readline()
                n += 1
                if not h.startswith('@') or not p.startswith('+') or len(s.rstrip('\r\n')) != len(q.rstrip('\r\n')):
                    problem = f'invalid FASTQ record {n}'
                    break
                name = normalise_read_name(h[1:])
                if first is None:
                    first = name
                bases += len(s.rstrip('\r\n'))
                if name_hash(name) % SKETCH_MOD == 0:
                    sketch.append(name)
                if n <= ALL_NAMES_LIMIT:
                    every.append(name)
    except (EOFError, OSError, zlib.error) as exc:
        problem = f'truncated: {exc}'
    integrity = 'ok' if problem is None else ('truncated' if problem.startswith('truncated') else f'invalid: {problem}')
    return {'reads': {'count': n, 'bases': bases, 'mean_length': round(bases / n, 1) if n else 0,
                      'first_name': first, 'name_sketch': sorted(set(sketch)), 'pair_key': pair_key(path),
                      'all_names': every if n <= ALL_NAMES_LIMIT else None},
            'integrity': integrity if n else ('empty' if integrity == 'ok' else integrity)}


def describe_reads_fasta(path):
    n = bases = 0; sketch = []
    try:
        with opener(path)() as fh:
            for line in fh:
                if line.startswith('>'):
                    n += 1
                    name = normalise_read_name(line[1:])
                    if name_hash(name) % SKETCH_MOD == 0:
                        sketch.append(name)
                else:
                    bases += len(line.strip())
        integrity = 'ok' if n else 'empty'
    except (EOFError, OSError, zlib.error) as exc:
        integrity = 'truncated'
    return {'reads': {'count': n, 'bases': bases, 'mean_length': round(bases / n, 1) if n else 0,
                      'name_sketch': sorted(set(sketch)), 'pair_key': None}, 'integrity': integrity}


def pair_key(path):
    """'sample', '1'|'2' for files named like x_R1.fastq.gz / x_1.fq / x.R2.fq.gz, else None."""
    m = re.match(r'^(.*?)([._-]R?)([12])((?:[._-]\d{3})?\.f(?:ast)?q(?:\.gz)?)$', Path(path).name, re.I)
    return [m.group(1) + m.group(4), m.group(3)] if m else None


def alignment_name_sketch(path, kind, max_reads=3_000_000, want=300):
    """{'sketch': hashed subsample of read names, 'first': the first names}, read until enough are sketched."""
    names, first = set(), []

    def keep(nm):
        if len(first) < FIRST_NAMES and (not first or first[-1] != nm):
            first.append(nm)
        if name_hash(nm) % SKETCH_MOD == 0:
            names.add(nm)
    try:
        import pysam
        with pysam.AlignmentFile(str(path), 'rc' if kind == 'cram' else ('r' if kind == 'sam' else 'rb'),
                                 check_sq=False) as fh:
            for i, r in enumerate(fh.fetch(until_eof=True)):
                if r.is_secondary or r.is_supplementary:
                    continue
                keep(normalise_read_name(r.query_name or ''))
                if len(names) >= want or i >= max_reads:
                    break
        return {'sketch': sorted(names), 'first': first}
    except ImportError:
        pass
    except Exception:
        return None
    if kind == 'sam':
        with opener(path)() as fh:
            for i, line in enumerate(fh):
                if line.startswith('@'):
                    continue
                f = line.split('\t', 2)
                if len(f) > 1 and f[1].isdigit() and int(f[1]) & 0x900:
                    continue
                keep(normalise_read_name(f[0]))
                if len(names) >= want or i >= max_reads:
                    break
        return {'sketch': sorted(names), 'first': first}
    if kind != 'bam' and kind != 'ubam':
        return None
    try:
        with gzip.open(path, 'rb') as f:
            if f.read(4) != b'BAM\x01':
                return None
            l_text = struct.unpack('<i', f.read(4))[0]; f.read(l_text)
            n_ref = struct.unpack('<i', f.read(4))[0]
            for _ in range(n_ref):
                l_name = struct.unpack('<i', f.read(4))[0]; f.read(l_name + 4)
            for i in range(max_reads):
                b = f.read(4)
                if len(b) < 4:
                    break
                size = struct.unpack('<i', b)[0]
                block = f.read(size)
                l_name = block[8]
                flag = struct.unpack_from('<H', block, 14)[0]
                if flag & 0x900:
                    continue
                keep(normalise_read_name(block[32:32 + l_name - 1].decode('utf-8', 'replace')))
                if len(names) >= want:
                    break
    except (OSError, EOFError, struct.error, IndexError):
        return {'sketch': sorted(names), 'first': first} if first else None
    return {'sketch': sorted(names), 'first': first}


# ---------------------------------------------------------------- read QC reports

def describe_fastqc(path):
    text = ''
    try:
        if str(path).lower().endswith('.zip'):
            import zipfile
            with zipfile.ZipFile(path) as z:
                member = next((m for m in z.namelist() if m.endswith('fastqc_data.txt')), None)
                text = z.read(member).decode('utf-8', 'replace') if member else ''
        else:
            text = Path(path).read_text(errors='replace')
    except Exception:
        return {'integrity': 'invalid: unreadable FastQC report'}
    fn = re.search(r'Filename\s*(?:</td><td>|\t)\s*([^<\t\n]+)', text)
    tot = re.search(r'Total Sequences\s*(?:</td><td>|\t)\s*(\d+)', text)
    return {'qc': {'reports_on': fn.group(1).strip() if fn else None, 'read_count': int(tot.group(1)) if tot else None}}


def describe_fastp(path):
    try:
        d = json.loads(Path(path).read_text(errors='replace'))
    except ValueError:
        return {'integrity': 'invalid: not JSON'}
    before = d.get('summary', {}).get('before_filtering', {})
    return {'qc': {'read_count': before.get('total_reads'), 'bases': before.get('total_bases'),
                   'paired': d.get('read2_before_filtering') is not None},
            'claims': [d['command']] if d.get('command') else []}


def describe_nanostats(path):
    text = Path(path).read_text(errors='replace')
    m = re.search(r'(?:number_of_reads|Number of reads):?\s*([\d,.]+)', text)
    b = re.search(r'(?:number_of_bases|Total bases):?\s*([\d,.]+)', text)
    num = lambda x: int(float(x.replace(',', ''))) if x else None
    return {'qc': {'read_count': num(m.group(1)) if m else None, 'bases': num(b.group(1)) if b else None}}


# ---------------------------------------------------------------- reference coordinate systems

def side(names=(), lengths=None, max_pos=None, digests=None, md5=None, labels=(), name=None):
    return {'side': name, 'names': list(dict.fromkeys(names)), 'lengths': lengths or {}, 'max_pos': max_pos or {},
            'digests': digests or {}, 'md5': md5 or {}, 'labels': list(labels)}


def describe_fai(path):
    names, lengths = [], {}
    for line in open(path, encoding='utf-8', errors='replace'):
        f = line.rstrip('\n').split('\t')
        if len(f) >= 2 and f[1].isdigit():
            names.append(f[0]); lengths[f[0]] = int(f[1])
    return {'sides': [side(names, lengths)], 'sidecar_of': _strip(path, ('.fai',))}


def describe_dict(path):
    names, lengths, md5, labels = [], {}, {}, []
    for line in open(path, encoding='utf-8', errors='replace'):
        if line.startswith('@SQ'):
            f = dict(x.split(':', 1) for x in line.rstrip('\n').split('\t')[1:] if ':' in x)
            if 'SN' in f:
                names.append(f['SN'])
                if f.get('LN', '').isdigit():
                    lengths[f['SN']] = int(f['LN'])
                if 'M5' in f:
                    md5[f['SN']] = f['M5'].lower()
                if 'UR' in f:
                    labels.append(f['UR'])
    return {'sides': [side(names, lengths, md5=md5, labels=labels)], 'sidecar_of': _strip(path, ('.dict',))}


def describe_bwa_ann(path):
    names, lengths = [], {}
    with open(path, encoding='utf-8', errors='replace') as fh:
        head = fh.readline().split()
        n = int(head[1]) if len(head) > 1 and head[1].isdigit() else 0
        for _ in range(n):
            a = fh.readline().split(); b = fh.readline().split()
            if len(a) >= 2 and len(b) >= 2:
                names.append(a[1]); lengths[a[1]] = int(b[1])
    return {'sides': [side(names, lengths)], 'sidecar_of': _strip(path, ('.ann',))}


def describe_mmi(path):
    names, lengths = [], {}
    try:
        with open(path, 'rb') as fh:
            if fh.read(4) != b'MMI\x02':
                return {'integrity': 'invalid: not a minimap2 index'}
            w, k, b, n_seq, flag = struct.unpack('<5I', fh.read(20))
            for _ in range(n_seq):
                l = fh.read(1)[0]
                name = fh.read(l).decode('utf-8', 'replace') if l else ''
                length = struct.unpack('<I', fh.read(4))[0]
                names.append(name); lengths[name] = length
    except (OSError, struct.error, IndexError):
        return {'integrity': 'truncated'}
    return {'sides': [side(names, lengths)], 'sidecar_of': _strip(path, ('.mmi',))}


def describe_star(path):
    names, lengths = [], {}
    for line in open(path, encoding='utf-8', errors='replace'):
        f = line.split()
        if len(f) >= 2 and f[1].isdigit():
            names.append(f[0]); lengths[f[0]] = int(f[1])
    return {'sides': [side(names, lengths)]}


def describe_hts_index(path, project_files):
    data = _strip(path, ('.bai', '.csi', '.crai', '.tbi', '.gzi'))
    if data and not Path(data).exists():
        alt = Path(str(path)[:-4] + '.bam') if str(path).endswith('.bai') else None
        data = str(alt) if alt and alt.exists() else data
    out = {'sidecar_of': data}
    if data and Path(data).exists() and Path(path).stat().st_mtime < Path(data).stat().st_mtime - 1:
        out['integrity'] = 'invalid: index is older than its data file'
    return out


def describe_gfa(path):
    names, lengths, digests = [], {}, {}
    from .seqcol import sequence_digest
    with opener(path)() as fh:
        for line in fh:
            if line.startswith('S\t'):
                f = line.rstrip('\n').split('\t')
                if len(f) < 3:
                    continue
                if len(f) >= 4 and f[2].isdigit():           # GFA2: S sid slen sequence
                    names.append(f[1]); lengths[f[1]] = int(f[2])
                    if f[3] != '*':
                        digests[f[1]] = sequence_digest(f[3])
                    continue
                names.append(f[1])
                if f[2] != '*':
                    lengths[f[1]] = len(f[2]); digests[f[1]] = sequence_digest(f[2])
                else:
                    ln = next((x[5:] for x in f[3:] if x.startswith('LN:i:')), None)
                    if ln and ln.isdigit():
                        lengths[f[1]] = int(ln)
    return {'sides': [side(names, lengths, digests=digests)]}


def describe_assembly_info(path):
    names, lengths = [], {}
    for line in open(path, encoding='utf-8', errors='replace'):
        if line.startswith('#'):
            continue
        f = line.split('\t')
        if len(f) >= 2 and f[1].strip().isdigit():
            names.append(f[0]); lengths[f[0]] = int(f[1])
    return {'sides': [side(names, lengths)]}


def describe_bcf(path):
    try:
        with open(path, 'rb') as raw:
            gz = raw.read(2) == b'\x1f\x8b'
        with (gzip.open(path, 'rb') if gz else open(path, 'rb')) as f:      # compression is optional (VCF 4.3 6.3)
            if f.read(5) != b'BCF\x02\x02':
                return {'integrity': 'invalid: not BCF 2.2'}
            l_text = struct.unpack('<I', f.read(4))[0]
            text = f.read(l_text).decode('utf-8', 'replace')
    except (OSError, EOFError, struct.error):
        return {'integrity': 'truncated'}
    return vcf_header_sides(text.splitlines())


def vcf_header_sides(lines):
    names, lengths, labels, claims = [], {}, [], []
    for line in lines:
        if line.startswith('##contig='):
            m = re.search(r'ID=([^,>]+)', line); l = re.search(r'length=(\d+)', line)
            if m:
                names.append(m.group(1))
                if l:
                    lengths[m.group(1)] = int(l.group(1))
        elif line.startswith('##reference='):
            labels.append(line.split('=', 1)[1].strip())
        elif re.match(r'##\w*[Cc]ommand(Line)?[=.]', line):
            claims.append(line.split('=', 1)[1].strip())
    return {'sides': [side(names, lengths, labels=labels)], 'claims': claims}


def describe_bigwig(path):
    """Chromosome names and sizes from the B+ tree of a bigWig/bigBed file."""
    try:
        with open(path, 'rb') as fh:
            head = fh.read(64)
            magic = struct.unpack('<I', head[:4])[0]
            endian = '<' if magic in (0x888FFC26, 0x8789F2EB) else '>'
            chrom_tree = struct.unpack(endian + 'Q', head[8:16])[0]
            fh.seek(chrom_tree)
            tmagic, block, key_size, val_size, count = struct.unpack(endian + 'IIIIQ', fh.read(24))
            fh.read(8)
            names, lengths = [], {}

            def node(offset):
                fh.seek(offset)
                is_leaf, _, n = struct.unpack(endian + 'BBH', fh.read(4))
                children = []
                for _ in range(n):
                    key = fh.read(key_size).rstrip(b'\x00').decode('utf-8', 'replace')
                    if is_leaf:
                        _, size = struct.unpack(endian + 'II', fh.read(8))
                        names.append(key); lengths[key] = size
                    else:
                        children.append(struct.unpack(endian + 'Q', fh.read(8))[0])
                for c in children:
                    node(c)
            node(chrom_tree + 32)
    except (OSError, struct.error):
        return {'integrity': 'invalid: unreadable bigWig/bigBed header'}
    return {'sides': [side(names, lengths)]}


def describe_genbank(path):
    from Bio import SeqIO
    from .seqcol import sequence_digest
    fmt = 'embl' if '.embl' in str(path).lower() else 'genbank'
    names, lengths, digests = [], {}, {}
    try:
        with opener(path)() as fh:
            for rec in SeqIO.parse(fh, fmt):
                names.append(rec.id); lengths[rec.id] = len(rec.seq)
                try:
                    s = str(rec.seq)
                    if s and set(s.upper()) - set('N'):
                        digests[rec.id] = sequence_digest(s)
                except Exception:          # records without sequence (CONTIG lines)
                    pass
    except (ValueError, OSError) as exc:
        return {'integrity': f'invalid: {exc}'}
    return {'sides': [side(names, lengths, digests=digests)]}


def describe_ncbi_tbl(path):
    names, max_pos, cur = [], {}, None
    for line in open(path, encoding='utf-8', errors='replace'):
        if line.startswith('>Feature'):
            p = line.split()
            cur = p[1] if len(p) > 1 else ''             # verbatim; side matching also tries its last | field
            names.append(cur)
        elif cur and line[:1].isdigit() or (cur and line[:1] in '<>' and line[1:2].isdigit()):
            for x in line.split('\t')[:2]:
                x = x.strip('<> \n')
                if x.isdigit():
                    max_pos[cur] = max(max_pos.get(cur, 0), int(x))
    return {'sides': [side(names, max_pos=max_pos)]}


def describe_repeatmasker_out(path):
    names, lengths, max_pos = [], {}, {}
    for line in open(path, encoding='utf-8', errors='replace'):
        f = line.split()
        if len(f) < 8 or not f[0].isdigit():
            continue
        name, end, left = f[4], f[6], f[7].strip('()')
        if end.isdigit() and left.isdigit():
            names.append(name)
            lengths[name] = int(end) + int(left)
            max_pos[name] = max(max_pos.get(name, 0), int(end))
    return {'sides': [side(names, lengths, max_pos)]}


def describe_repeatmasker_tbl(path):
    text = Path(path).read_text(errors='replace')
    fn = re.search(r'file name:\s*(\S+)', text)
    n = re.search(r'sequences:\s*(\d+)', text)
    t = re.search(r'total length:\s*(\d+)\s*bp', text)
    d = {'sides': [side(labels=[fn.group(1)] if fn else [])]}
    d['metrics'] = {k: int(m.group(1)) for k, m in (('contigs', n), ('total_bp', t)) if m}
    return d


def describe_busco_table(path):
    names, max_pos = [], {}
    for line in open(path, encoding='utf-8', errors='replace'):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) >= 5 and f[1] in ('Complete', 'Duplicated', 'Fragmented', 'Single', 'Interspaced'):   # BUSCO, compleasm
            names.append(f[2])
            for x in f[3:5]:
                if x.isdigit():
                    max_pos[f[2]] = max(max_pos.get(f[2], 0), int(x))
    return {'sides': [side(names, max_pos=max_pos)]}


def describe_merqury(path):
    """Merqury QV tables: the summary (one row per assembly label) or the per-scaffold table
    (scaffold, error k-mers, total k-mers, QV, error rate), whose totals are length - k + 1."""
    rows = []
    for line in open(path, encoding='utf-8', errors='replace'):
        f = line.rstrip('\n').split('\t')
        if f and f[0].strip():
            rows.append(f)
    numeric = [f for f in rows if len(f) >= 4 and f[1].isdigit() and f[2].isdigit()]
    if str(path).endswith('.qv') and len(numeric) >= 3 and len(numeric) == len(rows):
        names = [f[0] for f in numeric]
        return {'sides': [side(names)], 'kmer_totals': {f[0]: int(f[2]) for f in numeric}}
    return {'sides': [side(labels=[f[0].strip() for f in rows][:20])]}


def describe_interproscan(path):
    ids, md5, lengths = [], {}, {}
    for line in open(path, encoding='utf-8', errors='replace'):
        f = line.rstrip('\n').split('\t')
        if len(f) >= 3 and re.fullmatch(r'[0-9a-f]{32}', f[1]) and f[2].isdigit():
            ids.append(f[0]); md5[f[0]] = f[1]; lengths[f[0]] = int(f[2])
    return {'proteins': {'ids': list(dict.fromkeys(ids)), 'md5': md5, 'lengths': lengths}}


def describe_chain(path):
    t, q = side(name='target'), side(name='query')
    with opener(path)() as fh:
        for line in fh:
            if line.startswith('chain'):
                f = line.split()
                if len(f) >= 12:
                    t['names'].append(f[2]); t['lengths'][f[2]] = int(f[3])
                    q['names'].append(f[7]); q['lengths'][f[7]] = int(f[8])
    for s in (t, q):
        s['names'] = list(dict.fromkeys(s['names']))
    return {'sides': [t, q]}


def describe_delta(path):
    t, q = side(name='reference'), side(name='query')
    with open(path, encoding='utf-8', errors='replace') as fh:
        files = fh.readline().split()
        if len(files) == 2:
            t['labels'].append(files[0]); q['labels'].append(files[1])
        for line in fh:
            if line.startswith('>'):
                f = line[1:].split()
                if len(f) == 4 and f[2].isdigit() and f[3].isdigit():
                    t['names'].append(f[0]); t['lengths'][f[0]] = int(f[2])
                    q['names'].append(f[1]); q['lengths'][f[1]] = int(f[3])
    for s in (t, q):
        s['names'] = list(dict.fromkeys(s['names']))
    return {'sides': [t, q], 'claims': [' '.join(files)] if len(files) == 2 else []}


def describe_paf(path, max_lines=200000):
    t, q = side(name='target'), side(name='query')
    with opener(path)() as fh:
        for i, line in enumerate(fh):
            if i >= max_lines:
                break
            f = line.split('\t')
            if len(f) >= 12 and f[1].isdigit() and f[6].isdigit():
                q['names'].append(f[0]); q['lengths'][f[0]] = int(f[1])
                t['names'].append(f[5]); t['lengths'][f[5]] = int(f[6])
    for s in (t, q):
        s['names'] = list(dict.fromkeys(s['names']))
    if len(q['names']) > 5000:              # reads, not a version: query side is not a coordinate system
        return {'sides': [t]}
    return {'sides': [t, q]}


def describe_agp(path):
    obj, comp = side(name='object'), side(name='component')
    for line in open(path, encoding='utf-8', errors='replace'):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[4] in ('N', 'U'):
            if len(f) >= 3 and f[2].isdigit():
                obj['names'].append(f[0]); obj['max_pos'][f[0]] = max(obj['max_pos'].get(f[0], 0), int(f[2]))
            continue
        obj['names'].append(f[0])
        if f[2].isdigit():
            obj['max_pos'][f[0]] = max(obj['max_pos'].get(f[0], 0), int(f[2]))
        comp['names'].append(f[5])
        if f[7].isdigit():
            comp['max_pos'][f[5]] = max(comp['max_pos'].get(f[5], 0), int(f[7]))
    for s in (obj, comp):
        s['names'] = list(dict.fromkeys(s['names']))
    # AGP objects end exactly at their last component: the maximum coordinate is the length
    obj['lengths'] = dict(obj['max_pos'])
    return {'sides': [obj, comp]}


def describe_pairs(path):
    names, lengths = [], {}
    with opener(path)() as fh:
        for line in fh:
            if not line.startswith('#'):
                break
            if line.startswith('#chromsize:'):
                f = line.split()
                if len(f) >= 3 and f[2].isdigit():
                    names.append(f[1]); lengths[f[1]] = int(f[2])
    return {'sides': [side(names, lengths)]}


def describe_bedgraph(path, max_lines=500000):
    names, max_pos = [], {}
    with opener(path)() as fh:
        for i, line in enumerate(fh):
            if i >= max_lines:
                break
            if line.startswith(('#', 'track', 'browser')):
                continue
            f = line.split()
            if len(f) >= 3 and f[2].isdigit():
                names.append(f[0]); max_pos[f[0]] = max(max_pos.get(f[0], 0), int(f[2]))
    return {'sides': [side(list(dict.fromkeys(names)), max_pos=max_pos)]}


def _strip(path, suffixes):
    s = str(path)
    for x in suffixes:
        if s.endswith(x):
            return s[:-len(x)]
    return None


# ---------------------------------------------------------------- workflow records

def logical_lines(text):
    out, buf, start = [], [], None
    for n, line in enumerate(text.splitlines(), 1):
        if start is None:
            start = n
        s = line.rstrip()
        if s.endswith('\\'):
            buf.append(s[:-1]); continue
        buf.append(s)
        out.append((start, ' '.join(buf).strip()))
        buf, start = [], None
    if buf:
        out.append((start, ' '.join(buf).strip()))
    return out


def describe_workflow_text(path, max_bytes=20_000_000):
    try:
        size = Path(path).stat().st_size
        with opener(path)() as fh:
            text = fh.read(max_bytes)
    except (OSError, EOFError):
        return {'integrity': 'unreadable'}
    claims = []
    for n, line in logical_lines(text):
        if not line or line.lstrip().startswith('#!'):
            continue
        if line.lstrip().startswith('#') and not line.lstrip().startswith('#SBATCH'):
            continue
        claims.append({'line': n, 'command': line[:4000]})
    return {'claims': claims, 'truncated_read': size > max_bytes}


def describe_snakemake_record(path):
    """.snakemake/metadata/<base64(output path)>: JSON with input files and shell command."""
    try:
        d = json.loads(Path(path).read_text(errors='replace'))
    except ValueError:
        return {'integrity': 'invalid: not JSON'}
    p = Path(path)
    parts = [p.name]
    for parent in p.parents:                  # long ids are split into '@'-prefixed directories
        if parent.name.startswith('@'):
            parts.insert(0, parent.name[1:])
        else:
            break
    name = ''.join(parts)
    try:
        output = base64.urlsafe_b64decode(name + '=' * (-len(name) % 4)).decode('utf-8', 'replace')
    except Exception:
        output = None
    return {'record': {'output': output, 'input': d.get('input') or [], 'shellcmd': d.get('shellcmd'),
                       'rule': d.get('rule'), 'starttime': d.get('starttime'), 'endtime': d.get('endtime')}}


NEXTFLOW_OUTPUTS = 2000


def _file_identity(p):
    """(size, SHA-256) of a file up to 512 MB, as the scan records it; (size, None) beyond."""
    size = p.stat().st_size
    if size >= (512 << 20):
        return [size, None]
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return [size, h.hexdigest()]


def describe_nextflow_task(path):
    """A Nextflow task directory (work/xx/hash/): its script, process name, exit code, staged inputs
    (symlinks, resolved) and the files it wrote, with size and SHA-256 to find published copies."""
    task = Path(path).parent
    script = Path(path).read_text(errors='replace')
    name = exitcode = None
    run = task / '.command.run'
    if run.is_file():
        for line in open(run, errors='replace'):
            m = re.match(r'#\s*NEXTFLOW TASK:\s*(.+)', line)
            if m:
                name = m.group(1).strip(); break
    if (task / '.exitcode').is_file():
        exitcode = (task / '.exitcode').read_text(errors='replace').strip()
    inputs, outputs = [], {}
    for p in sorted(task.iterdir()):
        if p.name.startswith('.command') or p.name == '.exitcode':
            continue
        if p.is_symlink():
            inputs.append([p.name, os.path.realpath(p)])
        elif p.is_file():
            outputs[str(p.resolve())] = _file_identity(p)
        elif p.is_dir():
            for q in sorted(p.rglob('*')):
                if len(outputs) >= NEXTFLOW_OUTPUTS:
                    break
                if q.is_file() and not q.is_symlink():
                    outputs[str(q.resolve())] = _file_identity(q)
    return {'record': {'rule': name, 'shellcmd': script, 'task_dir': str(task), 'exitcode': exitcode,
                       'inputs_abs': inputs, 'outputs': outputs}}


def describe_tool_params(path):
    try:
        d = json.loads(Path(path).read_text(errors='replace'))
    except ValueError:
        return {'integrity': 'invalid: not JSON'}
    found = []

    def walk(x):
        if isinstance(x, dict):
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
        elif isinstance(x, str) and ('/' in x or '.' in x):
            found.append(x)
    walk(d)
    return {'claims': [{'line': 0, 'command': ' '.join(found)}] if found else []}


# ---------------------------------------------------------------- generic contig tables

def sniff_table(path, all_names, max_lines=50000):
    """Contig-name column (and exact length column) of an arbitrary table, or None."""
    rows = []
    try:
        with opener(path)() as fh:
            for i, line in enumerate(fh):
                if i >= max_lines:
                    break
                if not line.strip() or line.startswith('#'):
                    continue
                rows.append(line.rstrip('\r\n'))
    except (OSError, EOFError, UnicodeError):
        return None
    if len(rows) < 1 or not all_names:
        return None
    delim = '\t' if sum('\t' in r for r in rows) > 0.8 * len(rows) else (',' if sum(',' in r for r in rows) > 0.8 * len(rows) else None)
    table = [r.split(delim) if delim else r.split() for r in rows]
    width = max(len(r) for r in table)
    best = None
    for j in range(width):
        col = [r[j].strip() for r in table if len(r) > j]
        hits = [c for c in col if c in all_names]
        if len(hits) >= max(1, 0.9 * (len(col) - 1)) and len(set(hits)) >= min(3, len(all_names)):
            if all(h.isdigit() for h in hits) and not re.search(r'chr|seq|contig|scaff|name|target|query|ref', rows[0], re.I):
                continue
            if best is None or len(hits) > best[1]:
                best = (j, len(hits))
    if best is None:
        return None
    j = best[0]
    names = [r[j].strip() for r in table if len(r) > j and r[j].strip() in all_names]
    numeric = {}
    for k in range(width):
        if k == j:
            continue
        vals = {}
        for r in table:
            if len(r) > max(j, k) and r[j].strip() in all_names and r[k].strip().isdigit():
                vals.setdefault(r[j].strip(), int(r[k].strip()))
        if len(vals) >= 0.9 * len(set(names)):
            numeric[k] = vals
    return {'names': list(dict.fromkeys(names)), 'numeric_columns': list(numeric.values())}
