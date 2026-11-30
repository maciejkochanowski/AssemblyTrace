"""Project scan: discover artefacts, classify them and cache their descriptors.

Every file under the project directory is classified by extension and, where
the extension is ambiguous, by content sniffing (nucleotide versus protein
FASTA, SAM versus plain text, BUSCO versus QUAST summaries). Descriptors are
cached under ``<project>/.assemblytrace/cache`` keyed by a content-addressed
quick key (size, modification time and the digest of the first and last
megabyte), so a rescan of an unchanged terabyte project costs one stat call
per file. Full SHA-256 and seqcol digests are computed once per content.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import struct
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .core import _contigs, _sha256
from . import seqcol
from . import formats

CACHE_DIR = '.assemblytrace'
SCHEMA = 'assemblytrace.scan.v1'
DESCRIPTOR_VERSION = 7      # raised whenever describe() changes what it writes, so cached descriptors are recomputed

FASTA_EXT = ('.fa', '.fasta', '.fna', '.fas', '.ffn', '.faa',
             '.fa.gz', '.fasta.gz', '.fna.gz', '.fas.gz', '.ffn.gz', '.faa.gz')
KINDS = {
    '.gff': 'gff', '.gff3': 'gff', '.gtf': 'gff', '.gff.gz': 'gff', '.gff3.gz': 'gff', '.gtf.gz': 'gff',
    '.vcf': 'vcf', '.vcf.gz': 'vcf', '.bcf': 'vcf',
    '.bam': 'bam', '.cram': 'cram', '.sam': 'sam', '.sam.gz': 'sam',
    '.fq': 'fastq', '.fastq': 'fastq', '.fq.gz': 'fastq', '.fastq.gz': 'fastq',
    '.bed': 'bed', '.paf': 'paf', '.agp': 'agp',
}
SKIP_DIRS = {CACHE_DIR, '.git', '.snakemake', '__pycache__', 'work', '.nextflow'}


def _suffixes(name: str) -> str:
    low = name.lower()
    for ext in sorted(KINDS, key=len, reverse=True):
        if low.endswith(ext):
            return ext
    for ext in sorted(FASTA_EXT, key=len, reverse=True):
        if low.endswith(ext):
            return ext
    return Path(low).suffix


def _open_text(path: Path):
    return gzip.open(path, 'rt', errors='replace') if path.name.lower().endswith('.gz') else path.open('r', errors='replace')


def _head(path: Path, n: int = 4096) -> bytes:
    with path.open('rb') as fh:
        data = fh.read(n)
    if data[:2] == b'\x1f\x8b':
        try:
            with gzip.open(path, 'rb') as gz:
                return gz.read(n)
        except OSError:
            return b''
    return data


def _is_protein(head: str) -> bool:
    seq = ''.join(l.strip() for l in head.splitlines() if not l.startswith('>')).upper()
    if not seq:
        return False
    nt = sum(seq.count(c) for c in 'ACGTNU')
    return nt / len(seq) < 0.9


def classify(path: Path, relparts=()) -> str:
    """Kind of a file (see formats.STAGE_OF for the full list); 'other' when unrecognised."""
    name = path.name
    low = name.lower()
    ext = _suffixes(name)
    head = _head(path)
    known = formats.detect(path, head, tuple(relparts))
    if known:
        return known
    if ext in KINDS:
        return KINDS[ext]
    fasta_head = head.lstrip(b' \t\r\n')
    if ext in FASTA_EXT or fasta_head.startswith(b'>'):
        if not fasta_head.startswith(b'>'):
            raise ValueError(f'Declared FASTA file has no FASTA header: {path}')
        text = fasta_head.decode('ascii', 'replace')
        if ext.startswith('.faa') or _is_protein(text):
            return 'protein'
        return formats.fasta_subtype(path)
    if head.startswith(b'BAM\x01'):
        return 'bam'
    if head.startswith(b'CRAM'):
        return 'cram'
    if head.startswith(b'@HD') or head.startswith(b'@SQ'):
        return 'sam'
    text = head.decode('utf-8', 'replace')
    if low.startswith('full_table') and (text.startswith('# BUSCO') or text.startswith('Gene\tStatus')):
        return 'busco_table'
    if 'busco' in low or 'short_summary' in low or text.lstrip().startswith(('# BUSCO', '## lineage')):
        return 'busco'
    if text.lstrip().startswith('{') and '"results"' in text and 'busco' in text.lower():
        return 'busco'
    if (low.startswith(('report.tsv', 'report.txt', 'transposed_report')) or 'quast' in low) and ('Assembly' in text or '# contigs' in text):
        return 'quast'
    if low.endswith(('.txt', '.tsv', '.csv', '.tab')) and len(text) and text.lstrip().startswith(('#!/', 'set -', 'module ')):
        return 'workflow_script'
    return 'other'


def quick_key(path: Path) -> str:
    """Cache key: path, size, mtime, inode and ctime, plus the first and last MiB.

    The path keeps path-derived fields (sidecar, link, pair key) from leaking
    between copies; the inode change time cannot be set from user space, so an
    in-place edit that keeps size and mtime still changes the key.
    """
    st = path.stat()
    h = hashlib.sha256()
    h.update(os.fsencode(str(path.resolve())))
    h.update(struct.pack('<qqqq', st.st_size, st.st_mtime_ns, st.st_ino, st.st_ctime_ns))
    with path.open('rb') as fh:
        h.update(fh.read(1 << 20))
        if st.st_size > (2 << 20):
            fh.seek(-(1 << 20), os.SEEK_END)
            h.update(fh.read(1 << 20))
    return h.hexdigest()


def _fasta_descriptor(path: Path) -> dict:
    names, lengths, digests, md5s, descs = [], [], [], [], []
    for header, seq in _contigs(path):
        raw = seq.upper().encode('ascii')
        names.append(header.split()[0]); lengths.append(len(seq))
        descs.append(header[len(names[-1]):].strip()[:200])   # what a tool wrote after the name
        digests.append('SQ.' + seqcol.sha512t24u(raw))
        md5s.append(hashlib.md5(raw).hexdigest())            # SAM @SQ M5 convention
    if not names:
        raise ValueError(f'No FASTA records: {path}')
    obj = {'names': names, 'lengths': lengths, 'sequences': digests}
    return {'seqcol_digest': seqcol.level0(obj), 'level1': seqcol.level1(obj),
            'names': names, 'lengths': lengths, 'sequence_digests': digests, 'md5': md5s,
            'descriptions': descs if any(descs) else [],
            'n_sequences': len(names), 'total_length': sum(lengths)}


def _protein_descriptor(path: Path) -> dict:
    n = 0; total = 0; names = []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith('>'):
                n += 1; names.append(line[1:].split()[0] if line[1:].split() else '')
            else:
                total += len(line.strip())
    return {'n_sequences': n, 'total_length': total, 'names_sample': names[:5]}


def _sam_header(path: Path, kind: str) -> dict:
    """Contig names and lengths from @SQ lines, M5 digests and @PG command lines."""
    sq, pg = [], []
    if kind == 'sam':
        with _open_text(path) as fh:
            for line in fh:
                if not line.startswith('@'):
                    break
                if line.startswith('@SQ'):
                    sq.append(line)
                elif line.startswith('@PG'):
                    pg.append(line)
    elif kind == 'bam':
        try:
            with gzip.open(path, 'rb') as gz:
                magic = gz.read(4)
                if magic != b'BAM\x01':
                    return {'header': 'unreadable'}
                l_text = struct.unpack('<i', gz.read(4))[0]
                text = gz.read(l_text).decode('utf-8', 'replace')
                sq = [l for l in text.splitlines() if l.startswith('@SQ')]
                pg = [l for l in text.splitlines() if l.startswith('@PG')]
                if not sq:
                    n_ref = struct.unpack('<i', gz.read(4))[0]
                    for _ in range(n_ref):
                        l_name = struct.unpack('<i', gz.read(4))[0]
                        name = gz.read(l_name)[:-1].decode('utf-8', 'replace')
                        l_ref = struct.unpack('<i', gz.read(4))[0]
                        sq.append(f'@SQ\tSN:{name}\tLN:{l_ref}')
        except (OSError, EOFError, struct.error):
            return {'header': 'unreadable'}
    else:
        try:
            import pysam
            with pysam.AlignmentFile(str(path), 'rc', check_sq=False, ignore_truncation=True) as fh:
                sq = [l for l in fh.text.splitlines() if l.startswith('@SQ')]
                pg = [l for l in fh.text.splitlines() if l.startswith('@PG')]
        except Exception:
            return {'header': 'pysam_required'}
    names, lengths, m5 = [], [], {}
    for line in sq:
        fields = dict(f.split(':', 1) for f in line.strip().split('\t')[1:] if ':' in f)
        names.append(fields.get('SN', '')); lengths.append(int(fields.get('LN', 0)))
        if 'M5' in fields:
            m5[fields['SN']] = fields['M5']
    programs = []
    for line in pg:
        fields = dict(f.split(':', 1) for f in line.strip().split('\t')[1:] if ':' in f)
        if fields.get('CL'):
            programs.append(fields['CL'])
    return {'names': names, 'lengths': lengths, 'm5': m5, 'programs': programs, 'n_sequences': len(names)}


def _vcf_header(path: Path) -> dict:
    names, lengths, ref, claims = [], [], None, []
    with _open_text(path) as fh:
        for line in fh:
            if not line.startswith('#'):
                break
            if line.startswith('##contig='):
                m = re.search(r'ID=([^,>]+)', line); l = re.search(r'length=(\d+)', line)
                names.append(m.group(1) if m else ''); lengths.append(int(l.group(1)) if l else None)
            elif line.startswith('##reference='):
                ref = line.strip().split('=', 1)[1]
            elif re.match(r'##\w*[Cc]ommand(Line)?[=.]', line):
                claims.append(line.split('=', 1)[1].strip())
    return {'names': names, 'lengths': lengths, 'reference_header': ref, 'claims': claims, 'n_sequences': len(names)}


def _gff_header(path: Path) -> dict:
    regions = {}; seqids = set(); features = 0; cds = 0
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith('##sequence-region'):
                p = line.split()
                if len(p) >= 4:
                    regions[p[1]] = int(p[3])
            elif line.startswith('#'):
                continue
            elif line.startswith('>'):
                break
            else:
                p = line.split('\t')
                if len(p) == 9:
                    features += 1; seqids.add(p[0])
                    if p[2] == 'CDS':
                        cds += 1
    return {'sequence_regions': regions, 'seqids': sorted(seqids), 'features': features, 'cds_features': cds}


def _busco_descriptor(path: Path) -> dict:
    """BUSCO short summary: lines are value then label (``\t3\tNumber of scaffolds``).

    BUSCO's "Number of contigs" comes from bbtools stats.sh with scaffolds split at
    runs of 10 or more Ns, so it is not a FASTA record count; the record count is
    "Number of scaffolds", and "Total length" includes the Ns.
    """
    text = path.read_text(errors='replace')
    out = {}
    m = re.search(r'C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)', text)
    if m:
        out['busco'] = dict(zip(('complete', 'single', 'duplicated', 'fragmented', 'missing', 'n'), m.groups()))
    metrics = {}
    if text.lstrip().startswith('{'):
        try:
            data = json.loads(text)
        except ValueError:
            data = {}
        sec = {}
        for key in ('results', 'metrics', 'assembly_stats', 'assembly_statistics'):
            if isinstance(data.get(key), dict):
                sec.update(data[key])
        pairs = [(str(v), k) for k, v in sec.items()]
    else:
        pairs = []
        for line in text.splitlines():
            cols = [c.strip() for c in line.strip().split('\t')]
            if len(cols) >= 2:
                pairs.append((cols[0], cols[1]))
    for value, label in pairs:
        v = value.replace(',', '')
        if not re.fullmatch(r'\d+', v):
            continue
        if label == 'Number of scaffolds':
            metrics['contigs'] = int(v)
        elif label == 'Total length':
            metrics['total_bp'] = int(v)
    if metrics:
        out['metrics'] = metrics
    return out


QUAST_ALL = {'# contigs (>= 0 bp)': 'contigs', 'Total length (>= 0 bp)': 'total_bp'}


def _quast_descriptor(path: Path) -> dict:
    """QUAST report.tsv or transposed_report.tsv: one side per assembly column.

    Only the ``(>= 0 bp)`` rows describe every contig; the plain rows and N50 cover
    contigs of at least --min-contig (500 bp by default). N50 is therefore used only
    when no contig was filtered (the two contig counts agree).
    """
    rows = []
    with path.open(errors='replace') as fh:
        for line in fh:
            cols = [c.strip() for c in line.rstrip('\n').split('\t')]
            if len(cols) >= 2:
                rows.append(cols)
    if not rows:
        return {}
    if any(c in QUAST_ALL or c.startswith('#') for c in rows[0][1:]):   # transposed: one row per assembly
        head = rows[0]
        table = {r[0]: dict(zip(head[1:], r[1:])) for r in rows[1:]}
    else:
        labels = rows[0][1:] if rows[0][0] == 'Assembly' else [f'column{i}' for i in range(1, len(rows[0]))]
        table = {lab: {} for lab in labels}
        for r in rows:
            for lab, val in zip(labels, r[1:]):
                table[lab][r[0]] = val
    sides = []
    for lab, vals in table.items():
        m = {}
        for key, field in QUAST_ALL.items():
            v = vals.get(key, '').replace(',', '')
            if v.isdigit():
                m[field] = int(v)
        plain = vals.get('# contigs', '').replace(',', '')
        n50 = vals.get('N50', '').replace(',', '')
        if n50.isdigit() and plain.isdigit() and m.get('contigs') == int(plain):
            m['n50'] = int(n50)
        sides.append({'side': lab, 'report_label': lab, 'metrics': m})
    if len(sides) == 1:
        return {'metrics': sides[0]['metrics'], 'report_label': sides[0]['report_label']}
    return {'sides': sides}


def describe(path: Path, kind: str) -> dict:
    st = path.stat()
    d = {'path': str(path), 'kind': kind, 'size': st.st_size, 'mtime': st.st_mtime,
         'descriptor_version': DESCRIPTOR_VERSION}
    if kind == 'assembly':
        d.update(_fasta_descriptor(path))
    elif kind == 'protein':
        d.update(_protein_descriptor(path))
    elif kind in ('bam', 'cram', 'sam'):
        d['header'] = _sam_header(path, kind)
        if d['header'].get('names') == [] and kind != 'sam':
            d['kind'] = 'ubam'                            # unaligned reads (basecaller or CCS output)
        names = formats.alignment_name_sketch(path, d['kind'] if d['kind'] != 'ubam' else 'bam') or {}
        d['read_name_sketch'], d['read_first_names'] = names.get('sketch'), names.get('first')
    elif kind == 'vcf':
        d['header'] = _vcf_header(path)
    elif kind in DESCRIBERS:
        d.update(DESCRIBERS[kind](path))
    elif kind == 'gff':
        d.update(_gff_header(path))
    elif kind == 'busco':
        d.update(_busco_descriptor(path))
    elif kind == 'quast':
        d.update(_quast_descriptor(path))
    if kind not in formats.READS and kind not in ('bam', 'cram', 'raw_signal') or st.st_size < (512 << 20):
        d['sha256'] = _sha256(path)
    else:
        d['sha256'] = None
        d['sha256_note'] = 'skipped_for_size; use --full-hash'
    return d


DESCRIBERS = {
    'fastq': formats.describe_fastq, 'reads_fasta': formats.describe_reads_fasta,
    'fastqc': formats.describe_fastqc, 'fastp': formats.describe_fastp, 'nanostats': formats.describe_nanostats,
    'fai': formats.describe_fai, 'dict': formats.describe_dict, 'bwa_index': formats.describe_bwa_ann,
    'mmi': formats.describe_mmi, 'star_index': formats.describe_star,
    'hts_index': lambda p: {'sidecar_of': formats._strip(p, ('.bai', '.csi', '.crai', '.tbi', '.gzi'))},
    'gfa': formats.describe_gfa, 'assembly_info': formats.describe_assembly_info, 'bcf': formats.describe_bcf,
    'bigwig': formats.describe_bigwig, 'genbank': formats.describe_genbank, 'ncbi_tbl': formats.describe_ncbi_tbl,
    'repeatmasker_out': formats.describe_repeatmasker_out, 'repeatmasker_tbl': formats.describe_repeatmasker_tbl,
    'busco_table': formats.describe_busco_table, 'merqury': formats.describe_merqury,
    'interproscan': formats.describe_interproscan, 'chain': formats.describe_chain, 'delta': formats.describe_delta,
    'paf': formats.describe_paf, 'agp': formats.describe_agp, 'pairs': formats.describe_pairs,
    'bedgraph': formats.describe_bedgraph, 'bed': formats.describe_bedgraph,
    'workflow_script': formats.describe_workflow_text, 'workflow_log': formats.describe_workflow_text,
    'snakemake_record': formats.describe_snakemake_record, 'nextflow_task': formats.describe_nextflow_task, 'tool_params': formats.describe_tool_params,
    'cds_fasta': lambda p: {'cds': _cds_descriptor(p)},
}


def _cds_descriptor(path):
    names = []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith('>'):
                names.append(line[1:].split()[0] if line[1:].split() else '')
    return {'n_sequences': len(names), 'names_sample': names[:5]}


class Cache:
    def __init__(self, project: Path, cache_dir=None):
        self.dir = Path(cache_dir) if cache_dir else project / CACHE_DIR / 'cache'
        try:                               # a read-only project (archive, release, shared data) runs uncached
            self.dir.mkdir(parents=True, exist_ok=True)
            self.enabled = os.access(self.dir, os.W_OK)
        except OSError:
            self.enabled = False

    def get(self, key: str):
        if not self.enabled:
            return None
        p = self.dir / f'{key}.json'
        try:
            return json.loads(p.read_text(encoding='utf-8'))
        except (OSError, ValueError):      # absent, being replaced by another worker, or damaged
            return None

    def put(self, key: str, value: dict):
        """Best-effort: files with identical content share a key and may be written concurrently."""
        if not self.enabled:
            return
        tmp = self.dir / f'{key}.{os.getpid()}.{threading.get_ident()}.tmp'
        try:
            tmp.write_text(json.dumps(value, ensure_ascii=False), encoding='utf-8')
            os.replace(tmp, self.dir / f'{key}.json')
        except OSError:
            try:
                tmp.unlink()
            except OSError:
                pass


AUDIT_MARKERS = ('scan.json', 'assemblytrace.lock.json')
MAX_NEXTFLOW_TASKS = 20000


def nextflow_task_scripts(work: Path):
    """The .command.sh of every task directory of a Nextflow work directory (work/xx/hash/); nothing else of it."""
    out = []
    try:
        subs = sorted(d for d in work.iterdir() if d.is_dir() and re.fullmatch(r'[0-9a-f]{2}', d.name))
    except OSError:
        return out
    for d in subs:
        try:
            tasks = sorted(t for t in d.iterdir() if t.is_dir())
        except OSError:
            continue
        for t in tasks:
            f = t / '.command.sh'
            if f.is_file():
                out.append(f)
                if len(out) >= MAX_NEXTFLOW_TASKS:
                    return out
    return out


def walk(project: Path, *, max_files: int = 100000, exclude=()):
    """Files of the project, following links to files (raw data is usually linked) but not
    links to directories; Snakemake's per-output metadata records are included. Excluded
    directories and earlier AssemblyTrace output directories are skipped, so audits never
    become inputs of the next audit."""
    files, broken = [], []
    ex = {Path(e).resolve() for e in exclude}
    for root, dirs, names in os.walk(project):
        if 'work' in dirs and (Path(root) / 'work').resolve() not in ex:
            files.extend(nextflow_task_scripts(Path(root) / 'work'))
        if Path(root).name == '.snakemake':
            dirs[:] = [d for d in dirs if d == 'metadata']
        else:
            dirs[:] = sorted(d for d in dirs if d == '.snakemake' or (d not in SKIP_DIRS and not d.startswith('.')))
        dirs[:] = [d for d in dirs if (Path(root) / d).resolve() not in ex
                   and not all((Path(root) / d / m).exists() for m in AUDIT_MARKERS)]
        in_meta = Path(root).name == 'metadata' and Path(root).parent.name == '.snakemake'
        for n in sorted(names):
            p = Path(root) / n
            if n.startswith('.') and not in_meta:
                continue
            if p.is_symlink() and not p.exists():
                broken.append(p); continue
            if not p.is_file():
                continue
            files.append(p)
            if len(files) > max_files:
                raise ValueError(f'More than {max_files} files; narrow the project directory')
    return files, broken


def scan(project, *, threads: int = 4, full_hash: bool = False, progress=None, exclude=(), cache_dir=None) -> dict:
    project = Path(project).resolve()
    if not project.is_dir():
        raise ValueError(f'Not a directory: {project}')
    cache = Cache(project, cache_dir)
    files, broken = walk(project, exclude=exclude)

    def one(path: Path):
        try:
            return _one(path)
        except Exception as exc:           # one unreadable or malformed file must not abort the scan
            try:
                size = path.stat().st_size
            except OSError:
                size = None
            return {'path': str(path), 'kind': 'other', 'size': size,
                    'integrity': f'invalid: {type(exc).__name__}: {exc}'}

    def _one(path: Path):
        kind = classify(path, path.relative_to(project).parts)
        if kind == 'other':
            return {'path': str(path), 'kind': 'other', 'size': path.stat().st_size,
                    'link_target': os.path.realpath(path) if path.is_symlink() else None}
        key = quick_key(path)
        hit = cache.get(key)
        if hit and (hit.get('kind') == kind or (kind == 'bam' and hit.get('kind') == 'ubam')) \
                and hit.get('descriptor_version') == DESCRIPTOR_VERSION \
                and (hit.get('sha256') or not full_hash):
            st = path.stat()
            hit.update(path=str(path), size=st.st_size, mtime=st.st_mtime, cached=True)
            return hit
        d = describe(path, kind)
        if path.is_symlink():
            d['link_target'] = os.path.realpath(path)
        if full_hash and d.get('sha256') is None:
            d['sha256'] = _sha256(path); d.pop('sha256_note', None)
        d['quick_key'] = key
        cache.put(key, d)
        return d

    with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
        artefacts = list(pool.map(one, files))
    for a in artefacts:
        a['relpath'] = str(Path(a['path']).relative_to(project)).replace('\\', '/')
    counts = {}
    for a in artefacts:
        counts[a['kind']] = counts.get(a['kind'], 0) + 1
        a['stage'] = formats.STAGE_OF.get(a['kind'], 'other')
    return {'schema': SCHEMA, 'project': str(project), 'artefacts': artefacts, 'counts': counts,
            'broken_links': [str(p.relative_to(project)).replace('\\', '/') for p in broken]}
