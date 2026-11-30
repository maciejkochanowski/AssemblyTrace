"""Inventory of a project: integrity of every file, sidecars and indexes, duplicates, stages.

Checks that need no version knowledge (empty and truncated files, BGZF end
markers, MD5 sidecars and checksum lists, duplicates, broken links) and the
checks that do: whether a reference index (.fai, .dict, BWA, minimap2, STAR)
still describes the FASTA it sits beside, and which stages of the analysis
exist for the latest assembly version.
"""
from __future__ import annotations

import hashlib
import re
from collections import defaultdict
from pathlib import Path

from .formats import STAGES, STAGE_OF, VERSION_BOUND, is_bgzf, bgzf_eof_ok

BGZF_KINDS = {'bam', 'bcf', 'vcf', 'gff', 'bed', 'fastq', 'paf', 'pairs', 'bedgraph', 'assembly'}
REF_INDEX = {'fai', 'dict', 'bwa_index', 'mmi', 'star_index'}
FASTA_EXT = ('.fa', '.fasta', '.fna', '.fas', '.fa.gz', '.fasta.gz', '.fna.gz')
DATA_STAGES = [s for s in STAGES if s not in ('workflow', 'environment', 'metadata', 'checksums', 'other',
                                              'raw_reads', 'run_metadata', 'read_qc', 'assembly', 'assembly_graph')]


def _md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def integrity(artefacts, project: Path, broken_links=(), cache=None):
    issues = []
    for a in artefacts:
        p = Path(a['path'])
        st = a.get('integrity')
        invalid = bool(st and st != 'ok')
        if a.get('size', 0) == 0:                    # an empty log or marker file is normal; an empty data file is not
            sev = 'error' if invalid or a['kind'] in VERSION_BOUND or a['kind'] in ('assembly', 'fastq', 'reads_fasta', 'ubam') else 'info'
            issues.append({'file': a['relpath'], 'code': 'EMPTY_FILE', 'severity': sev})
            continue
        if invalid:
            issues.append({'file': a['relpath'], 'code': 'TRUNCATED' if st.startswith('truncated') else 'INVALID',
                           'severity': 'error', 'detail': st})
        if a['kind'] in BGZF_KINDS and str(p).endswith(('.gz', '.bgz', '.bam', '.bcf')) and is_bgzf(p) and not bgzf_eof_ok(p):
            issues.append({'file': a['relpath'], 'code': 'BGZF_EOF_MISSING', 'severity': 'error',
                           'detail': 'no BGZF end-of-file block: the file is probably truncated'})
    by_rel = {a['relpath']: a for a in artefacts}
    for a in artefacts:
        if a['kind'] == 'hts_index':
            cands = [Path(a['sidecar_of'])] if a.get('sidecar_of') else []
            if a['path'].endswith('.bai'):
                cands.append(Path(a['path'][:-4] + '.bam'))
            dp = next((c for c in cands if c.exists()), None)
            if dp is None:
                issues.append({'file': a['relpath'], 'code': 'ORPHAN_INDEX', 'severity': 'warning',
                               'detail': 'index without its data file'})
            elif Path(a['path']).stat().st_mtime + 1 < dp.stat().st_mtime:
                issues.append({'file': a['relpath'], 'code': 'STALE_INDEX', 'severity': 'error',
                               'detail': f'older than {dp.name}: the data file was rewritten after indexing'})
    for kind in ('bam', 'cram', 'vcf', 'bcf'):
        for a in artefacts:
            if a['kind'] != kind:
                continue
            p = a['path']
            if kind == 'vcf' and not p.endswith('.gz'):
                continue
            cands = {'bam': ('.bai', '.csi'), 'cram': ('.crai',), 'vcf': ('.tbi', '.csi'), 'bcf': ('.csi',)}[kind]
            if not any(Path(p + s).exists() for s in cands) and not (kind == 'bam' and Path(p[:-4] + '.bai').exists()):
                issues.append({'file': a['relpath'], 'code': 'NOT_INDEXED', 'severity': 'info',
                               'detail': 'no index beside the file; region access and targeted reading are unavailable'})
    for a in artefacts:
        if a['kind'] != 'checksums':
            continue
        p = Path(a['path'])
        if p.suffix.lower() == '.md5' and not p.name.lower().startswith(('md5sum', 'checksum')):
            target = Path(str(p)[:-4])
            if target.exists():
                want = re.findall(r'\b[0-9a-fA-F]{32}\b', p.read_text(errors='replace'))
                got = None
                if cache is not None:                  # large targets are hashed once, not on every scan
                    from .scan import quick_key
                    key = 'md5-' + quick_key(target)
                    got = (cache.get(key) or {}).get('md5')
                if got is None:
                    got = _md5(target)
                    if cache is not None:
                        cache.put(key, {'md5': got})
                if want and want[0].lower() != got:
                    issues.append({'file': str(target.relative_to(project)).replace('\\', '/'), 'code': 'MD5_MISMATCH',
                                   'severity': 'error', 'detail': f'{p.name} says {want[0]}, file has {got}'})
        else:
            try:
                from .release import verify_checksums
                r = verify_checksums(p)
                for e in r['entries']:
                    if e['status'] != 'verified':
                        issues.append({'file': e['file'], 'code': 'CHECKSUM_' + e['status'].upper(), 'severity': 'error',
                                       'detail': f'listed in {a["relpath"]}'})
            except (ValueError, OSError) as exc:
                issues.append({'file': a['relpath'], 'code': 'CHECKSUM_LIST_INVALID', 'severity': 'warning', 'detail': str(exc)})
    groups = defaultdict(list)
    for a in artefacts:
        if a.get('sha256') and a.get('size', 0) > 0:
            groups[a['sha256']].append(a['relpath'])
    duplicates = [sorted(g) for g in groups.values() if len(g) > 1]
    for g in duplicates:
        issues.append({'file': g[0], 'code': 'DUPLICATE_CONTENT', 'severity': 'info',
                       'detail': 'identical content: ' + ', '.join(g)})
    for b in broken_links:
        issues.append({'file': b, 'code': 'BROKEN_LINK', 'severity': 'error', 'detail': 'symbolic link to a missing file'})
    return issues, duplicates


def _fasta_beside(index_path: str, files_by_path):
    p = index_path
    for suffix in ('.fai', '.mmi', '.ann', '.dict'):
        if p.endswith(suffix):
            base = p[:-len(suffix)]
            cands = [base] + [base + e for e in FASTA_EXT]
            if suffix == '.dict':
                stem = re.sub(r'\.(fa|fasta|fna)(\.gz)?$', '', base)
                cands += [stem + e for e in FASTA_EXT]
            for c in cands:
                if c in files_by_path:
                    return files_by_path[c]
    if Path(p).name.lower() == 'chrnamelength.txt':
        return None
    return None


def fasta_layout(path):
    """samtools faidx rows (name, length, offset, linebases, linewidth) of a FASTA, in its uncompressed stream."""
    import gzip
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    rows, cur = [], None
    off = 0
    with (gzip.open(path, 'rb') if gz else open(path, 'rb')) as fh:
        for line in fh:
            n = len(line)
            if line.startswith(b'>'):
                if cur:
                    rows.append(cur)
                cur = [line[1:].split()[0].decode('utf-8', 'replace') if line[1:].split() else '', 0, off + n, None, None]
            elif cur is not None:
                body = line.rstrip(b'\r\n')
                if cur[3] is None and body:
                    cur[3], cur[4] = len(body), n
                cur[1] += len(body)
            off += n
    if cur:
        rows.append(cur)
    return {r[0]: (r[1], r[2], r[3] or 0, r[4] or 0) for r in rows}


def _read_fai(path):
    out = {}
    for line in open(path, encoding='utf-8', errors='replace'):
        f = line.rstrip('\n').split('\t')
        if len(f) >= 5 and all(x.isdigit() for x in f[1:5]):
            out[f[0]] = tuple(int(x) for x in f[1:5])
    return out


def _bwa_bases(base, names_offsets, sites):
    """Bases of a BWA .pac at (contig, 1-based position) sites, 2 bits per base as in bwa's _get_pac."""
    pac = Path(base + '.pac')
    if not pac.exists():
        return None
    out = {}
    with open(pac, 'rb') as fh:
        for c, p in sites:
            if c not in names_offsets:
                continue
            i = names_offsets[c] + p - 1
            fh.seek(i >> 2)
            b = fh.read(1)
            if not b:
                return None
            out[(c, p)] = 'ACGT'[(b[0] >> ((~i & 3) << 1)) & 3]
    return out


def _mmi_bases(path, sites):
    """Bases of a minimap2 index at sites, from the 4-bit sequence block of each part (mm_idx_dump layout).

    A part is: magic, (w, k, b, n_seq, flag), names and lengths, 2^b hash buckets
    (n, n positions, size, size key-value pairs), then the packed sequence unless
    the index was built with --idx-no-seq. Indexes of large genomes hold several
    parts one after another; each is parsed in turn.
    """
    import struct
    size = Path(path).stat().st_size
    out = {}
    want = defaultdict(list)
    for c, p in sites:
        want[c].append(p)
    with open(path, 'rb') as fh:
        if fh.read(4) != b'MMI\x02':
            return None
        fh.seek(0)
        while fh.tell() < size:
            if fh.read(4) != b'MMI\x02':
                return None if not out else out
            w, k, b, n_seq, flag = struct.unpack('<5I', fh.read(20))
            offs, total = {}, 0
            for _ in range(n_seq):
                l = fh.read(1)[0]
                name = fh.read(l).decode('utf-8', 'replace') if l else ''
                length = struct.unpack('<I', fh.read(4))[0]
                offs[name] = total; total += length
            for _ in range(1 << b):
                n = struct.unpack('<I', fh.read(4))[0]
                fh.seek(8 * n, 1)
                hsize = struct.unpack('<I', fh.read(4))[0]
                fh.seek(16 * hsize, 1)
            if flag & 2:                               # MM_I_NO_SEQ: built with --idx-no-seq
                return None
            start = fh.tell()
            end = start + 4 * ((total + 7) // 8)
            if end > size:
                return None
            for c, ps in want.items():
                if c not in offs:
                    continue
                for p in ps:
                    i = offs[c] + p - 1
                    fh.seek(start + 4 * (i >> 3))
                    word = struct.unpack('<I', fh.read(4))[0]
                    v = (word >> ((i & 7) << 2)) & 0xf
                    out[(c, p)] = 'ACGTN'[v] if v < 5 else 'N'
            fh.seek(end)
    return out


def _check_sites(graph, vid, limit=500):
    """Substitution sites, in the coordinates of ``vid``, where it differs from another version."""
    from .segments import Frames
    sites = []
    for p in graph.get('pairs', []):
        if p['a'] == vid:
            fr = Frames(p.get('frames'))
            for e in p['events']:
                if e['type'] == 'SNV':
                    back = fr.outof(e['contig'], e['ref_pos'], e['ref_pos'])
                    if back:
                        sites.append((back[0], back[1]))
        elif p['b'] == vid:
            sites += [(e.get('contig_b', e['contig']), e['alt_pos']) for e in p['events'] if e['type'] == 'SNV']
    sites = sorted(set(sites))
    return sites[:: max(1, len(sites) // limit)][:limit]


def stale_reference_indexes(artefacts, attributions, version_of_file, same_content, graph=None):
    """Reference indexes that no longer describe the FASTA beside them.

    Names and lengths are checked for every index; beyond them, .fai offsets and
    line layout against the FASTA bytes, .dict MD5s against the sequences, and the
    sequence held by a BWA .pac or a minimap2 .mmi at the substitution sites where
    this version differs from the others. A .fai, a STAR index or an index built
    without its sequence cannot see a substitution-only change, and is reported as
    ``names_lengths_only`` when another version shares this one's layout.
    """
    by_path = {a['path']: a for a in artefacts}
    att = {r['relpath']: r for r in attributions}
    full = {v['id']: v for v in (graph or {}).get('full_versions', [])}
    seq_cache = {}
    rows = []
    for a in artefacts:
        if a['kind'] not in REF_INDEX:
            continue
        fasta = _fasta_beside(a['path'], by_path)
        r = att.get(a['relpath'], {})
        cv = r.get('detail', {}).get('coordinate_versions')
        best = r.get('attribution', {}).get('best')
        if fasta is None:
            rows.append({'index': a['relpath'], 'fasta': None, 'index_version': best, 'status': 'no_fasta_beside'})
            continue
        fv = version_of_file.get(fasta['relpath'])
        row = {'index': a['relpath'], 'fasta': fasta['relpath'], 'fasta_version': fv, 'index_version': best}
        if fv is None:
            rows.append({**row, 'status': 'not_an_assembly'}); continue
        ok = cv is not None and any(same_content(fv, v) for v in cv)
        status, how = ('current' if ok else 'stale'), 'names_lengths'
        try:
            if ok and a['kind'] == 'fai':
                want, have = fasta_layout(fasta['path']), _read_fai(a['path'])
                if any(want.get(n) != t for n, t in have.items()):
                    status, how = 'stale', 'layout'
                else:
                    how = 'layout'
            elif ok and a['kind'] == 'dict':
                md5 = dict(zip(full.get(fv, {}).get('names', []), full.get(fv, {}).get('md5', [])))
                got = (a.get('sides') or [{}])[0].get('md5') or {}
                if got:
                    how = 'md5'
                    if any(md5.get(n) != d for n, d in got.items()):
                        status = 'stale'
            elif ok and a['kind'] in ('bwa_index', 'mmi') and graph:
                sites = _check_sites(graph, fv)
                if sites:
                    if a['kind'] == 'bwa_index':
                        offs = _bwa_offsets(a['path'])
                        got = _bwa_bases(a['path'][:-4], offs, sites) if offs is not None else None
                    else:
                        got = _mmi_bases(a['path'], sites)
                    if got:
                        if fv not in seq_cache:
                            from .core import _contigs
                            seq_cache[fv] = {h.split()[0]: s.upper() for h, s in _contigs(fasta['path'])}
                        seqs = seq_cache[fv]
                        bad = sum(1 for (c, p), x in got.items() if x != 'N' and seqs.get(c, '')[p - 1:p] != x)
                        how = 'sequence_at_differing_sites'
                        row['sites_checked'] = len(got)
                        if bad:
                            status = 'stale'; row['sites_differing'] = bad
        except (OSError, ValueError, IndexError) as exc:
            row['check_error'] = f'{type(exc).__name__}: {exc}'
        if status == 'current' and how in ('names_lengths', 'layout') and cv and len(cv) > 1:
            status = 'names_lengths_only'
        rows.append({**row, 'status': status, 'checked': how})
    return rows


def _bwa_offsets(ann_path):
    """Contig offsets in the concatenated BWA sequence, from the .ann file (bns_dump)."""
    offs = {}
    with open(ann_path, encoding='utf-8', errors='replace') as fh:
        head = fh.readline().split()
        n = int(head[1]) if len(head) > 1 and head[1].isdigit() else 0
        for _ in range(n):
            a = fh.readline().split(); b = fh.readline().split()
            if len(a) >= 2 and len(b) >= 2 and b[0].isdigit():
                offs[a[1]] = int(b[0])
    return offs or None


def stage_matrix(artefacts, attributions, versions, latest, same_content, inherited=None):
    """Artefacts per (version, stage) from the attribution; stages lacking the latest version."""
    stage_of_rel = {a['relpath']: a.get('stage') or STAGE_OF.get(a['kind'], 'other') for a in artefacts}
    matrix = {v['id']: defaultdict(list) for v in versions}
    unattributed = defaultdict(list)
    for r in attributions:
        rel = r.get('file', r['relpath'])
        stage = stage_of_rel.get(rel, 'other')
        a = r['attribution']
        best = a.get('best')
        if (inherited or {}).get(r['relpath']):
            best = inherited[r['relpath']]['version']
        if isinstance(best, str) and a.get('status') in ('decisive', 'very_strong', 'strong', 'substantial', 'weak') or \
                (inherited or {}).get(r['relpath']):
            matrix[best][stage].append(r['relpath'])
        elif isinstance(best, list):
            for b in best:
                matrix[b][stage].append(r['relpath'])
        else:
            unattributed[stage].append(r['relpath'])
    stale = []
    for stage in DATA_STAGES:
        holders = [v['id'] for v in versions if matrix[v['id']].get(stage)]
        if holders and latest and not any(same_content(h, latest) for h in holders):
            stale.append({'stage': stage, 'latest': latest, 'versions_with_files': holders})
    return {'matrix': {v: dict(s) for v, s in matrix.items()}, 'unattributed': dict(unattributed),
            'stages_missing_latest': stale}


def stage_summary(artefacts):
    counts = defaultdict(lambda: defaultdict(int))
    for a in artefacts:
        counts[a.get('stage') or STAGE_OF.get(a['kind'], 'other')][a['kind']] += 1
    unknown = defaultdict(int)
    for a in artefacts:
        if a['kind'] == 'other':
            name = Path(a['path']).name.lower()
            ext = re.search(r'(\.[a-z0-9]{1,8})(\.gz)?$', name)
            unknown[(ext.group(0) if ext else '(none)')] += 1
    return {'by_stage': {s: dict(k) for s, k in counts.items()}, 'unrecognised_extensions': dict(unknown)}
