"""Declared provenance versus observed content, and joint attribution along derivation links.

Workflow records state how files were made: shell scripts and job logs,
tool command lines kept in file headers (SAM/BAM @PG, VCF ##...Command,
fastp JSON), Snakemake's per-output metadata, tool parameter files. Each
command is parsed into the project files it reads and writes. Three things
follow from a command whose inputs include exactly one assembly version v:

  claim       every output was made from v;
  lineage     an output FASTA that is itself a version descends from v;
  link        every output shares the version of each version-bound input
              (variants from an alignment, proteins from an annotation).

Claims are compared with the content-based attribution: confirmed,
contradicted (the content decisively points to another version) or
unverifiable (the content carries no evidence). Links tie artefacts into
derivation chains. A chain is scored jointly: the log-likelihoods of its
members add, a member without evidence inherits the chain's version, and a
member whose own evidence decisively contradicts the rest of its chain is
reported as the place where the chain breaks (a file regenerated against
another version without its dependants, or the reverse).

Read files are linked to alignments by read-name sketches: both sides keep
the names whose hash falls in the same 1/1000 of the hash space, so the
fraction of an alignment's sketched names present in a read file's sketch
estimates the fraction of its reads that came from that file.
"""
from __future__ import annotations

import math
import re
import shlex
from collections import defaultdict
from pathlib import PurePosixPath

OUTPUT_FLAGS = {'-o', '--out', '--output', '-O', '--outdir', '--out-dir', '--output-dir', '--output_dir',
                '--prefix', '-out', '--outfile', '--output-file', '-y', '-x', '-w', '--out-prefix',
                '--outFileNamePrefix'}
COPY_TOOLS = {'cp', 'mv', 'ln', 'rsync', 'install'}
LIFT_TOOLS = {'liftoff', 'lifton', 'crossmap', 'crossmap.py', 'liftover', 'transanno', 'leviosam', 'leviosam2',
              'chain_lift', 'halliftover'}
SPLIT_RE = re.compile(r'\s*(?:;|&&|\|\|)\s*')


def _tokens(command):
    try:
        return shlex.split(command, comments=False, posix=True)
    except ValueError:
        return command.split()


class Resolver:
    """Maps tokens of a command to project files and directories."""

    def __init__(self, relpaths, root_name):
        self.files = set(relpaths)
        self.dirs = set()
        for r in relpaths:
            parts = r.split('/')
            for i in range(1, len(parts)):
                self.dirs.add('/'.join(parts[:i]))
        self.root = root_name

    def resolve(self, token):
        token = token.strip('\'"').rstrip(';,)')
        if '=' in token and token.startswith('-'):
            token = token.split('=', 1)[1]
        token = token.lstrip('<>').replace('\\', '/')
        if not token or token.startswith('-') or '://' in token:
            return None, None
        parts = [p for p in PurePosixPath(token).parts if p not in ('/', '.')]
        if not parts:
            return None, None
        for k in range(len(parts), 0, -1):
            if k == 1 and len(parts) > 1:
                break                              # a bare file name only matches tokens without directories
            cand = '/'.join(parts[-k:])
            if cand in self.files:
                return 'file', cand
            if cand in self.dirs:
                return 'dir', cand
        if len(parts) >= 2 and re.search(r'\.(f(ast)?[aq]|fna|gff3?|gtf|bam|cram|sam|vcf|bcf|bed|paf|agp|gfa|faa)(\.gz)?$',
                                         parts[-1], re.I):
            return 'external', token
        return None, None


def _strip_comment(line):
    """The command without a trailing shell comment (a # at a word start, outside quotes)."""
    q = None
    for i, ch in enumerate(line):
        if q:
            q = None if ch == q else q
        elif ch in '\'"':
            q = ch
        elif ch == '#' and (i == 0 or line[i - 1].isspace()):
            return line[:i]
    return line


def _is_lift(prog, toks):
    low = [t.lower() for t in toks]
    if prog.lower() in LIFT_TOOLS:
        return True
    if prog in ('picard', 'gatk') and any('liftovervcf' in t for t in low):
        return True
    if prog == 'bcftools' and '+liftover' in low:
        return True
    return prog == 'assemblytrace' and len(toks) > 1 and toks[1] == 'lift'


LIFT_TARGET_FLAGS = {'--to', '-R', '--reference', '-f', '--fasta-ref'}


def parse_command(command, resolver):
    """Inputs, outputs, the copy flag and the liftover target of one logical command (pipes joined).

    Liftover tools (Liftoff, LiftOn, CrossMap, UCSC liftOver, Picard or GATK
    LiftoverVcf, bcftools +liftover, assemblytrace lift, ...) move coordinates from
    one version to another: their outputs belong to the target, which is the
    first positional assembly for Liftoff and LiftOn (``liftoff target reference``)
    and the --to, -R / R= or -f argument otherwise.
    """
    inputs, outputs, external = [], [], []
    ext_in, ext_out = [], []                     # paths outside the project, to follow files made on the way
    copy = lift = False
    target = None
    for segment in SPLIT_RE.split(_strip_comment(command)):
        toks = _tokens(segment)
        while toks and (toks[0] in ('+', '++', 'time', 'srun', 'command', 'exec', 'env')
                        or re.match(r'^[A-Za-z_][A-Za-z0-9_]*=', toks[0])):
            toks = toks[1:]                       # set -x prefix, launchers and VAR=value prefixes
        if not toks:
            continue
        prog = PurePosixPath(toks[0]).name
        seg_lift = _is_lift(prog, toks)
        lift = lift or seg_lift
        positional = []
        nxt_out = skip = nxt_target = False
        for i, t in enumerate(toks[1:], 1):
            if skip:
                skip = False; continue
            if t in ('2>', '2>>', '&>', '&>>'):
                skip = True; continue             # stderr redirection: the next token is a log, not an input
            if t in ('>', '>>', '1>'):
                nxt_out = True; continue
            if t.startswith(('2>', '&>')) or t == '2>&1':
                continue
            if seg_lift and (t in LIFT_TARGET_FLAGS or t.startswith(('R=', 'REFERENCE_SEQUENCE='))):
                if '=' in t:
                    kind, ref = resolver.resolve(t.split('=', 1)[1])
                    if kind == 'file':
                        target = ref
                else:
                    nxt_target = True
                continue
            if t in OUTPUT_FLAGS or (prog in ('bowtie2', 'hisat2') and t == '-S'):
                nxt_out = True; continue
            is_out = nxt_out or t.startswith(('>', '1>')) or any(t.startswith(f + '=') for f in OUTPUT_FLAGS if f.startswith('--'))
            nxt_out = False
            kind, ref = resolver.resolve(t)
            if nxt_target:
                nxt_target = False
                if kind == 'file':
                    target = ref
            if kind in (None, 'external'):
                tok = t.strip('\'"').lstrip('<>').rstrip(';,)')
                if '=' in tok and tok.startswith('-'):
                    tok = tok.split('=', 1)[1]
                if ('/' in tok or re.search(r'\.(f(ast)?[aq]|fna|sam|bam|paf|gfa)(\.gz)?$', tok)) and \
                        not tok.startswith(('-', '$')) and '://' not in tok:
                    (ext_out if is_out else ext_in).append(tok.rstrip('/'))
                if kind == 'external':
                    external.append(ref)
                continue
            if is_out:
                outputs.append((kind, ref))
            else:
                positional.append((kind, ref))
        if seg_lift and target is None and prog.lower() in ('liftoff', 'lifton'):
            fa = [r for k_, r in positional if k_ == 'file' and re.search(r'\.(fa|fasta|fna|fas)(\.gz)?$', r, re.I)]
            if fa:
                target = fa[0]
        if prog in COPY_TOOLS and positional:
            copy = True
            if len(positional) >= 2:
                inputs.extend(positional[:-1])
            outputs.append(positional[-1])        # with one project path the source lies outside the project
        else:
            inputs.extend(positional)
    return {'inputs': list(dict.fromkeys(inputs)), 'outputs': list(dict.fromkeys(outputs)),
            'external': list(dict.fromkeys(external)), 'copy': copy, 'lift': lift, 'lift_target': target,
            'ext_inputs': list(dict.fromkeys(ext_in)), 'ext_outputs': list(dict.fromkeys(ext_out))}


def _nextflow_maps(artefacts):
    """Project files by resolved path and by (size, SHA-256), and every Nextflow task output mapped to the
    project file that publishes it (a link to it, or a copy with the same content)."""
    import os
    by_real, by_digest = {}, {}
    for a in artefacts:
        by_real.setdefault(a.get('link_target') or os.path.realpath(a['path']), a['relpath'])
        if a.get('sha256') and a.get('size') is not None:
            by_digest.setdefault((a['size'], a['sha256']), a['relpath'])
    published = {}
    for a in artefacts:
        if a['kind'] == 'nextflow_task' and a.get('record'):
            for path, (size, sha) in a['record'].get('outputs', {}).items():
                rel = by_real.get(path) or (by_digest.get((size, sha)) if sha else None)
                if rel:
                    published[path] = rel
    return by_real, published


def _nextflow_statement(a, by_real, published):
    r = a['record']
    if r.get('exitcode') not in (None, '0'):
        return None
    inputs, external, staged = [], [], {}
    for name, path in r.get('inputs_abs', []):
        rel = by_real.get(path) or published.get(path)
        if rel:
            inputs.append(('file', rel)); staged[name] = rel
        elif re.search(r'\.(f(ast)?[aq]|fna|gff3?|gtf|bam|cram|sam|vcf|bcf|bed|paf|agp|gfa|faa)(\.gz)?$', path, re.I):
            external.append(path)
    outputs = [('file', published[p]) for p in r.get('outputs', {}) if p in published]
    lift, target = False, None
    local = Resolver(list(staged), '')                   # the command names its inputs by their staged names
    for line in (r.get('shellcmd') or '').splitlines():
        line = _strip_comment(line).strip()
        if line and not line.startswith('#'):
            pc = parse_command(line, local)
            if pc.get('lift'):
                lift, target = True, staged.get(pc.get('lift_target'))
    cmd = ' '.join(x.strip() for x in (r.get('shellcmd') or '').splitlines() if x.strip() and not x.lstrip().startswith('#'))
    return {'source': a['relpath'], 'line': 0, 'command': (cmd or f'process {r.get("rule")}')[:500],
            'inputs': inputs, 'outputs': outputs, 'external': external, 'copy': False, 'origin': 'nextflow',
            'lift': lift, 'lift_target': target}


def collect_statements(artefacts, resolver):
    """Commands from workflow files, headers, Snakemake records and Nextflow task directories, with their resolved files."""
    out = []
    nf = None
    for a in artefacts:
        src = a['relpath']
        if a['kind'] == 'nextflow_task' and a.get('record'):
            if nf is None:
                nf = _nextflow_maps(artefacts)
            st = _nextflow_statement(a, *nf)
            if st and (st['inputs'] or st['outputs']):
                out.append(st)
            continue
        if a['kind'] == 'snakemake_record' and a.get('record'):
            r = a['record']
            outs = [resolver.resolve(r['output'])] if r.get('output') else []
            ins = [resolver.resolve(x) for x in r.get('input', [])]
            sh = parse_command(r['shellcmd'], resolver) if r.get('shellcmd') else {}
            st = {'source': src, 'line': 0, 'command': r.get('shellcmd') or f'rule {r.get("rule")}',
                  'inputs': [x for x in ins if x[0] in ('file', 'dir')], 'outputs': [x for x in outs if x[0] in ('file', 'dir')],
                  'external': [x[1] for x in ins if x[0] == 'external'], 'copy': False, 'origin': 'snakemake',
                  'lift': sh.get('lift', False), 'lift_target': sh.get('lift_target')}
            out.append(st); continue
        claims = list(a.get('claims') or [])
        if a['kind'] == 'workflow_script' and claims and all(isinstance(c, dict) for c in claims):
            from .shellexp import expand_script
            claims = expand_script([(c.get('line', 0), c['command']) for c in claims], resolver.files)
        header_claims = []
        if a['kind'] in ('bam', 'cram', 'sam', 'ubam'):
            header_claims = list(a.get('header', {}).get('programs', []))
        if a['kind'] in ('vcf',):
            header_claims = list(a.get('header', {}).get('claims', []))
        if a['kind'] in ('bcf', 'fastp', 'delta'):
            header_claims, claims = [c if isinstance(c, str) else c['command'] for c in claims], []
        for c in claims:
            cmd = c['command'] if isinstance(c, dict) else c
            st = parse_command(cmd, resolver)
            if st['inputs'] or st['outputs'] or st['external'] or st['ext_inputs'] or st['ext_outputs']:
                st.update(source=src, line=c.get('line', 0) if isinstance(c, dict) else 0, command=cmd[:500], origin='workflow')
                out.append(st)
        for cmd in header_claims:              # the file itself is the output of its recorded command
            st = parse_command(cmd, resolver)
            st['outputs'] = [('file', src)]
            if st['inputs'] or st['external']:
                st.update(source=src, line=0, command=cmd[:500], origin='header')
                out.append(st)
    return out


def _expand(item, files_by_dir):
    kind, ref = item
    if kind == 'file':
        return [ref]
    return files_by_dir.get(ref, [])


def derive(statements, artefacts, version_of_file, same_content):
    """Claims (artefact -> declared versions), lineage edges, links and copy checks."""
    files_by_dir = defaultdict(list)
    for a in artefacts:
        parts = a['relpath'].split('/')
        for i in range(1, len(parts)):
            files_by_dir['/'.join(parts[:i])].append(a['relpath'])
    kind_of = {a['relpath']: a['kind'] for a in artefacts}
    claims, lineage, links, copies = defaultdict(list), [], [], []
    from .formats import VERSION_BOUND
    writes = defaultdict(list)
    for st in statements:
        for o in st['outputs']:
            for f in _expand(o, files_by_dir):
                writes[f].append((st['source'], st['line']))
    behind = {}            # path outside the project -> versions it was made from (empty: made from none)

    def behind_of(x):
        if re.search(r'\.(f(ast)?q|fq)(\.gz)?$', x, re.I):
            return frozenset()                         # sequencing reads: made from no assembly version
        hit = None
        for d, vs in behind.items():
            if x == d or x.startswith(d + '/'):
                if hit is None or len(d) > len(hit[0]):
                    hit = (d, vs)
        return None if hit is None else hit[1]

    for st in statements:
        ins = [f for i in st['inputs'] for f in _expand(i, files_by_dir)]
        outs = [f for o in st['outputs'] for f in _expand(o, files_by_dir)]
        in_versions = {version_of_file[f] for f in ins if f in version_of_file}
        where = f'{st["source"]}:{st["line"]}' if st['line'] else st['source']
        via = [behind_of(x) for x in st.get('ext_inputs', ())]
        known = [v for v in via if v is not None]
        via_versions = set().union(*known) if known else set()
        if st.get('ext_outputs') and not st.get('lift'):
            made_from = in_versions | via_versions
            # recorded as made from no version only when every path it read is accounted for
            for x in st['ext_outputs']:
                if made_from or (known and len(known) == len(via)) or not via:
                    behind[x] = frozenset(made_from)
        if not in_versions and via and len(known) == len(via) and not st.get('lift'):
            for o in outs:
                if o in version_of_file:
                    if len(via_versions) == 1:
                        v = next(iter(via_versions))
                        if not same_content(version_of_file[o], v):
                            lineage.append({'parent': v, 'child': version_of_file[o], 'where': where,
                                            'command': st['command'], 'through': st['ext_inputs'][:3]})
                    elif not via_versions:
                        lineage.append({'parent': None, 'child': version_of_file[o], 'where': where,
                                        'command': st['command'], 'through': st['ext_inputs'][:3]})
        if st['copy']:
            for o in outs:
                if any(src_ == st['source'] and ln > st['line'] for src_, ln in writes.get(o, [])):
                    continue                          # overwritten later in the same record: not checkable as a copy
                for i in ins:
                    if i != o:
                        copies.append({'source': i, 'copy': o, 'where': where})
        if st.get('lift'):
            tv = version_of_file.get(st.get('lift_target'))
            for o in outs:
                if tv and o not in version_of_file and (kind_of.get(o) in VERSION_BOUND or kind_of.get(o) == 'contig_table'):
                    claims[o].append({'version': tv, 'where': where, 'command': st['command'], 'how': 'lift_target'})
                for i in ins:
                    if i != o and i not in version_of_file and kind_of.get(i) in VERSION_BOUND and kind_of.get(o) in VERSION_BOUND:
                        links.append({'a': o, 'b': i, 'where': where, 'kind': 'lifted'})
            continue
        if len(in_versions) > 1:
            for o in outs:
                for i in ins:
                    if i != o and i not in version_of_file and kind_of.get(i) in VERSION_BOUND and kind_of.get(o) in VERSION_BOUND:
                        links.append({'a': o, 'b': i, 'where': where, 'kind': 'several_versions_in'})
            continue
        if len(in_versions) == 1:
            v = next(iter(in_versions))
            for o in outs:
                if o in version_of_file:
                    if not st['copy'] and not same_content(version_of_file[o], v):
                        lineage.append({'parent': v, 'child': version_of_file[o], 'where': where, 'command': st['command']})
                elif kind_of.get(o) in VERSION_BOUND or kind_of.get(o) == 'contig_table':
                    claims[o].append({'version': v, 'where': where, 'command': st['command']})
        for o in outs:
            for i in ins:
                if i != o and i not in version_of_file and (kind_of.get(i) in VERSION_BOUND) \
                        and (kind_of.get(o) in VERSION_BOUND) and not kind_of.get(i, '').endswith('index'):
                    links.append({'a': o, 'b': i, 'where': where, 'kind': 'derived_from'})
    return dict(claims), lineage, links, copies


def compare_claims(claims, attribution_of, same_content):
    rows = []
    for f, cl in sorted(claims.items()):
        declared = sorted({c['version'] for c in cl})
        att = attribution_of.get(f, {})
        best, status = att.get('best'), att.get('status')
        if len(declared) > 1 and not all(same_content(declared[0], d) for d in declared):
            verdict = 'conflicting_declarations'
        elif status in ('matches_no_version', 'inconsistent_with_every_version'):
            verdict = 'contradicted_by_unlisted_reference'
        elif status == 'conflicting_evidence':
            verdict = 'conflicting_evidence'
        elif not isinstance(best, str) or status in ('no_evidence', 'weak', 'undecided', None):
            verdict = 'unverifiable'
        elif any(same_content(best, d) for d in declared):
            verdict = 'confirmed'
        elif status in ('decisive', 'very_strong', 'strong'):
            verdict = 'contradicted'
        else:
            verdict = 'unverifiable'
        rows.append({'artefact': f, 'declared': declared, 'observed': best, 'observed_status': status,
                     'verdict': verdict, 'where': [c['where'] for c in cl][:5]})
    return rows


def compare_lineage(lineage, versions, same_content):
    parent = {v['id']: v.get('parent') for v in versions}
    rows = []
    for e in lineage:
        if not e.get('parent'):
            continue                                  # a version recorded as made from reads alone
        inferred = parent.get(e['child'])
        ok = inferred is not None and same_content(inferred, e['parent'])
        rows.append({**e, 'inferred_parent': inferred, 'verdict': 'confirmed' if ok else 'differs'})
    return rows


JOINT_LINKS = ('derived_from', 'shared_identifiers')
LINK_ERROR = 0.05            # probability that a recorded derivation crosses to another version
BREAK_P = 0.95
POSSIBLE_BREAK_P = 0.5
INHERIT_P = 0.9              # one link alone gives at most 1 - lambda


def _lnorm(d):
    m = max(d.values())
    z = m + math.log(sum(math.exp(x - m) for x in d.values()))
    return {k: x - z for k, x in d.items()}


def joint_attribution(attributions, links, same_content, *, link_error=LINK_ERROR):
    """Belief propagation over derivation links between files.

    Each file contributes its own evidence (the bounded group likelihood of its
    attribution); a link (a derived file and what it was made from, or files
    sharing gene identifiers) is a factor that prefers both ends on the same
    version, psi = 1 - lambda for the same content class and lambda/(V-1)
    otherwise. Liftovers and commands reading several versions are not same-version
    links and are left out. Sum-product gives each file's marginal; a file without
    evidence of its own inherits the version its chain makes at least 90% probable,
    and a link whose ends are, jointly, more than 95% likely to lie on different
    versions is reported as a break (more than 50%: a possible break), with the
    evidence of both ends: the data cannot say which end is the stale one. Frame-integrity evidence of an
    annotation is dropped when proteins linked to it already test the same CDS.
    """
    att = {r['relpath']: r for r in attributions}
    use = [l for l in links if l.get('kind', 'derived_from') in JOINT_LINKS and l['a'] in att and l['b'] in att
           and l['a'] != l['b']]
    nbr = defaultdict(set)
    for l in use:
        nbr[l['a']].add(l['b']); nbr[l['b']].add(l['a'])
    if not nbr:
        return {'chains': [], 'inherited': {}, 'breaks': []}
    versions = None
    for r in attributions:
        ll = r['attribution'].get('log_likelihood')
        if ll:
            versions = sorted(ll, key=lambda v: int(v[1:]) if v[1:].isdigit() else 0); break
    if versions is None:
        return {'chains': [], 'inherited': {}, 'breaks': []}
    V = len(versions)
    lpsi = {(x, y): math.log(1 - link_error) if same_content(x, y) else math.log(link_error / max(1, V - 1))
            for x in versions for y in versions}
    shared = {l['b'] for l in use if l.get('kind') == 'shared_identifiers'} | \
             {l['a'] for l in use if l.get('kind') == 'shared_identifiers'}

    def unary(m):
        a = att[m]['attribution']
        ll = dict(a.get('log_likelihood') or {})
        if not ll:
            return {v: 0.0 for v in versions}, False
        g = (a.get('groups') or {}).get('cds_frame')
        if m in shared and g:
            ll = {v: ll[v] - g['log_likelihood'][v] for v in versions}
        return {v: ll.get(v, 0.0) for v in versions}, True
    U, has = {}, {}
    for m in nbr:
        U[m], has[m] = unary(m)
    msg = {(a, b): {v: 0.0 for v in versions} for a in nbr for b in nbr[a]}
    for _ in range(60):                               # exact on trees after diameter rounds; damped on cycles
        new = {}
        for (a, b) in msg:
            h = {x: U[a][x] + sum(msg[(c, a)][x] for c in nbr[a] if c != b) for x in versions}
            out = {}
            for y in versions:
                terms = [h[x] + lpsi[(x, y)] for x in versions]
                mx = max(terms)
                out[y] = mx + math.log(sum(math.exp(t - mx) for t in terms))
            out = _lnorm(out)
            old = msg[(a, b)]
            new[(a, b)] = {v: math.log(0.5 * math.exp(out[v]) + 0.5 * math.exp(old[v])) for v in versions}
        delta = max(abs(new[e][v] - msg[e][v]) for e in msg for v in versions)
        msg = new
        if delta < 1e-9:
            break
    marg = {}
    for m in nbr:
        marg[m] = _lnorm({x: U[m][x] + sum(msg[(c, m)][x] for c in nbr[m]) for x in versions})
    seen, chains = set(), []
    for m in nbr:
        if m in seen:
            continue
        comp, stack = [], [m]
        seen.add(m)
        while stack:
            x = stack.pop(); comp.append(x)
            for y in nbr[x]:
                if y not in seen:
                    seen.add(y); stack.append(y)
        tot = _lnorm({v: sum(marg[x][v] for x in comp) for v in versions})
        best = max(tot, key=tot.get)
        chains.append({'members': sorted(comp), 'consensus': best,
                       'members_versions': {x: max(marg[x], key=marg[x].get) for x in sorted(comp)},
                       'members_probability': {x: round(math.exp(max(marg[x].values())), 4) for x in sorted(comp)}})
    inherited = {}
    for m in nbr:
        if not has[m]:
            v = max(marg[m], key=marg[m].get)
            p = math.exp(marg[m][v])
            if p >= INHERIT_P:
                inherited[m] = {'version': v, 'probability': round(p, 4), 'via': sorted(nbr[m])}
    breaks, done = [], set()
    for l in use:
        a, b = l['a'], l['b']
        if (a, b) in done or (b, a) in done or not (has[a] and has[b]):
            continue
        done.add((a, b))
        ha = {x: U[a][x] + sum(msg[(c, a)][x] for c in nbr[a] if c != b) for x in versions}
        hb = {y: U[b][y] + sum(msg[(c, b)][y] for c in nbr[b] if c != a) for y in versions}
        joint = {(x, y): ha[x] + hb[y] + lpsi[(x, y)] for x in versions for y in versions}
        mx = max(joint.values())
        z = sum(math.exp(t - mx) for t in joint.values())
        p_diff = sum(math.exp(t - mx) for (x, y), t in joint.items() if not same_content(x, y)) / z
        if p_diff > POSSIBLE_BREAK_P:
            xa = max(versions, key=lambda x: ha[x]); yb = max(versions, key=lambda y: hb[y])
            sa, sb = att[a]['attribution'], att[b]['attribution']
            breaks.append({'files': [a, b], 'versions': [xa, yb], 'probability_different': round(p_diff, 4),
                           'level': 'break' if p_diff > BREAK_P else 'possible_break',
                           'evidence': {a: {'status': sa['status'], 'log10_bayes_factor': sa.get('log10_bayes_factor')},
                                        b: {'status': sb['status'], 'log10_bayes_factor': sb.get('log10_bayes_factor')}},
                           'where': l.get('where'), 'link': l.get('kind', 'derived_from')})
    return {'chains': chains, 'inherited': inherited, 'breaks': breaks}


def read_links(artefacts, min_sketch=20):
    """Which read files each alignment's reads came from; paired-file and QC report consistency."""
    reads = [a for a in artefacts if a['kind'] in ('fastq', 'reads_fasta', 'ubam')]
    sketches = {a['relpath']: set(a.get('reads', {}).get('name_sketch') or a.get('read_name_sketch') or []) for a in reads}
    out = {'alignment_sources': [], 'pairs': [], 'qc_reports': []}
    full = {a['relpath']: set(a['reads']['all_names']) for a in reads if a.get('reads', {}).get('all_names')}
    for a in artefacts:
        if a['kind'] not in ('bam', 'cram', 'sam'):
            continue
        s, first = set(a.get('read_name_sketch') or []), set(a.get('read_first_names') or [])
        cont = {}
        if len(s) >= min_sketch:                  # comparable hashed subsamples
            for r, t in sketches.items():
                if t:
                    cont[r] = len(s & t) / len(s)
        if first:                                 # small read files keep every name
            for r, t in full.items():
                cont[r] = max(cont.get(r, 0.0), len(first & t) / len(first))
        if not cont:
            out['alignment_sources'].append({'alignment': a['relpath'], 'status': 'not_evaluable',
                                             'reason': 'too few reads to compare names'})
            continue
        src = [{'reads': r, 'containment': round(c, 3)} for r, c in sorted(cont.items(), key=lambda x: -x[1]) if c >= 0.05]
        explained = max(cont.values()) if cont else 0.0
        if len(s) >= min_sketch:
            union = set().union(*[t for t in sketches.values() if t]) if sketches else set()
            explained = max(explained, len(s & union) / len(s))
        out['alignment_sources'].append({'alignment': a['relpath'], 'sources': src, 'explained': round(explained, 3),
                                         'status': 'reads_in_project' if explained >= 0.9 else
                                         ('partly_in_project' if explained >= 0.1 else 'reads_not_in_project')})
    by_pair = defaultdict(dict)
    for a in reads:
        pk = a.get('reads', {}).get('pair_key')
        if pk:
            d = str(PurePosixPath(a['relpath']).parent)
            by_pair[pk[0] if d == '.' else f'{d}/{pk[0]}'][pk[1]] = a
    for key, mates in by_pair.items():
        if set(mates) != {'1', '2'}:
            out['pairs'].append({'pair': key, 'status': 'mate_missing', 'present': sorted(m['relpath'] for m in mates.values())})
            continue
        r1, r2 = mates['1'], mates['2']
        c1, c2 = r1['reads']['count'], r2['reads']['count']
        s1, s2 = set(r1['reads']['name_sketch']), set(r2['reads']['name_sketch'])
        same = len(s1 & s2) / len(s1 | s2) if (s1 | s2) else (1.0 if r1['reads'].get('first_name') == r2['reads'].get('first_name') else 0.0)
        if same == 0 and r1['reads'].get('first_name') != r2['reads'].get('first_name'):
            continue                      # no shared read names: numbered chunks (MinKNOW _1, _2), not mates
        status = 'consistent' if c1 == c2 and same >= 0.99 else 'inconsistent'
        out['pairs'].append({'pair': key, 'mate1': r1['relpath'], 'mate2': r2['relpath'], 'reads1': c1, 'reads2': c2,
                             'shared_names': round(same, 4), 'status': status})
    counts = {a['relpath']: a['reads']['count'] for a in reads if a.get('reads', {}).get('count')}
    for a in artefacts:
        q = a.get('qc')
        if not q or q.get('read_count') is None:
            continue
        named = q.get('reports_on')
        match = [r for r, c in counts.items() if c == q['read_count'] or (q.get('paired') and c * 2 == q['read_count'])]
        by_name = [r for r in counts if named and PurePosixPath(r).name == named]
        status = 'matches' if match and (not by_name or set(by_name) & set(match)) else (
            'count_differs' if by_name else 'no_read_file_with_this_count')
        out['qc_reports'].append({'report': a['relpath'], 'read_count': q['read_count'], 'reports_on': named,
                                  'matching_read_files': match, 'status': status})
    return out
