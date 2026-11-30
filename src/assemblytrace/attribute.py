"""Attribute every version-bound artefact to the assembly version it was made from.

Provenance evidence must depend on the reference, not on the sample. Reads
carry the sample's true alleles whichever version they were aligned to, so
read sequences never enter attribution.

Evidence items are grouped by the mechanism that produced them inside one
file, because the ways a file comes to point at the wrong version act on the
whole file, not on single items: a caller given another FASTA, calls against
two versions concatenated, a header copied or rewritten, MD tags regenerated
against another reference, an annotation lifted from elsewhere. Items within a
group are therefore not independent evidence.

  group        items                                           item e   group d
  header       names, exact lengths, M5 and sequence digests   0.01*    0.01
  coordinates  names and coordinate bounds only                0.05     0.05
  ref_alleles  VCF REF alleles at sites where versions differ   0.01     0.01
  md_bases     reference bases implied by BAM MD tags           0.02     0.05
  proteins     proteins, CDS or protein MD5s against the
               translations of their CDS under each version     0.01     0.02
  metrics      summary statistics of one report                 0.05     0.10
  cds_frame    gene models intact under a version (quality,
               not provenance; skipped for transferred models)  0.05     0.30
  label        a version's file name in a command or header     0.20     0.30
  (* 0.001 for M5 and sequence digests)

Within a group, item i names the set S_i of versions consistent with it, and
L_g(v) = prod_i (1 - e_i)^[v in S_i] e_i^[v not in S_i]. With probability d the
whole group reflects some other listed version (or none), so the group
likelihood is P_g(v) = (1 - d) L_g(v) + d sum_u prior(u) L_g(u). The prior is
uniform over content classes and split equally among the renamed or reordered
copies inside a class; the same weights govern the misleading-group mixture.
Thus adding equivalent copies does not change the mixture's class weights.
Groups multiply. Version selection and the reported version Bayes factor use
likelihoods, not posterior odds. Content-class results marginalize over member
versions and are reported separately from resolution of a particular version.

Each group is also checked against its own best version: if the number of
items inconsistent with it is improbable under the item error (binomial tail
below 0.001 with at least 3 such items), no listed version explains that
group, and the file is reported as inconsistent with every version (a file
made from a version not in the project, or mixed from several). Groups that
favour versions of different content classes with a group log10 Bayes factor
of 1 or more are reported as conflicting evidence. Otherwise the best version is labelled on
Jeffreys' (1961) scale of the Bayes factor against the runner-up: decisive
(log10 >= 2), very strong (>= 1.5), strong (>= 1), substantial (>= 0.5),
weak. Posteriors are among the listed versions only and conditional on the
model; they say nothing about versions that are absent from the project.
"""
from __future__ import annotations

import math
import random
import re
from collections import Counter, defaultdict
from pathlib import Path, PurePosixPath

from .core import _contigs, _open, _TRANS
from .annotation import parse_gff, _translate, _proteins, _without_terminal_stop

# A protein is the translation of a gene model moved exactly into a version, so in a file made from a listed version
# every protein fits that version. On the development data (234 protein files of 26 real projects and 1,416 of
# synthetic seeds 31 to 50, freeze 8) 1 of 3,697,504 proteins fit no version (95% upper bound 1.3e-6); 1e-5 keeps the
# same margin as MD. At 0.01, the 14 to 27 proteins of a missing version of the same layout among about 1,800 passed.
PROTEIN_ERROR = 1e-5
# Share of complete gene models, away from changed sites, that read as no open frame on the assembly they were
# predicted on (unflagged pseudogenes, models a predictor closed early). Census pilot (protocol 4.9): 2 of 198,474
# models in 20 published annotations, at most 1 in 5,572 (1.8e-4) in one file; 0.002 is ten times that file's rate.
FRAME_FIT_ERROR = 0.002
GROUPS = {
    'header': (0.01, 0.01),
    'coordinates': (0.05, 0.05),
    'ref_alleles': (0.01, 0.01),
    'md_bases': (0.02, 0.05),
    'proteins': (PROTEIN_ERROR, 0.02),
    'metrics': (0.05, 0.10),
    'cds_frame': (0.05, 0.30),
    'cds_fit': (FRAME_FIT_ERROR, 0.01),
    'label': (0.20, 0.30),
    'sequences': (0.001, 0.01),
    'digests': (0.001, 0.01),
}
DIGEST_ERROR = 0.001
STRONG_GROUPS = ('header', 'coordinates', 'ref_alleles', 'md_bases', 'proteins', 'digests')
# Groups that read the bases of the reference itself. Names, lengths, coordinate bounds, summary statistics and
# file names fit any version of equal layout, listed or not (polishing rounds often keep every length), and intact
# reading frames fit any version without a frame-breaking difference, so without one of these groups no
# attribution is reported as confident.
CONTENT_GROUPS = ('ref_alleles', 'md_bases', 'proteins', 'sequences', 'digests')
CAPPED_STATUS = 'substantial'
# A version that is not listed is seen only where the file tests a base at which it differs, so a confident label
# also needs the file to test the reference at enough places (VCF records, MD sites and reads, genes), unless it
# carries digests of whole sequences, which test every base.
WHOLE_SEQUENCE_GROUPS = ('digests', 'sequences')
MIN_CONTENT_OBSERVATIONS = 50
JEFFREYS = ((2.0, 'decisive'), (1.5, 'very_strong'), (1.0, 'strong'), (0.5, 'substantial'))
ATTRIBUTED = ('decisive', 'very_strong', 'strong', 'substantial', 'weak')
CONFIDENT = ('decisive', 'very_strong', 'strong')
FIT_P, FIT_MIN = 1e-3, 3
CONFLICT_LOG10 = 1.0
MAX_PROTEIN_CHECKS = 2000
MAX_FIT_CHECKS = 20000         # sequences away from changed sites checked for fit
FRAME_SAMPLE = 300             # genes used to tell the numbering of gene models
LINK_MIN_FIT = 0.8            # share of checked sequences a GFF must reproduce to be taken as their annotation
LINK_MIN_CHECKED = 10
MAX_MD_SITES = 300
MD_READS = 20000
MD_WINDOWS = 5000            # places over the reference where reads are sampled
MD_READS_PER_PLACE = 3
MD_BASES = 2_000_000          # aligned bases checked at most
# MD restates the reference: a read fits no listed version only if the file was made from another one. On the
# development projects (PRJEB51164, NanoVarBench, freeze-3 isolates) 0 of 1,913,427 reads of files made from a
# listed version fit no version (95% upper bound 1.6e-6); 1e-5 keeps a sixfold margin. At 0.001, thousands of
# sampled reads tolerated a dozen that fit nothing, so a file from a missing version of the same layout passed.
MD_READ_ERROR = 1e-5
NOT_VERSION_BOUND = ('fastq', 'reads_fasta', 'ubam', 'raw_signal')
TABLE_SUFFIXES = ('.txt', '.tsv', '.csv', '.tab', '.stats', '.summary', '.out', '.txt.gz', '.tsv.gz')
LIFT_ATTRIBUTES = ('valid_ORF', 'partial_mapping', 'extra_copy_number', 'copy_num_ID', 'sequence_ID',
                   'low_identity', 'matches_ref_protein', 'mutation')
FASTA_EXTENSIONS = ('.fasta', '.fa', '.fna', '.fas', '.fsa')
IUPAC_FIRST = {'R': 'A', 'Y': 'C', 'S': 'C', 'W': 'A', 'K': 'G', 'M': 'A', 'B': 'C', 'D': 'A', 'H': 'A', 'V': 'A'}
LN10 = math.log(10)


def _lse(xs):
    m = max(xs)
    if m == float('-inf'):
        return m
    return m + math.log(sum(math.exp(x - m) for x in xs))


def binom_sf(k: int, n: int, p: float) -> float:
    """P(X >= k) for X ~ Binomial(n, p), summed in log space."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    lp, lq = math.log(p), math.log1p(-p)
    terms = [math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1) + j * lp + (n - j) * lq
             for j in range(k, n + 1)]
    return min(1.0, math.exp(_lse(terms)))


def jeffreys(log10_bf):
    for cut, label in JEFFREYS:
        if log10_bf >= cut:
            return label
    return 'weak'


class Evidence:
    """Evidence items of one artefact, grouped by the mechanism that produced them."""

    def __init__(self, versions):
        self.versions = [v['id'] for v in versions]
        self.content = {v['id']: v.get('content_class') or v['id'] for v in versions}
        size = Counter(self.content.values())
        self.classes = {}
        for v in self.versions:
            self.classes.setdefault(self.content[v], []).append(v)
        self.log_prior = {v: -math.log(len(size) * size[self.content[v]]) for v in self.versions}
        self.items = defaultdict(list)
        self.observed = Counter()

    def add(self, group: str, consistent, error: float = None):
        e = GROUPS[group][0] if error is None else error
        self.items[group].append((frozenset(consistent), e))
        self.observed[group] += 1

    def observe(self, group: str, n: int = 1):
        """Observations that every listed version fits: no item, but each tested the reference at one more place."""
        self.observed[group] += n

    def __bool__(self):
        return any(self.items.values())

    def _group(self, g):
        items, d = self.items[g], GROUPS[g][1]
        ll = {v: sum(math.log1p(-e) if v in c else math.log(e) for c, e in items) for v in self.versions}
        if len(self.versions) > 1:
            mix = _lse([ll[v] + self.log_prior[v] for v in self.versions])
            lp = {v: _lse([math.log1p(-d) + ll[v], math.log(d) + mix]) for v in self.versions}
        else:
            lp = dict(ll)
        ranked = sorted(self.versions, key=lambda v: (-lp[v], int(v[1:]) if v[1:].isdigit() else 0))
        own = ranked[0]
        n = len(items)
        k = sum(own not in c for c, _ in items)
        ebar = sum(e for _, e in items) / n
        # the fit test counts every observation: those that every version fits carry no item, but each was a chance
        # for the best version to fail
        n_obs = max(n, self.observed[g])
        # Conflicts concern different sequence contents. An equally supported
        # renamed copy must not hide a group's preference over another class.
        runner = next((v for v in ranked if self.content[v] != self.content[own]), None)
        lbf = (lp[own] - lp[runner]) / LN10 if runner is not None else None
        support = Counter(v for c, _ in items for v in c)
        return {'items': n, 'observations': n_obs, 'best': own, 'inconsistent_with_best': k,
                'discordance': round(k / n_obs, 4), 'fit_p': binom_sf(k, n_obs, ebar),
                'log10_bayes_factor': None if lbf is None else round(lbf, 3),
                'compared_version': runner, 'bayes_factor_scope': 'versions_from_distinct_content_classes',
                'matching_no_version': sum(1 for c, _ in items if not c),
                'consistent': {v: support.get(v, 0) for v in self.versions}, 'log_likelihood': lp}

    def summary(self) -> dict:
        if not self.versions:
            return {'status': 'no_evidence', 'best': None, 'posterior': {}, 'log10_bayes_factor': None,
                    'evidence_counts': {}, 'support': {}, 'groups': {}, 'reason': 'no_candidate_versions',
                    'content_class_attribution': {'status': 'no_evidence', 'best': None, 'posterior': {},
                                                  'log10_bayes_factor': None}}
        groups = {g: self._group(g) for g in sorted(self.items) if self.items[g]}
        if not groups:
            return {'status': 'no_evidence', 'best': None, 'posterior': {}, 'log10_bayes_factor': None,
                    'evidence_counts': {}, 'support': {}, 'groups': {},
                    'content_class_attribution': {'status': 'no_evidence', 'best': None, 'posterior': {},
                                                  'log10_bayes_factor': None}}
        total = {v: sum(r['log_likelihood'][v] for r in groups.values()) for v in self.versions}
        post_log = {v: total[v] + self.log_prior[v] for v in self.versions}
        z = _lse(list(post_log.values()))
        post = {v: math.exp(post_log[v] - z) for v in self.versions}
        # A posterior-odds contrast also contains the prior odds. In particular,
        # a version in a large class has a smaller prior than a singleton class;
        # that is not evidence against it and must not create a confident label.
        ranked = sorted(self.versions, key=lambda v: -total[v])
        best = ranked[0]
        lbf = (total[best] - total[ranked[1]]) / LN10 if len(ranked) > 1 else None
        ties = [v for v in ranked if abs(total[v] - total[best]) < 1e-9]
        class_ll = {c: _lse([total[v] for v in members]) - math.log(len(members))
                    for c, members in self.classes.items()}
        class_ranked = sorted(self.classes, key=lambda c: -class_ll[c])
        class_leading = class_ranked[0]
        class_lbf = (class_ll[class_leading] - class_ll[class_ranked[1]]) / LN10 if len(class_ranked) > 1 else None
        class_ties = [c for c in class_ranked if abs(class_ll[c] - class_ll[class_leading]) < 1e-9]
        class_status = 'undecided' if len(class_ties) > 1 else jeffreys(class_lbf) if class_lbf is not None else 'decisive'
        class_best = class_ties if len(class_ties) > 1 else class_leading
        strong = [g for g in groups if g in STRONG_GROUPS]
        misfit = {g: r for g, r in groups.items()
                  if r['inconsistent_with_best'] >= FIT_MIN and r['fit_p'] < FIT_P}
        conflict = sorted(g for g, r in groups.items()
                          if (r['log10_bayes_factor'] or 0) >= CONFLICT_LOG10
                          and self.content[r['best']] != self.content[best])
        closest = None
        if strong and all(groups[g]['matching_no_version'] == groups[g]['items'] for g in strong):
            status, best_out = 'matches_no_version', None
        elif misfit:
            status, best_out = 'inconsistent_with_every_version', None
            g, r = max(misfit.items(), key=lambda x: x[1]['items'])
            closest = {'group': g, 'version': r['best'], 'inconsistent': r['inconsistent_with_best'], 'items': r['items']}
        elif conflict:
            status, best_out = 'conflicting_evidence', None
        elif len(ties) > 1:
            status, best_out = 'undecided', ties
        else:
            status, best_out = (jeffreys(lbf) if lbf is not None else 'decisive'), best
        if status in ('matches_no_version', 'inconsistent_with_every_version', 'conflicting_evidence'):
            class_status, class_best = status, None
        content_obs = sum(self.observed[g] for g in CONTENT_GROUPS)
        whole = any(g in WHOLE_SEQUENCE_GROUPS for g in groups)
        basis = ('content' if whole or content_obs >= MIN_CONTENT_OBSERVATIONS else 'content_sparse') \
            if any(g in CONTENT_GROUPS for g in groups) else 'layout_only'
        capped_from = None
        if status in CONFIDENT and basis != 'content':
            capped_from, status = status, CAPPED_STATUS
        class_capped_from = None
        if class_status in CONFIDENT and basis != 'content':
            class_capped_from, class_status = class_status, CAPPED_STATUS
        for r in groups.values():
            r['log_likelihood'] = {v: round(x, 6) for v, x in r['log_likelihood'].items()}
        return {'status': status, 'best': best_out, 'leading': best, 'posterior': post,
                'log10_bayes_factor': None if lbf is None else round(lbf, 3),
                'bayes_factor_scope': 'versions',
                'log_likelihood': {v: round(x, 6) for v, x in total.items()},
                'content_class_attribution': {
                    'status': class_status, 'best': class_best, 'leading': class_leading,
                    'posterior': {c: sum(post[v] for v in members) for c, members in self.classes.items()},
                    'log_likelihood': {c: round(x, 6) for c, x in class_ll.items()},
                    'log10_bayes_factor': None if class_lbf is None else round(class_lbf, 3),
                    'bayes_factor_scope': 'content_classes', 'capped_from': class_capped_from},
                'closest': closest, 'conflicting_groups': conflict,
                'evidence_counts': {g: r['items'] for g, r in groups.items()},
                'discordance': {g: r['discordance'] for g, r in groups.items() if r['discordance']},
                'support': {g: {v: c for v, c in r['consistent'].items() if c} for g, r in groups.items()},
                'groups': groups, 'basis': basis, 'capped_from': capped_from, 'content_observations': content_obs,
                'scope': 'likelihood-based version selection; posterior among the listed versions, under the model'}


# ---------------------------------------------------------------- helpers

def coordinate_versions(names, lengths, versions) -> set:
    """Versions whose contig names and lengths contain the header's."""
    out = set()
    if not names:
        return out
    pairs = set(zip(names, lengths))
    for v in versions:
        if pairs <= set(zip(v['names'], v['lengths'])):
            out.add(v['id'])
    return out


def _version_seqs(versions):
    cache = {}

    def get(vid):
        if vid not in cache:
            v = next(x for x in versions if x['id'] == vid)
            cache[vid] = {h.split()[0]: s.upper() for h, s in _contigs(v['representative'])}
        return cache[vid]
    return get


def _stem(name):
    n = name.lower()
    if n.endswith('.gz'):
        name, n = name[:-3], n[:-3]
    for ext in FASTA_EXTENSIONS:
        if n.endswith(ext):
            return name[:-len(ext)]
    return name


def label_versions(text, versions, *, stems=False) -> set:
    """Versions one of whose file names occurs as a path token of ``text`` (basename, or stem for reports)."""
    if not text:
        return set()
    tokens = {PurePosixPath(t.replace('\\', '/')).name for t in re.split(r'[\s=,;:\'"<>|()]+', text) if t}
    tokens.discard('')
    hits = set()
    for v in versions:
        for f in v['files']:
            base = PurePosixPath(f).name
            if base in tokens or (stems and _stem(base) in tokens):
                hits.add(v['id'])
    return hits


def _label_evidence(text, versions, ev, all_ids, *, stems=False):
    hits = label_versions(text, versions, stems=stems)
    if hits and hits != all_ids:
        ev.add('label', hits)
    return hits


def _ref_matches(ref, asm):
    """A VCF REF allele against assembly bases; ambiguity codes reduce to their first base (VCF 4.3 1.6.1)."""
    if len(ref) != len(asm):
        return False
    return all(r == a or IUPAC_FIRST.get(a) == r for r, a in zip(ref, asm))


# ---------------------------------------------------------------- coordinate systems (all formats)

def side_evidence(s, versions, ev, all_ids) -> dict:
    """Names, exact lengths, coordinate bounds, sequence digests, MD5s and labels of one side."""
    out = {}
    if s.get('names'):
        ok = set()
        for v in versions:
            have = dict(zip(v['names'], v['lengths']))
            name = lambda n: n if n in have or '|' not in n else n.rsplit('|', 1)[-1]    # gnl|db|id, lcl|id
            if all(name(n) in have for n in s['names']) \
                    and all(have[name(n)] == l for n, l in s.get('lengths', {}).items() if name(n) in have) \
                    and all(have[name(n)] >= p for n, p in s.get('max_pos', {}).items() if name(n) in have):
                ok.add(v['id'])
        if ok != all_ids:
            ev.add('header' if s.get('lengths') else 'coordinates', ok)
        out['coordinate_versions'] = sorted(ok)
    if s.get('digests'):
        want = set(s['digests'].values())
        ok = {v['id'] for v in versions if want <= set(v['sequence_digests'])}
        if ok != all_ids:
            ev.add('digests', ok)
        out['sequence_versions'] = sorted(ok)
    if s.get('md5'):
        ok = set()
        for v in versions:
            table = dict(zip(v['names'], v.get('md5', [])))
            if all(table.get(n) == d.lower() for n, d in s['md5'].items()):
                ok.add(v['id'])
        if ok != all_ids:
            ev.add('digests', ok)
        out['md5_versions'] = sorted(ok)
    if s.get('labels'):
        out['label_versions'] = sorted(_label_evidence(' '.join(s['labels']), versions, ev, all_ids))
    return out


def kmer_total_evidence(totals, versions, ev, all_ids) -> dict:
    """Per-scaffold k-mer totals (Merqury): a version fits when one k makes length - k + 1 equal every total."""
    ok = set()
    for v in versions:
        have = dict(zip(v['names'], v['lengths']))
        ks = {have[n] - t + 1 for n, t in totals.items() if n in have}
        if len(ks) == 1 and all(n in have for n in totals) and 11 <= next(iter(ks)) <= 63:
            ok.add(v['id'])
    if ok != all_ids:
        ev.add('header', ok)
    return {'versions': sorted(ok), 'scaffolds': len(totals)}


def table_side(path, versions):
    """A side for an arbitrary table whose rows name contigs, with an exact length column if any."""
    from .formats import sniff_table, side
    all_names = set()
    for v in versions:
        all_names.update(v['names'])
    found = sniff_table(path, all_names)
    if not found:
        return None
    lengths = {}
    for col in found['numeric_columns']:
        for v in versions:
            have = dict(zip(v['names'], v['lengths']))
            if col and all(have.get(n) == x for n, x in col.items()):
                lengths = col; break
        if lengths:
            break
    return side(found['names'], lengths)


# ---------------------------------------------------------------- alignments

def alignment_evidence(path, kind, header, versions, graph, ev, seqs, all_ids) -> dict:
    out = {}
    names, lengths = header.get('names', []), header.get('lengths', [])
    coords = coordinate_versions(names, lengths, versions)
    if names and coords != all_ids:
        ev.add('header', coords)
    out['coordinate_versions'] = sorted(coords)
    m5 = header.get('m5') or {}
    if m5:
        ok = set()
        for v in versions:
            table = dict(zip(v['names'], v.get('md5', [])))
            if all(table.get(n) == d.lower() for n, d in m5.items()):
                ok.add(v['id'])
        if ok != all_ids:
            ev.add('digests', ok)
        out['m5_versions'] = sorted(ok)
    out['label_versions'] = sorted(_label_evidence(' '.join(header.get('programs', [])), versions, ev, all_ids))
    # MD tags restate the reference bases: they are read against every version that has the header's contig
    # names, whatever the lengths say, so a file whose layout fits one listed version is still checked for
    # reads that fit none (a version of equal layout that is not in the project).
    named = {v['id'] for v in versions if names and set(names) <= set(v['names'])}
    if kind == 'bam' and named:
        out['md'] = md_evidence(path, kind, versions, graph, sorted(named), ev, seqs)
    elif len(coords) > 1 and kind == 'cram':
        out['md'] = {'status': 'not_evaluated',
                     'reason': 'CRAM MD tags are regenerated on decoding from the reference the header names'}
    return out


def _same_coordinate(events):
    """f(contig, pos): whether a 1-based position of A keeps its number in B (no net indel before it, not in an indel)."""
    import bisect
    by = defaultdict(list)
    for e in events:
        d = len(e['alt']) - len(e['ref'])
        if d:
            first = e['ref_pos'] + 1 if not e['ref'] else e['ref_pos'] + len(e['ref'])   # first position after it
            inside = (e['ref_pos'], e['ref_pos'] + len(e['ref']) - 1) if e['ref'] else None
            by[e['contig']].append((first, d, inside))
    tables = {}
    for c, rows in by.items():
        rows.sort()
        cum, run = [], 0
        for _, d, _ in rows:
            run += d; cum.append(run)
        tables[c] = ([r[0] for r in rows], cum, [r[2] for r in rows if r[2]])

    def same(contig, pos):
        t = tables.get(contig)
        if t is None:
            return True
        firsts, cum, spans = t
        i = bisect.bisect_right(firsts, pos) - 1
        if i >= 0 and cum[i] != 0:
            return False
        return not any(lo <= pos <= hi for lo, hi in spans)
    return same


MD_WINDOW = 20000     # bases after an indel searched for coordinates whose bases differ between candidates
MD_PER_CHANGE = 50    # at most this many such coordinates per change


def _shared_coordinates(graph, candidates, seqs=None):
    """Coordinates at which the candidates' reference bases differ, with per-candidate checks.

    MD tags give the reference base at a coordinate number, so any coordinate
    whose base differs between candidates is evidence, whether or not an
    indel shifted the numbering there: substituted bases, and the bases after
    an indel, where numbering is shifted; inside a repeat the shifted bases
    often agree, so the search runs on, up to MD_WINDOW, until it finds
    MD_PER_CHANGE differing ones (versions of equal
    length that differ by an indel pair are separated only there). Uses the
    pairwise events of the graph from the first candidate to every other
    (pair (r, c), or (c, r) reversed). Returns (r, {c: same-coordinate
    function}, sites), or (r, None, []) when a pair is missing. Without
    ``seqs`` only substituted bases at unshifted coordinates are returned.
    """
    from .sparsediff import reverse_events
    ref = candidates[0]
    same, events_of, oriented = {}, {}, set()
    for c in candidates[1:]:
        p = next((x for x in graph['pairs'] if (x['a'], x['b']) == (ref, c)), None)
        if p is not None:
            events = p['events']
        else:
            q = next((x for x in graph['pairs'] if (x['a'], x['b']) == (c, ref)), None)
            if q is None:
                return ref, None, []
            p = q
            events = reverse_events(q['events'])
        fr = p.get('frames') or {}           # contigs in frames (turned, merged, split): their events are in frame coordinates
        turned = set(fr) | {b[0] for f_ in fr.values() for b in f_['blocks']} | {f_['contig_b'] for f_ in fr.values()}
        oriented |= turned
        events = [e for e in events if e['contig'] not in turned]   # their positions are in an oriented frame
        f = _same_coordinate(events)
        same[c] = (lambda f_, t_: lambda contig, pos: contig not in t_ and f_(contig, pos))(f, turned)
        events_of[c] = events + [{'contig': n, 'ref_pos': 1, 'ref': '', 'alt': 'N'} for n in sorted(turned)]
    sites = set()
    for c, events in events_of.items():
        for e in events:
            if seqs is None:
                if e['ref'] and len(e['ref']) == len(e['alt']):
                    for j, (x, y) in enumerate(zip(e['ref'], e['alt'])):
                        q_ = e['ref_pos'] + j
                        if x != y and all(f(e['contig'], q_) for f in same.values()):
                            sites.add((e['contig'], q_))
                continue
            start = max(1, e['ref_pos'])
            if len(e['ref']) == len(e['alt']):
                end = start + len(e['ref'])
            else:                                    # numbering is shifted after an indel
                end = start + MD_WINDOW + max(len(e['ref']), len(e['alt']))
            cs = [seqs(v).get(e['contig'], '') for v in candidates]
            end = min([end] + [len(sq) + 1 for sq in cs])
            found = 0
            for lo in range(start, end, 256):
                hi = min(end, lo + 256)
                if all(sq[lo - 1:hi - 1] == cs[0][lo - 1:hi - 1] for sq in cs[1:]):
                    continue
                for q_ in range(lo, hi):
                    if len({sq[q_ - 1] for sq in cs}) > 1:
                        sites.add((e['contig'], q_)); found += 1
                        if found >= MD_PER_CHANGE:
                            break
                if found >= MD_PER_CHANGE:
                    break
    return ref, same, sorted(sites)


def md_evidence(path, kind, versions, graph, candidates, ev, seqs):
    """Reference bases implied by MD tags, at sites where candidate versions differ and over sampled reads.

    Used for BAM when names and lengths do not separate the candidates. MD tags
    restate the reference given to the aligner or to samtools calmd, so they form
    one group. Sites are coordinates whose bases differ between candidates
    (``_shared_coordinates``). Every one of
    up to MD_READS sampled reads is also an item, consistent with the candidates
    whose bases equal all of its implied reference bases: MD is exact, so a file
    aligned to a version that is not listed shows reads that fit none.
    """
    try:
        import pysam
        fh = pysam.AlignmentFile(str(path), 'rb', check_sq=False)
        if not fh.has_index():
            fh.close(); return {'status': 'not_evaluated', 'reason': 'alignment_not_indexed'}
    except ImportError:
        return {'status': 'not_evaluated', 'reason': 'pysam_not_installed'}
    except Exception as exc:
        return {'status': 'not_evaluated', 'reason': f'cannot_open: {exc}'}
    cand = sorted(candidates)
    ref, same, sites = _shared_coordinates(graph, cand, seqs)
    if same is None:
        fh.close()
        return {'status': 'not_evaluated', 'reason': 'versions_not_compared_pairwise'}
    if len(sites) > MAX_MD_SITES:
        sites = sorted(random.Random(1).sample(sites, MAX_MD_SITES))
    candset = set(cand)
    checked = no_md = reads = fitting_none = 0
    with fh:
        for contig, pos in sites:
            base = None
            try:
                for r in fh.fetch(contig, pos - 1, pos):
                    if r.is_secondary or r.is_supplementary or not r.has_tag('MD'):
                        no_md += 1
                        continue
                    for qpos, rpos, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
                        if rpos == pos - 1:
                            base = rb.upper(); break
                    if base:
                        break
            except (ValueError, KeyError):
                continue
            if not base:
                continue
            ok = {v for v in cand if seqs(v).get(contig, '')[pos - 1:pos] == base}
            if ok != candset:
                ev.add('md_bases', ok)
            else:
                ev.observe('md_bases')
            checked += 1
    try:
        with pysam.AlignmentFile(str(path), 'rb', check_sq=False) as f2:
            # reads sampled at evenly spaced places over every contig, so the whole reference is tested for fit
            spans = [(c, n) for c, n in zip(f2.references, f2.lengths) if n]
            total = sum(n for _, n in spans) or 1
            places = []
            for c, n in spans:
                k = max(1, round(MD_WINDOWS * n / total))
                places += [(c, int(n * (i + 0.5) / k)) for i in range(k)]
            random.Random(1).shuffle(places)      # any prefix of the visits is spread over the whole reference
            bases = 0; seen = set()
            for contig, pos in places:
                if reads >= MD_READS or bases >= MD_BASES:
                    break
                taken = 0
                for r in f2.fetch(contig, pos, pos + 1):
                    if taken >= MD_READS_PER_PLACE:
                        break
                    if r.is_unmapped or r.is_secondary or r.is_supplementary or not r.has_tag('MD'):
                        continue
                    key = (r.query_name, r.is_read1, r.reference_start)
                    if key in seen:
                        continue
                    seen.add(key)
                    try:
                        pairs = [(rp, rb.upper()) for _, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True)]
                    except (ValueError, KeyError):
                        continue
                    if not pairs:
                        continue
                    ok = set()
                    for v in cand:                       # MD restates bases by coordinate number: exact in any version
                        sq = seqs(v).get(contig, '')
                        if all(rp < len(sq) and sq[rp] == b for rp, b in pairs):
                            ok.add(v)
                    fitting_none += not ok
                    ev.add('md_bases', ok, MD_READ_ERROR)
                    reads += 1; taken += 1; bases += len(pairs)
    except (ValueError, OSError):
        pass
    return {'status': 'evaluated' if checked or reads else 'not_evaluated', 'sites_checked': checked,
            'reads_checked': reads, 'reads_fitting_no_version': fitting_none,
            'reason': None if checked or reads else ('no_md_tags' if no_md else 'no_reads_at_sites')}


# ---------------------------------------------------------------- variants

def vcf_evidence(path, header, versions, ev, seqs, all_ids, *, max_records=2000, graph=None, max_sited=5000):
    """Contig header, ##reference label and REF alleles: every record at a site where versions differ, plus a sample.

    A record whose REF covers a changed site between two versions tells them apart; elsewhere REF alleles agree
    across versions unless an indel shifted the numbering. The whole file is streamed: records overlapping a
    change of any pair (up to ``max_sited``) are all checked, and a reservoir sample of ``max_records`` of the
    others.
    """
    from .formats import side
    names, lengths = header.get('names', []), header.get('lengths', [])
    out = side_evidence(side(names, {n: l for n, l in zip(names, lengths) if l}), versions, ev, all_ids)
    out['label_versions'] = sorted(_label_evidence(header.get('reference_header') or '', versions, ev, all_ids))
    sited_index = {}
    if graph is not None:
        merged = defaultdict(list)
        for v in versions:
            for c, idx in _events_by_contig(graph, v['id']).items():
                merged[c].extend(idx.starts)
        sited_index = {c: _Spans(sorted(set(x))) for c, x in merged.items()}
    rng = random.Random(1)
    sited, sample, seen = [], [], 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t', 5)
            if len(f) < 4:
                continue
            try:
                rec = (f[0], int(f[1]), f[3].upper())
            except ValueError:
                continue
            idx = sited_index.get(rec[0])
            if idx is not None and len(sited) < max_sited and idx.overlapping(rec[1], rec[1] + max(1, len(rec[2]))):
                sited.append(rec); continue
            seen += 1
            if len(sample) < max_records:
                sample.append(rec)
            else:
                j = rng.randrange(seen)
                if j < max_records:
                    sample[j] = rec
    records = sited + sample
    out['records_at_change_sites'] = len(sited)
    checked = 0; consistent = defaultdict(int); none = 0
    for contig, pos, ref in records:
        if not ref or ref == '.' or any(c not in 'ACGTN' for c in ref):
            continue
        ok = set()
        for v in versions:
            s = seqs(v['id']).get(contig)
            if s is not None and _ref_matches(ref, s[pos - 1:pos - 1 + len(ref)]):
                ok.add(v['id'])
        if ok != all_ids:
            ev.add('ref_alleles', ok)
            for v in ok:
                consistent[v] += 1
            none += not ok
        else:
            ev.observe('ref_alleles')
        checked += 1
    out.update(records_checked=checked, consistent=dict(consistent), consistent_with_no_version=none)
    return out


# ---------------------------------------------------------------- annotation

def _cds_groups(records):
    """The CDS segments of each coding sequence: those sharing a protein or transcript identifier, else those of
    one parent transcript; a segment's own ID is the key only without a parent, since AUGUSTUS and BRAKER write a
    distinct ID on the CDS of every exon (g1.t1.CDS1, g1.t1.CDS2). A segment with several parents (an exon shared
    by isoforms) belongs to each."""
    groups = defaultdict(list)
    for r in records:
        if r['type'] != 'CDS':
            continue
        a = r['attributes']
        key = a.get('protein_id') or a.get('transcript_id')
        for k in [key] if key else (list(r['parents']) or [a.get('ID') or ('line', r['line'])]):
            groups[k].append(r)
    return groups


def _cds_seq(segments, seq, phase=None):
    strand = segments[0]['strand']
    ordered = sorted(segments, key=lambda r: r['start'], reverse=(strand == '-'))
    parts = []
    for r in ordered:
        if r['end'] > len(seq) or r['start'] < 1:
            return None
        frag = seq[r['start'] - 1:r['end']]
        parts.append(frag if strand == '+' else frag.translate(_TRANS)[::-1])
    nt = ''.join(parts)
    if phase is None:
        phase = int(ordered[0]['phase']) if ordered[0]['phase'] in ('0', '1', '2') else 0
    return nt[phase:]


class _Spans:
    """Sorted (start, end) spans with an overlap query."""

    def __init__(self, items):
        self.starts = sorted(items)
        self.maxend = []
        m = 0
        for s, e in self.starts:
            m = max(m, e)
            self.maxend.append(m)

    def overlapping(self, start, end):
        import bisect
        i = bisect.bisect_right(self.starts, (end, float('inf')))
        out = []
        for j in range(i - 1, -1, -1):
            if self.maxend[j] < start:
                break
            if self.starts[j][1] >= start:
                out.append(self.starts[j])
        return out


def _events_by_contig(graph, version_id):
    """Event spans in the coordinates of ``version_id`` from every pair, as an overlap index.

    Events in a frame of the first version (a turned, merged or split contig)
    are mapped back to its contigs, a span across a join of blocks in pieces.
    """
    from .segments import Frames
    spans = defaultdict(list)
    for p in graph['pairs']:
        if p['a'] == version_id:
            fr = Frames(p.get('frames'))
            for e in p['events']:
                x, y = e['ref_pos'], e['ref_pos'] + max(len(e['ref']), 1)
                if e['contig'] not in fr.by_f:
                    spans[e['contig']].append((x, y)); continue
                for c, u, v in fr.pieces(e['contig'], max(1, x), max(x, y - 1)):
                    spans[c].append((u, v + 1))
        elif p['b'] == version_id:
            for e in p['events']:
                spans[e.get('contig_b', e['contig'])].append((e['alt_pos'], e['alt_pos'] + max(len(e['alt']), 1)))
    return {c: _Spans(sorted(set(v))) for c, v in spans.items()}


def _overlaps(spans, contig, start, end):
    idx = spans.get(contig)
    return bool(idx and idx.overlapping(start, end))


def _sequence_region(path):
    regions = {}
    try:
        with _open(path) as fh:
            for line in fh:
                if line.startswith('##sequence-region'):
                    p = line.split()
                    if len(p) >= 4:
                        regions[p[1]] = (int(p[2]), int(p[3]))
                elif not line.startswith('#'):
                    break
    except (OSError, ValueError):
        pass
    return regions


def transferred_annotation(records) -> bool:
    """True for gene models carried over by Liftoff or LiftOn, and for protein-to-genome alignments (miniprot,
    spaln, exonerate: a ``Target=`` attribute); both keep broken frames by design."""
    for r in records[:20000]:
        src = r.get('source', '') or ''
        if 'liftoff' in src.lower() or 'lifton' in src.lower():
            return True
        if any(k in r['attributes'] for k in LIFT_ATTRIBUTES) or 'Target' in r['attributes']:
            return True
    return False


def gff_evidence(path, versions, graph, ev, seqs, all_ids, *, records=None):
    """Coordinate system, plus reading-frame integrity of CDS at event sites as a weak plausibility group."""
    if not versions:
        return {'coordinate_versions': [], 'reason': 'no_candidate_versions',
                'cds_frame': 'not_used: no candidate assembly versions'}
    records = parse_gff(path) if records is None else records
    seqids = {r['seqid'] for r in records}
    regions = _sequence_region(path)
    circular = {r['seqid'] for r in records if str(r['attributes'].get('Is_circular', '')).lower() == 'true'}
    # sequence-region lines give whole lengths when every one starts at 1; a file with one that starts elsewhere
    # writes the span of its features there (TriTrypDB), so each is then only a lower bound on the length
    exact = bool(regions) and all(start == 1 for start, _ in regions.values())
    coords = set()
    for v in versions:
        have = dict(zip(v['names'], v['lengths']))
        if not seqids <= set(have):
            continue
        if any((have.get(n) != end) if exact else (have.get(n, 0) < end) for n, (start, end) in regions.items()):
            continue
        if all(r['end'] <= have[r['seqid']] * (2 if r['seqid'] in circular else 1) for r in records):
            coords.add(v['id'])
    if coords != all_ids:
        ev.add('header' if exact else 'coordinates', coords)
    out = {'coordinate_versions': sorted(coords)}
    if transferred_annotation(records):
        out['cds_frame'] = 'not_used: transferred gene models and protein alignments keep broken frames by design'
        return out
    groups = _cds_groups(records)
    spans = {v['id']: _events_by_contig(graph, v['id']) for v in versions}
    code = _genetic_code(groups, seqs(versions[0]['id']))

    def intact(segs):
        contig = segs[0]['seqid']
        table = segs[0]['attributes'].get('transl_table') or code
        ok = set()
        for v in versions:
            s = seqs(v['id']).get(contig)
            r = False if s is None else _open_frame(segs, s, table)
            if r is None:
                return None                          # an ambiguous base under a version: no observation
            if r:
                ok.add(v['id'])
        return ok

    checked = 0; clean = defaultdict(int); elsewhere = []
    for key, segs in groups.items():
        contig = segs[0]['seqid']; strand = segs[0]['strand']
        if strand not in ('+', '-') or len({r['seqid'] for r in segs}) != 1:
            continue
        start, end = min(r['start'] for r in segs), max(r['end'] for r in segs)
        if not any(_overlaps(spans[v['id']], contig, start, end) for v in versions):
            a = segs[0]['attributes']
            if str(a.get('partial', '00')) in ('00', '') and not any(k in a for k in ('pseudo', 'pseudogene')) \
                    and start > 3:
                elsewhere.append(segs)
            continue
        if checked >= MAX_PROTEIN_CHECKS:
            continue
        ok = intact(segs)
        if ok is None:
            continue
        if ok and ok != all_ids:
            ev.add('cds_frame', ok)
            for v in ok:
                clean[v] += 1
        checked += 1
    # Complete gene models away from changed sites must stay intact under the version they were predicted on; a
    # sample tests that fit (and shifted numbering after an indel in another version).
    # The fit is judged against every model checked (cds_fit): correct annotations carry a few broken models of
    # their own (FRAME_FIT_ERROR), so only a share of broken models above that says the file fits no version.
    broken = shifted = fit = 0
    step = max(1, len(elsewhere) // MAX_FIT_CHECKS)
    for segs in elsewhere[::step][:MAX_FIT_CHECKS]:
        if any(r['end'] > len(seqs(v['id']).get(r['seqid'], '')) - 3 for v in versions for r in segs):
            continue                                 # at a contig end: often truncated
        ok = intact(segs)
        if ok is None:
            continue
        if not ok:
            ev.add('cds_fit', ok)
            broken += 1
            continue
        ev.observe('cds_fit')
        fit += 1
        if ok != all_ids:
            ev.add('cds_frame', ok)
            shifted += 1
    out.update(cds_at_event_sites_checked=checked, cds_in_frame=dict(clean), genetic_code=int(code),
               elsewhere_checked=broken + fit, elsewhere_broken_under_every_version=broken,
               elsewhere_intact_under_some=shifted)
    return out


GENETIC_CODES = (1, 4, 6)


def _open_frame(segs, seq, table):
    """Whether a CDS reads as one open frame under ``table``: from its phase, or from its first base when the
    phase column holds the frame of the segment on the contig (RAST writes start mod 3). A stop codon split by an
    intron does not break it (AUGUSTUS and BRAKER write such models; a difference between versions that shifts the
    frame puts stops inside exons). None when the model tests nothing about the sequence: an ambiguous base (a
    hard-masked repeat), or coordinates that are no whole number of codons under its phase (models kept with a
    frameshift, as PASA-based and JGI catalogues keep them), which is the same under every version."""
    declared, whole = _cds_seq(segs, seq), _cds_seq(segs, seq, 0)
    if declared is None:
        return False
    if any(c not in 'ACGT' for c in whole):
        return None
    for phase, nt in ((None, declared), (0, whole)):
        if len(nt) % 3:
            continue
        try:
            prot = _translate(nt, table=int(table))
        except (ValueError, KeyError):
            continue
        junctions = _junctions(segs, phase)
        if prot and all(any(3 * i < b < 3 * i + 3 for b in junctions) for i, a in enumerate(prot) if a == '*'):
            return True
    return None if len(declared) % 3 else False


def _junctions(segs, phase):
    """Offsets in the phase-trimmed CDS at which a new segment begins."""
    strand = segs[0]['strand']
    ordered = sorted(segs, key=lambda r: r['start'], reverse=(strand == '-'))
    if phase is None:
        phase = int(ordered[0]['phase']) if ordered[0]['phase'] in ('0', '1', '2') else 0
    out, acc = [], -phase
    for r in ordered[:-1]:
        acc += r['end'] - r['start'] + 1
        out.append(acc)
    return out


def _genetic_code(groups, seqs) -> int:
    """The genetic code the gene models of a file read under: the standard one unless code 4 (mycoplasmas,
    mitochondria) or 6 (ciliates) opens most sampled models and at least twice as many."""
    sample = [g for g in groups.values() if g[0]['strand'] in ('+', '-') and len({r['seqid'] for r in g}) == 1
              and g[0]['seqid'] in seqs and 'transl_table' not in g[0]['attributes']]
    sample = sample[::max(1, len(sample) // FRAME_SAMPLE)][:FRAME_SAMPLE]
    if not sample:
        return 1
    n = {t: sum(bool(_open_frame(g, seqs[g[0]['seqid']], t)) for g in sample) for t in GENETIC_CODES}
    best = max(GENETIC_CODES, key=lambda t: n[t])
    return best if n[best] >= 2 * n[1] and n[best] > len(sample) / 2 else 1


START_CODONS = ('ATG', 'GTG', 'TTG', 'CTG')


def _header_ids(header):
    """Identifiers a sequence header gives: its first word, and an ``ID=`` field when the header carries one
    (Prodigal writes ``>contig_1_1 # 2 # 1234 # 1 # ID=1_1;...``, whose ID is the one in its GFF)."""
    out = [header.split()[0]]
    m = re.search(r'(?:^|[\s;#])ID=([^;\s]+)', header)
    if m and m.group(1) != out[0]:
        out.append(m.group(1))
    return out


PRODIGAL_HEADER = re.compile(r'^(\S+)\s+#\s*(\d+)\s*#\s*(\d+)\s*#\s*(-?1)\s*#')


def header_records(path, *, min_share=0.9):
    """CDS records from Prodigal-style protein or gene headers (``>contig_7 # start # end # strand # ...``).

    Prodigal and Pyrodigal write the coordinates of each gene in its header, so
    such a file carries its own coordinate system and needs no GFF: linking by
    identifier would be ambiguous, because every run numbers its genes 1_1, 1_2,
    ... alike. None unless at least ``min_share`` of the headers parse.
    """
    recs, n = [], 0
    for i, (name, _) in enumerate(_proteins(path)):
        n += 1
        m = PRODIGAL_HEADER.match(name)
        if not m:
            continue
        gid, start, end, strand = m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)
        if '_' not in gid:
            continue
        part = re.search(r'partial=(\d\d)', name)
        recs.append({'seqid': gid.rsplit('_', 1)[0], 'type': 'CDS', 'start': start, 'end': end,
                     'strand': '+' if strand == '1' else '-', 'phase': '0',
                     'attributes': {'ID': gid, **({'partial': part.group(1)} if part else {})},
                     'parents': [], 'line': i + 1, 'source': 'header'})
    return recs if n and len(recs) >= min_share * n else None


def _transitions(graph, src, versions):
    """For each version v, a Lifter that moves src coordinates exactly into v (None for src itself)."""
    from .lift import transition, Lifter
    out = {}
    for v in versions:
        vid = v['id']
        if vid == src:
            out[vid] = None; continue
        p = next((x for x in graph['pairs'] if {x['a'], x['b']} == {src, vid}), None)
        if p is None:
            continue
        events, names, pre, post = transition(p, src, vid)
        out[vid] = Lifter(events, names, p['unmatched_a'] if p['a'] == src else p['unmatched_b'],
                          [u for u in p.get('unresolved', []) if p['a'] == src], pre=pre, post=post)
    return out


def _lift_segments(segs, lifter):
    """CDS segments moved into another version, as records, or None when one cannot be placed."""
    if lifter is None:
        return segs
    out = []
    for r in segs:
        sp = lifter.span(r['seqid'], r['start'], r['end'])
        if sp is None:
            return None
        strand = r['strand'] if not sp['flip'] else {'+': '-', '-': '+'}.get(r['strand'], r['strand'])
        out.append(dict(r, seqid=sp['contig'], start=sp['start'], end=sp['end'], strand=strand))
    if len({(r['seqid'], r['strand']) for r in out}) > 1:     # segments split by a join or break of contigs
        return None
    return out


def protein_evidence(path, gff_path, versions, graph, ev, seqs, all_ids, *, mode='protein', observed=None,
                     records=None, intrinsic=False, numbering_only=False):
    """Sequences of a protein, CDS or protein-MD5 file against the genes that encode them in every version.

    mode 'protein': a protein FASTA against translations; 'md5': protein MD5s (InterProScan) against
    MD5s of translations, with and without an initiator methionine for alternative start codons;
    'cds': a CDS/transcript FASTA against the spliced CDS sequence.

    The gene models (from the file's own headers, or from the GFF whose models reproduce the sequences)
    give coordinates in one version, the one under which most of the sequences are reproduced as given
    (``frame``). Each gene is then moved exactly into every other version through the diff, so a sequence
    is compared with what each version itself encodes there: the evidence is about content, not about the
    numbering of the gene models. Genes that a change touches in some version tell versions apart; a sample
    of the other genes tests the fit (in every version they encode the same sequence, so a sequence that
    differs from it fits no listed version). When the coordinates are the file's own (Prodigal headers),
    the share of genes each version reproduces as numbered is also coordinate evidence.
    """
    import hashlib
    if observed is None:
        observed = {}
        for name, seq in (_proteins(path) if mode == 'protein' else _contigs(path)):
            seq = _without_terminal_stop(seq) if mode == 'protein' else seq.upper()
            for x in _header_ids(name):
                observed.setdefault(x, seq)
    groups = _cds_groups(parse_gff(gff_path) if records is None else records)

    def encoded(v, segs, target):
        s = seqs(v).get(segs[0]['seqid'])
        if s is None:
            return False
        nt = _cds_seq(segs, s)
        if nt is None:
            return False
        if mode == 'cds':                          # with or without the stop codon on either side
            return nt == target or (len(target) == len(nt) + 3 and target.startswith(nt)) \
                or (len(nt) == len(target) + 3 and nt.startswith(target))
        if any(c not in 'ACGT' for c in nt):
            return None                            # an ambiguous base: the gene is no observation
        # a model whose length is not a multiple of three (a frameshift carried onto a draft by Liftoff) is
        # translated to its last complete codon, as gffread and Prodigal write such proteins
        nt = nt[:len(nt) - len(nt) % 3]
        if not nt:
            return False
        try:
            prot = _translate(nt)
        except ValueError:
            return False
        if mode == 'md5':
            prot = _without_terminal_stop(prot)
            variants = {prot} | ({'M' + prot[1:]} if nt[:3] in START_CODONS and prot else set())
            return any(hashlib.md5(x.encode()).hexdigest() == target for x in variants)
        return _same_protein(prot, target, nt)

    linked_genes = []
    for key, segs in groups.items():
        pid = segs[0]['attributes'].get('protein_id') or segs[0]['attributes'].get('ID')
        target = next((observed[x] for x in [pid] + list(segs[0]['parents']) if x in observed), None)
        if target is not None and segs[0]['strand'] in ('+', '-') and len({r['seqid'] for r in segs}) == 1:
            linked_genes.append((segs, target))
    out = {'proteins_linked': len(linked_genes), 'proteins_at_event_sites_checked': 0, 'exact_matches': {},
           'fit_some_version': 0}
    if not linked_genes:
        return out
    # 1. the version in whose numbering the gene models are written
    step = max(1, len(linked_genes) // FRAME_SAMPLE)
    sample = linked_genes[::step][:FRAME_SAMPLE]
    as_given = {v['id']: [bool(encoded(v['id'], segs, t)) for segs, t in sample] for v in versions}
    share = {v: sum(x) / len(sample) for v, x in as_given.items()}
    # versions that differ at a few places tie on the sample; the genes at those places decide, so a tie is broken on
    # every gene (a file read in the numbering of another version would have its genes there fit no version)
    top = max(share.values())
    tied = [v['id'] for v in versions if share[v['id']] == top]
    if len(tied) > 1:
        every = linked_genes[::max(1, len(linked_genes) // MAX_FIT_CHECKS)][:MAX_FIT_CHECKS]
        full = {v: sum(bool(encoded(v, segs, t)) for segs, t in every) for v in tied}
        frame = max(tied, key=lambda v: (full[v], -tied.index(v)))
    else:
        frame = tied[0]
    out['numbering_fit'] = {v: round(x, 4) for v, x in share.items()}
    out['frame'] = frame
    if numbering_only:
        return out
    if intrinsic:
        for i in range(len(sample)):
            ok = {v for v in as_given if as_given[v][i]}
            if ok != all_ids and ok:
                ev.add('coordinates', ok)
    # 2. content: each gene moved into every version
    spans = _events_by_contig(graph, frame)
    lifters = _transitions(graph, frame, versions)
    checked = agree = 0; matched = defaultdict(int); elsewhere = []
    for segs, target in linked_genes:
        contig = segs[0]['seqid']
        start, end = min(r['start'] for r in segs), max(r['end'] for r in segs)
        if not _overlaps(spans, contig, start, end):
            elsewhere.append((segs, target)); continue
        if checked >= MAX_PROTEIN_CHECKS:
            continue
        ok = set(); unknown = False
        for v in versions:
            if v['id'] not in lifters:
                continue
            moved = _lift_segments(segs, lifters[v['id']])
            r = encoded(v['id'], moved, target) if moved is not None else False
            if r is None:
                unknown = True
                break
            if r:
                ok.add(v['id'])
        if unknown:
            continue
        if ok != all_ids:
            ev.add('proteins', ok)
            for v in ok:
                matched[v] += 1
        else:
            ev.observe('proteins')
        checked += 1
        agree += bool(ok)
    # 3. fit away from changed sites: every version encodes the same sequence there
    fit_none = 0
    # a gene cut by a contig end is predicted from a truncated sequence (no start or no stop): not a fit test
    elsewhere = [(segs, t) for segs, t in elsewhere if str(segs[0]['attributes'].get('partial', '00')) in ('00', '')]
    step = max(1, len(elsewhere) // MAX_FIT_CHECKS)
    tested = elsewhere[::step][:MAX_FIT_CHECKS]
    evaluated = 0
    for segs, target in tested:
        r = encoded(frame, segs, target)
        if r is None:
            continue
        evaluated += 1
        if not r:
            ev.add('proteins', set())
            fit_none += 1
        else:
            ev.observe('proteins')
    out.update(proteins_at_event_sites_checked=checked, exact_matches=dict(matched), fit_some_version=agree,
               elsewhere_checked=evaluated, elsewhere_fit_no_version=fit_none)
    return out


def _same_protein(prot, target, nt):
    """A translation under code 11 against the sequence in the file: an initiator codon reads as M, and a TGA read
    as W (codes 4 and 25) or U (selenocysteine) is accepted."""
    if prot and target.startswith('M') and nt[:3] in START_CODONS:
        prot = 'M' + prot[1:]
    if prot == target:
        return True
    if len(prot) != len(target):
        return False
    for i, (x, y) in enumerate(zip(prot, target)):
        if x != y and not (x == '*' and y in 'WU' and nt[3 * i:3 * i + 3] == 'TGA'):
            return False
    return True


def _n50(lengths):
    ls = sorted(lengths, reverse=True); total = sum(ls); c = 0
    for x in ls:
        c += x
        if c * 2 >= total:
            return x
    return None


def metric_evidence(desc, versions, ev, all_ids):
    """Statistics of one report form one group: they derive from the same contigs."""
    out = {}
    for field, key in (('contigs', 'n_sequences'), ('total_bp', 'total_length')):
        if desc.get(field) is not None:
            ok = {v['id'] for v in versions if v[key] == desc[field]}
            if ok != all_ids:
                ev.add('metrics', ok)
            out[field] = sorted(ok)
    if desc.get('n50') is not None:
        ok = {v['id'] for v in versions if _n50(v['lengths']) == desc['n50']}
        if ok != all_ids:
            ev.add('metrics', ok)
        out['n50'] = sorted(ok)
    return out


# ---------------------------------------------------------------- driver

def attribute_all(scan_result, graph, *, log=None) -> list:
    versions = graph['full_versions']
    all_ids = {v['id'] for v in versions}
    seqs = _version_seqs(versions)
    gffs = [a for a in scan_result['artefacts'] if a['kind'] == 'gff']
    parsed = {}

    def gff_records(path):
        if path not in parsed:
            try:
                parsed[path] = parse_gff(path)
            except (ValueError, OSError, UnicodeError) as exc:
                parsed[path] = exc
        return parsed[path]

    def linked_gff(path, mode, observed=None):
        """Gene models for these sequences: of the GFFs whose identifiers link them, the one whose CDS reproduce
        most of them as numbered under some version (at least LINK_MIN_FIT). Gene identifiers repeat across
        runs of one predictor (Prodigal numbers 1_1, 1_2, ... in every run), so the identifiers alone do not
        tell which run made the file; and the GFF only supplies gene structure, since every gene is then
        moved into each version before the comparison."""
        best = None
        for g in gffs:
            recs = gff_records(g['path'])
            if isinstance(recs, Exception):
                continue
            try:
                r = protein_evidence(path, g['path'], versions, graph, Evidence(versions), seqs, all_ids,
                                     mode=mode, observed=observed, records=recs, numbering_only=True)
            except (ValueError, OSError):
                continue
            if not r['proteins_linked']:
                continue
            fit = max(r.get('numbering_fit', {}).values() or [0.0])
            key = (fit, r['proteins_linked'])
            if best is None or key > best[2]:
                best = (g, r, key)
        if best is None:
            return None
        if best[2][0] < LINK_MIN_FIT:
            return 'no_fit'
        return best

    def link(detail_key, path, mode, ev, detail, observed=None):
        if mode in ('protein', 'cds') and observed is None:
            recs = header_records(path)
            if recs:
                detail[detail_key] = protein_evidence(path, None, versions, graph, ev, seqs, all_ids, mode=mode,
                                                      records=recs, intrinsic=True)
                detail[detail_key]['coordinates'] = 'from_headers'
                return
        best = linked_gff(path, mode, observed)
        if best == 'no_fit':
            detail[detail_key] = {'reason': 'no_gff_reproduces_these_sequences'}
        elif best:
            detail[detail_key] = protein_evidence(path, best[0]['path'], versions, graph, ev, seqs, all_ids,
                                                  mode=mode, observed=observed, records=gff_records(best[0]['path']))
            detail[detail_key]['gff'] = best[0]['relpath']
        else:
            detail[detail_key] = {'reason': 'no_gff_links_these_sequences'}

    out = []
    for a in scan_result['artefacts']:
        kind = a['kind']
        path = Path(a['path'])
        if kind == 'other' and path.name.lower().endswith(TABLE_SUFFIXES) and (a.get('size') or 0) < (200 << 20):
            try:
                s = table_side(path, versions)
            except (OSError, ValueError, UnicodeError):
                s = None
            if s:
                a['kind'] = kind = 'contig_table'; a['stage'] = 'contig_tables'; a['sides'] = [s]
        if kind in ('assembly', 'other', 'checksums', 'hts_index', 'other_index', 'msa') or a.get('stage') in (
                'workflow', 'environment', 'metadata', 'run_metadata', 'read_qc'):
            continue
        if not versions:
            summary = Evidence(versions).summary()
            if kind in NOT_VERSION_BOUND:
                summary['status'] = 'not_version_bound'
                summary.pop('reason')
                detail = {'note': 'raw reads are not derived from an assembly version'}
            else:
                detail = {'reason': 'no_candidate_versions'}
            rec = {'relpath': a['relpath'], 'kind': kind, 'attribution': summary,
                   'detail': detail}
            out.append(rec)
            if log:
                log(rec)
            continue
        sides = a.get('sides') or []
        if kind == 'paf' and len(sides) > 1:   # a read-to-assembly PAF: the query side is reads, not a version
            names = {n for v in versions for n in v['names']}
            sides = [s for s in sides if s.get('side') != 'query' or set(s.get('names', [])) & names]
        if len(sides) > 1:                     # files joining two versions or several assemblies: every side
            for s in sides:
                ev = Evidence(versions)
                detail = side_evidence(s, versions, ev, all_ids)
                if s.get('metrics'):
                    detail['metrics'] = metric_evidence(s['metrics'], versions, ev, all_ids)
                if s.get('report_label'):
                    detail['label_versions'] = sorted(_label_evidence(s['report_label'], versions, ev, all_ids, stems=True))
                rec = {'relpath': f'{a["relpath"]}#{s["side"]}', 'kind': f'{kind}:{s["side"]}',
                       'attribution': ev.summary(), 'detail': detail, 'file': a['relpath']}
                out.append(rec)
                if log:
                    log(rec)
            continue
        ev = Evidence(versions)
        detail = {}
        try:
            if sides:
                detail.update(side_evidence(sides[0], versions, ev, all_ids))
            label = (sides[0].get('report_label') if sides else None) or a.get('report_label')
            if label:
                detail['label_versions'] = sorted(_label_evidence(label, versions, ev, all_ids, stems=True))
            if a.get('metrics') and kind in ('repeatmasker_tbl', 'quast', 'busco', 'merqury'):
                detail['metrics'] = metric_evidence(a['metrics'], versions, ev, all_ids)
            if kind == 'merqury' and a.get('kmer_totals'):
                detail['kmer_totals'] = kmer_total_evidence(a['kmer_totals'], versions, ev, all_ids)
            if kind == 'interproscan':
                link('interproscan', path, 'md5', ev, detail, observed=a.get('proteins', {}).get('md5', {}))
            elif kind == 'cds_fasta':
                link('cds', path, 'cds', ev, detail)
            elif kind == 'protein':
                link('protein', path, 'protein', ev, detail)
            elif kind == 'assembly_subset':
                have = {v['id']: set(v['sequence_digests']) for v in versions}
                own = a.get('sequence_digests') or []
                for d in own:
                    ev.add('sequences', {v for v, ds in have.items() if d in ds})
                detail['sequences'] = {'n': len(own), 'contained_in': sorted(v for v, ds in have.items() if set(own) <= ds)}
            elif kind in NOT_VERSION_BOUND:
                detail['note'] = 'raw reads are not derived from an assembly version'
            elif kind in ('bam', 'cram', 'sam'):
                detail.update(alignment_evidence(path, kind, a.get('header', {}), versions, graph, ev, seqs, all_ids))
            elif kind == 'vcf':
                detail['vcf'] = vcf_evidence(path, a.get('header', {}), versions, ev, seqs, all_ids, graph=graph)
            elif kind == 'gff':
                recs = gff_records(a['path'])
                if isinstance(recs, Exception):
                    raise recs
                detail['gff'] = gff_evidence(path, versions, graph, ev, seqs, all_ids, records=recs)
            elif kind in ('busco', 'quast') and not a.get('metrics'):
                detail['metrics'] = metric_evidence(a, versions, ev, all_ids)
        except (ValueError, OSError, EOFError, UnicodeError, KeyError) as exc:
            detail['error'] = f'{type(exc).__name__}: {exc}'
        summary = ev.summary()
        if kind in NOT_VERSION_BOUND:
            summary['status'] = 'not_version_bound'
        rec = {'relpath': a['relpath'], 'kind': kind, 'attribution': summary, 'detail': detail}
        out.append(rec)
        if log:
            log(rec)
    return out
