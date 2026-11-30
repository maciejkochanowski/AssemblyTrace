# Methods

## Sequence collection identity

Each nucleotide FASTA is summarised by GA4GH refget sequence collection
(seqcol) digests. A sequence digest is `SQ.` followed by the base64url
encoding of the first 24 bytes of SHA-512 of the uppercase sequence. Level-1
digests are SHA-512/24 of the RFC 8785 canonical JSON arrays of names,
lengths and sequence digests; the level-0 collection digest covers the
inherent attributes `names` and `sequences`. The helper attribute
`sorted_name_length_pairs` digests each name-length pair, sorts the digests
and digests the list; `sorted_sequences` supports order- and name-independent
comparison. Comparisons are reported in the specification's form
(`a_count`, `b_count`, `a_and_b_count`, `a_and_b_same_order`). The digests
and comparisons reproduce the GA4GH compliance vectors, which are part of the
test suite. The per-contig MD5 used by SAM @SQ M5 tags is recorded as well.

## Alignment-free differences

For a pair of contigs the common prefix and suffix are found by comparing
blocks that shrink from 1 Mb to 16 bytes. Inside the remaining span the walk
finds the next exact 40-mer of B that occurs in A (substring search within
512 bp, then a dictionary of the 40-mers of a 128 kb window of A), resolves
the stretch before the anchor with the no-junk `difflib.SequenceMatcher`
recurrence when it is at most 4 kb and as one COMPLEX event otherwise, and
resumes. When NumPy is available, sufficiently large local problems use an
array implementation of the same recurrence and tie order; smaller problems
and installations without NumPy use the standard-library implementation.
This changes execution cost, not the requested opcode semantics. Touching edits with
an empty side are merged into one event, and left alignment never crosses the
previous event, so the order in which events are applied is always defined.
Inside tandem arrays, where the cheapest anchor's 40-mer has another copy
within 32 kb and its exact match is short, the anchor nearby with the longest
exact match is taken if it skips at most 256 bases on its shorter side. When
no anchor exists within the 128 kb window, anchors are probed at distances
doubling from 128 kb; a probe counts only when its 40-mer occurs once in A
and once in B within the probe distance plus 128 kb, and once one is found
the gap to the last failed distance is searched in 32 steps. The stretch up
to the anchor, less the bases it shares with B at its end, becomes one
replacement event marked `stretch`; without any such anchor the rest of the
contig is reported unresolved. Insertions and
deletions are shifted left while the preceding base equals the last base of
the allele. A remainder with no shared anchor before the common suffix is one
replacement event (marked `stretch`) when it is at most half of the two contigs
and at most 16 Mb; otherwise the contig is reported unresolved (two unrelated
sequences). A replaced span whose two sides are reverse complements, after
extending it over up to 64 identical flanking bases (the walk trims bases that
an inverted segment shares with its reverse complement at either end), is
marked `inversion`; the event replaces the same bases as before, so B is still
rebuilt exactly.

The walk can describe a small change inside a tandem array, or a stretch
aligned to another copy of a repeat, as moved units: exact, but editing far
more bases than changed. A cluster of events within 2 kb of each other that
holds an event of 50 bases or more (not a stretch or an inversion), or an
insertion and deletions that nearly cancel within 20 kb, is re-aligned over its
span (at most 20 kb on each side) by banded affine-gap alignment (Gotoh;
mismatch 1, gap open 4, extension 0.1, band 48 around the diagonal shift). The
new events are kept only when they cost less under both unit and affine costs,
rebuild the span exactly, and the alignment matches at least 80% of the span's
bases; an alignment of unrelated sequence matches about 60% and would describe
a replacement as hundreds of small edits, so the span stays one replacement.

Contigs are paired by identical sequence digest, identical name, unique
identical length, and finally by containment (at least 0.5) of 500 regularly
spaced 31-mers in the other contig. A pairing by name, unique length or
elimination is checked by its diff: when the walk finds no anchor to the end of
the contig or changes more than 30% of its bases, the contigs involved are
paired again by k-mer containment (both strands) and rediffed, so contigs whose
names were swapped or reused between versions are compared with their true
partners.

Before the walk each pair is tested for orientation. A colinear pair is
recognised cheaply (an anchor within the first 3 kb of A lies within 20 kb of
B's start, and one near A's end near B's end). Otherwise 24 anchors spread over
A that occur once in A are looked up in B on both strands; the strand with
most unique hits is taken, and the rotation is the offset that most hits share
(circular difference of positions, within 1% of the length), refined by
locating B's first unique anchor in A. A pair with fewer than half the probes
on one strand, or with a forward offset within 20 kb of zero, is left as it is.
An oriented contig (reverse complemented and/or rotated to B's start, as after
a reorientation of a circular replicon to dnaA) is diffed in that frame.

Contigs that no one-to-one pairing explains are placed by frames. The residue
is the unmatched contigs, the pairs whose diff says they are not one sequence,
and well-paired contigs whose gained stretch holds an unplaced contig of A
(anchors spread over the contig occur in the stretch), whose lost stretch holds
an unplaced contig of B, or whose lost stretch another pair gained (a moved
piece). Between the residues of the two versions, 40-mers sampled along A (at
most 200,000, both strands) that occur exactly once among the searched contigs
of both versions (among all contigs of a version up to 200 Mb) are chained
where consecutive anchors keep one diagonal within 5 kb; a chain of at least
four anchors is a block. Chains may not overlap on either side: where two
overlap, the one with more anchors inside the overlap keeps it, so a chain
that spans another (a piece inverted or moved inside a longer block) is cut in
two around it. Each contig of A that holds blocks is divided
between them where their exact matches end, so every base of it belongs to a
block and a base missing from B is a deletion event. Draft assemblers repeat
the bases where two contigs meet (a k-mer at a de Bruijn junction) at the end of
one contig and the start of the next: bases of A that two contigs of B both hold
exactly, 16 or more, belong to both blocks, and where a frame joins two contig
ends of A that repeat the same bases, the copy is written once in the frame
(`shared`), so a feature in such an end is lifted from either contig. A frame is the blocks in
the order they appear in one contig of B, each reverse complemented when it
lies on the other strand; the walk diffs the frame against that contig, and the
frame is kept only when the walk reaches the end. A copy of a repeat never
places a block, since its anchors occur more than once: a repeat that a draft
collapsed into a contig of its own stays unmatched. A rotated or reversed
contig is a frame of one or two blocks of itself. Frames are stored with the
pair (`frames`: the contig of B and the blocks, contig, start, end and strand);
events are in frame coordinates, and every consumer maps through the blocks.

Positions are lifted between versions through the event list by binary search
over cumulative shifts, after mapping into the frame; a span wholly inside an
exact inversion is mirrored onto the other strand, and a span that crosses the
end of a block (the origin of a rotated contig, the join of merged contigs, the
break of a split one) has no single place.

## Lineage

Versions with the same `sorted_sequences` digest form a content class headed
by its earliest member; the other members are its copies. The parent of a
head is taken only from what records it: a release the user declares
(`--latest`, which also can be no other version's source), and lineage edges
the workflow records. A recorded edge is a command or rule that read one
version and wrote another, directly or through files outside the project (a
polisher writing into a work directory whose output is then copied into the
project); a version recorded as made only from reads (an assembler's output
copied in) is a root. Shell scripts are read the way the shell would run them
for the constructs that decide file names: assignments, `$VAR` and `${VAR}`,
integer arithmetic, `basename` and `dirname`, `for` loops over words or over
globs matched to the project's files, both branches of `if`; anything else
leaves its variables unknown rather than guessed. Job logs, command lines kept
in file headers, Snakemake metadata and Nextflow task directories are read as
before.

The sequences are not used to infer a parent. Versions polished side by side
from one draft correct the same errors and end closer to each other than to
the draft, while a version polished from another returns a sizeable part of
its parent's changes to the earlier bases (validation protocol, lineage), so
similarity points to siblings as often as to sources. Each version still gets
its most similar version (`nearest`, for orientation only) and, when its parent
is not recorded, the versions it can have been polished from
(`parent_candidates`): polishers keep the names of their input's contigs and
may drop contigs but never add one, so a version with a contig another lacks
was not made from it; a contig paired only by content, an unresolved contig or
a change of more than 10% of the genome rules a candidate out; and two tools
leave marks in the headers that constrain the source further (Polypolish keeps
the input's contigs, order and headers and appends ` polypolish`; Racon writes
`LN:i RC:i XC:f` tags and keeps the order). No candidate is named as the parent,
even when it is the only one: a source missing from the project can have a
sibling with the same layout. A recorded parent that the layout rules out is
reported for review.

The latest version is the declared one, else the only leaf of a lineage
recorded for every version but its root; otherwise the newest leaf by file
time is taken and the lineage is marked ambiguous. `latest_status` (declared,
recorded, ambiguous) is reported, and staleness of files is a failure only
when the latest version was declared or recorded, a finding for review
otherwise. Change tracks (`curation/`) are written for every recorded step
and, for a version whose source is unknown, against its most similar version
from the earlier file to the later one, as a comparison rather than a claim
about order.

## Provenance evidence

Two kinds of evidence are kept apart. Layout evidence (contig names, exact
lengths, coordinate bounds, QC statistics, intact reading frames, version file
names) fits any version with the same layout, listed or not: polishing rounds
often keep every contig length, and frames stay intact under any version
without a frame-breaking difference. Content evidence reads the reference's
bases: VCF REF alleles, the reference bases MD tags restate, proteins and CDS
against what each version encodes, M5 tags and sequence digests, subsets of an
assembly. An attribution is reported at a confident level (strong or above)
only when content evidence is present; with layout evidence alone the label is
capped at substantial and the record says `basis: layout_only` and the level it
was capped from.

Each observation yields the set S of versions consistent with it and the
error rate e of its item; version v gains log(1 - e) if v is in S and log(e)
otherwise. Observations come in evidence groups that are not independent
within a group (one reference stated many times) but are across groups. The
likelihood of group g is a mixture that bounds what one group can say:

    P_g(file | v) = (1 - d_g) L_g(v) + d_g sum_u pi(u) L_g(u)

where L_g is the product over the group's items and d_g the probability that
the whole group misleads (a header copied from another file, MD tags
recomputed against another reference). Groups multiply. Item error and group
failure (e, d): header names and lengths (0.01, 0.01), per-contig MD5 and
sequence digests (0.001, 0.01), coordinates of features (0.05, 0.05), VCF REF alleles (0.01,
0.01; IUPAC codes reduced to their first base as VCF requires), reference
bases implied by MD tags (0.02, 0.05; 1e-5 per sampled read), proteins
against their CDS translated under each version (1e-5, 0.02), QC statistics
(0.05, 0.10), CDS reading frames at changed sites (0.05, 0.30; not used for
gene models transferred by Liftoff or LiftOn, nor for an annotation that shares
identifiers with a linked file), the fit of CDS reading frames elsewhere
(0.002, 0.01; below) and version file names in command lines and
labels (0.20, 0.30). For C content classes, pi(v) = 1/(C n_c), where n_c is
the number of versions in v's class. This class-uniform prior also weights the
misleading-group mixture, so equivalent copies do not gain extra class weight.
The total version likelihood is L(v) = product_g P_g(file | v). The reported
`best` version and `leading` version are selected by L(v), and the version
Bayes factor is L(v_best)/L(v_runner_up). Equal likelihoods produce an
`undecided` list. The posterior is proportional to pi(v)L(v); its largest
individual entry can differ from the likelihood-selected version when the
priors differ. Posterior odds are not reported as Bayes factors.

The `content_class_attribution` result separately reports the class marginal
likelihood L(c) = sum_{v in c} L(v)/n_c, posterior mass
P(c | file) = sum_{v in c} P(v | file), and the Bayes factor between the two
highest class marginal likelihoods. Thus sequence content can be resolved
while several versions with that content remain indistinguishable. Both
version and class labels use log10 Bayes factor thresholds 2, 1.5, 1 and 0.5
for decisive, very strong, strong and substantial (Jeffreys), with the same
content-evidence caps and incompatibility/conflict checks. These are
model-conditional evidence labels, not empirical error probabilities or
probabilities that the true version is present. HTML and TSV exports keep
version and content-class results distinct.

MD tags restate the reference given to the aligner, so for every BAM file the
versions that have the header's contig names, whatever their lengths, are
compared: the reference base is read, from the first
primary read with an MD tag, at coordinates whose bases differ between the
candidates: every substituted base, and up to 50 coordinates within 20 kb
after each indel, where the numbering is shifted (an MD tag names the base at
a coordinate number, so versions of equal names and lengths that differ by an
insertion and a deletion are separated there). Up to 5000 reads are also
checked exactly: a read is consistent with the candidates whose bases equal
all of its implied reference bases.

VCF files are streamed whole: every record overlapping a change of any pair of
versions (up to 5000) is checked, and a reservoir sample of 2000 of the others.

Proteins, CDS sequences and protein MD5s are compared with what each version
encodes, not with the numbering of a gene model. Gene models come from the
file's own headers when they carry coordinates (Prodigal and Pyrodigal write
`>contig_n # start # end # strand # ID=...`), otherwise from the GFF in the
project whose CDS reproduce at least 80% of the linked sequences as numbered
under some version (gene identifiers repeat across runs of one predictor, so
identifiers alone cannot tell which run made a file). The version under which
most of a sample of 300 genes is reproduced as numbered is the frame of the
models; versions that tie on the sample (they differ at a few places) are told
apart on every gene. Each gene that a change touches in some version is moved exactly into
every other version through the diff and translated there under code 11 (an
initiator GTG, TTG or CTG reads as methionine; a TGA read as W or U is
accepted), and the versions whose translation equals the sequence form the
item. A CDS whose length is not a multiple of three (a model carried onto a
draft through an indel) is translated to its last complete codon, as gffread
and Prodigal write such proteins; a gene with an ambiguous base is no
observation. Up to 20,000 other genes, not cut by a contig end, test the fit: every
version encodes the same sequence there, so a sequence that differs from it
fits no listed version. The errors of MD reads and proteins (1e-5) were set on
the development data: in files made from a listed version, 0 of 1,913,427
reads and 1 of 3,697,504 proteins fit no version, so a few that fit nothing
mean the file was made from a version outside the project.
When the coordinates are the file's own, the share of genes each version
reproduces as numbered is also layout evidence. GFF files contribute their
coordinate system and the integrity of CDS frames at changed sites, plus a fit
sample of up to 20,000 complete models elsewhere (not partial, not pseudogenes,
not at a contig end). `##sequence-region` lines are whole lengths when every
one starts at 1, and lower bounds otherwise (TriTrypDB writes the span of the
features there). The CDS segments of a model are those sharing a protein or
transcript identifier, else those of one parent transcript (AUGUSTUS and
BRAKER give each exon's CDS its own ID). A model reads as an open frame from its
phase, or from its first base when the phase column holds the frame of the
segment on the contig (RAST writes the start modulo 3); a stop codon split by an
intron does not break it (AUGUSTUS and BRAKER write such models, while a
difference between versions that shifts the frame puts stops inside exons);
the genetic code is the standard one unless code 4 or 6 opens most of a sample
of 300 models and at least twice as many, or the CDS carries `transl_table`.
A model over an ambiguous base (a hard-masked repeat), or whose coordinates
are no whole number of codons under its phase (models kept with a frameshift,
as PASA-based and JGI catalogues keep them, the same under every version), is
no observation. The fit is judged against every model checked: correct
annotations carry a few broken models of their own, and in the 20 published
annotations of the census pilot (protocol, 4.9) 2 of 198,474 complete models
read as no open frame on their own assembly, at most 1 in 5,572 in one file;
the item error 0.002 is ten times that rate, so only a share of broken models
well above it makes a file fit no version.

Goodness of fit. Within each group, the number k of items inconsistent with
the group's best version is compared with the binomial tail at the group's
mean item error; k of at least 3 with a tail below 0.001 makes the file
`inconsistent_with_every_version` (a mixture of versions, or a version that
is not in the project). When every strong group fits no version the file
`matches_no_version`. For conflict detection, a group's leading version is
contrasted with its best version from a different content class; renamed
copies cannot hide a cross-class conflict by occupying the first two ranks.
When that group favours another content class than the whole by a log10
Bayes factor of 1 or more the file shows
`conflicting_evidence`. Read sequences never enter: they carry the sample's
alleles, not the reference's.

Without a candidate assembly, reference-bound evidence is not evaluated and
the result is `no_evidence` with reason `no_candidate_versions`; the project
audit reports the missing assembly as a controlled failure. This is distinct
from evidence that contradicts all supplied candidates.

Joint attribution. Files linked by a recorded derivation (a command that
read one and wrote the other) or by shared identifiers (an annotation and
its proteins) are attributed jointly by belief propagation, each link a
factor that keeps the two files on one version except with probability 0.05.
A link whose files lie on different versions with probability above 0.95 is
a break (failure); above 0.5 a possible break (review). A file inherits a
version from linked files only at a posterior of 0.9 or more. Liftover links
(the source of a lift and its output) and files holding several versions are
not linked.

## Lift

`lift` moves GFF3, GTF, BED (including BED12 blocks) and VCF records exactly
through the event list and the frames. A feature with an end in a deleted or
replaced span, or that would cross the end of a block of a frame, is unmapped; a
CDS any of whose segments is unmapped, or whose segments land on different
contigs or strands, is unmapped as a whole. A feature with a change
inside keeps its place (`at_lift=changed_inside`), CDS phases downstream are
recomputed, and the CDS is translated in the target and marked
`at_orf=intact` or `at_orf=broken`. A feature wholly inside an exact inversion
is mirrored onto the other strand (`at_lift=inverted`); on a reversed contig
features change strand, BED12 blocks are reordered, and VCF records keep only
same-length alleles (reverse complemented; an indel's padding base would move).
VCF INFO/END is lifted and the ##reference line rewritten.

## Integrity and completion

`verify` recomputes pinned content and reports each required entry. Malformed
or unreadable content cannot satisfy a pin. `pass` requires complete
verification with no drift; missing digest information yields `partial`, and
missing, changed, damaged or unreadable pinned content yields `fail`. Both
non-pass statuses return exit code 2. Coverage reports required entries,
verified entries and the verified fraction; an empty set has no defined
fraction. New assembly versions are reported separately from existing pins.

Report generation validates all fixed and dynamic destinations against input
paths before writing, including aliases through directories. Coordinate-based
operations require unique contig identifiers. PROV and RO-Crate serialize the
same directed relations independently of version-pair order. After destination
safety checks, `scan-summary.json` first records incomplete execution before
any export is replaced. Its completed form is published after every other
output. An interrupted export retains an incomplete marker, preventing a
previous result from being accepted through legacy fallback. Job completion
is separate from the audit verdict: a correctly completed audit may return
`fail`, while an exception or timeout has no valid completed record.

## Benchmarks

Results are tied to the code commit, input manifest and scoring rules of each
run. A dataset first evaluated without prior development use can support a
held-out claim for that frozen method; later reruns after inspection establish
regression behavior, not a new independent held-out assessment. Files, contigs
and genes from one project share inputs and are not independent projects.
Descriptive file-level proportions retain their actual file denominators;
uncertainty for generalization to new projects must account for project or
simulation-seed clustering. With zero observed errors, a degenerate resampling
interval must not be interpreted as a zero population error rate.

`validation/publication_tables.py` checks unique dataset/unit/case/file keys,
reconciles source count objects and records input SHA-256 digests. Listed,
omitted and mixed-origin files have separate denominators. It reports pooled
file accuracy, unweighted project/seed accuracy and the observed unit range.
Optional 95% percentile intervals resample whole units with a recorded seed
and replicate count. Unscanned and no-evidence files remain in their origin
stratum; units without any listed-origin files have undefined accuracy.
Degenerate empirical bootstrap intervals and intervals based on fewer than
two eligible units are not reported. The complete contract and a reference
command are in `docs/VALIDATION_PROTOCOL.md`, section 7.

`validation/attribution_benchmark.py` scans three versions that differ by
substitutions only, with VCF and BAM files made from each and from a fourth
version that is not in the project, and a VCF concatenated from two versions.
`validation/attribution_real.py` scores projects whose files were made by
BWA-MEM, minimap2, bcftools, Prodigal and QUAST from known versions, one of
them withheld from the project. `validation/diff_compare.py` diffs two
versions with AssemblyTrace, minimap2/paftools and MUMmer dnadiff, applies
each method's changes with `bcftools consensus` and compares the result with
the later version, and compares the normalised records.
`validation/hg002_compare.py` compares diff and lift with the official HG002
Q100 patch VCFs. `validation/synthetic_suite.py` builds 32 hard cases for diff
and lift with an independent truth (dense and clustered polishing errors,
low- and high-GC homopolymers, tandem unit changes, edits in one copy of a
dispersed repeat, 200 kb insertion and 150 kb deletion, a 20 kb inversion, a
60 kb divergent region, edits at contig ends, a filled gap, renamed, swapped,
reordered, duplicated and equal-length contigs, a fragmented draft of hundreds
of contigs, rotated and reversed contigs with and without edits, merged and
split contigs, merged contigs with one reversed, a scaffold split at its gap, a
draft broken at copies of a repeat it collapsed against its closed genome and
the same pair the other way, a small contig placed inside a large one, a 20 kb
piece moved between contigs, a 7 kb piece inverted inside a contig reversed
into a scaffold, 5 kb replaced by unrelated sequence) and checks the rebuild with its own implementation of the
events, their cost against the true edits, and every lifted feature against
the sequence it came from. `validation/draft_lift_compare.py` lifts the
Prodigal genes of a SPAdes assembly onto the closed (Medaka) version of the
same isolate and back with AssemblyTrace, Liftoff and LiftOn, and scores each
placement by whether the target holds the gene's exact sequence there; a gene
the target holds once or several times has a known place, a gene it does not
hold has none. `validation/synthetic_attribution.py` simulates
reads from a truth genome, builds versions as polishing rounds leave them and
makes files with minimap2, bcftools, Pyrodigal (Prodigal-style and
Prokka-style identifiers) and a QUAST-format report, in ten hard cases
(versions of equal length, versions one substitution apart, a withheld version
with a listed version's layout, a renamed copy, a rotated version, plasmids,
alignments without MD tags, sparse VCFs, a VCF mixed from two versions).
