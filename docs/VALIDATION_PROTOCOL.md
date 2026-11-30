# Validation protocol

This protocol records the development and first evaluation of AssemblyTrace,
the estimands used for reporting, and the regression contract for version
1.0.1. It covers differences between versions, file attribution, annotation
lift and recorded lineage. Sections 3, 4 and 6 retain the historical design
and deviations; sections 5 and 7 specify the current reporting and repair
validation contract.

A held-out claim belongs to the exact frozen implementation and the first
uninspected evaluation for the relevant module. Once results have informed
changes, selection or interpretation, later evaluation of those same projects
or simulation seeds is regression or development evaluation. Identical
outputs on replay do not restore independence. Historical results remain
attributed to their original commit, independently of whether a later release
reproduces them.

## 1. How comparable tools are validated

| Practice | Used by | AssemblyTrace |
|---|---|---|
| Reference identification on real files with known origin | RefgenDetector (94 synthetic and 918,404 real files); GATK CheckReferenceCompatibility and seqcol comparison publish no accuracy study | files made by BWA-MEM, minimap2, bcftools, Prodigal and QUAST from every version of real polishing projects (section 4.2) |
| Negative controls: a file from a reference outside the candidate set | not reported by the tools above | one version per project withheld; its files must not be attributed to a listed version |
| Variant extraction between two assemblies checked against an independent truth | dipcall calls from assemblies compared with GIAB calls (Li et al. 2018); MUMmer dnadiff reports counts | the events must rebuild the later version exactly (an objective truth for every pair); comparison with minimap2/paftools and dnadiff; comparison with the official HG002 Q100 patch VCFs |
| Annotation lift measured as features placed and their identity | Liftoff, LiftOn (mapping rate, sequence identity) | exact placement against the official HG002 patches, whole genome, both haplotypes, two transitions; Liftoff and LiftOn on the same input |
| Parameters set on data kept apart from the evaluation | DeepVariant (chromosomes 20 to 22 and HG003 held out), Clair3 (HG003/HG004) | development and held-out data declared below; code frozen before the held-out runs |
| Several species and GC contents | Polypolish (100 genomes), Hall et al. 2024 (14 genomes, GC 30 to 66%), LiftOn (several species) | bacteria of 16 species (GC about 30 to 66%), C. elegans, human diploid |
| Uncertainty matched to the evaluation unit | GA4GH benchmarking (Krusche et al. 2019) motivates explicit benchmarking uncertainty | descriptive file counts, project/seed summaries and optional whole-unit bootstrap intervals; no assumption that files within a project are independent |
| Run time and memory | Liftoff, LiftOn, Merqury | reported for diff, scan and lift |

Sources: RefgenDetector README; GATK CheckReferenceCompatibility source;
Campbell et al. 2025 (seqcol); Li et al. 2018 (dipcall); Marçais et al. 2018
(MUMmer4); Shumate & Salzberg 2021 (Liftoff); Chao et al. 2025 (LiftOn);
DeepVariant training-data documentation; Zheng et al. 2022 (Clair3); Wick &
Holt 2022 (Polypolish); Hall et al. 2024; Krusche et al. 2019.

## 2. Data the tool works with

| Input | Supported | Evaluated on |
|---|---|---|
| Assembly versions | nucleotide FASTA (plain, gzip, BGZF) of one assembly; rearranged pairs through `paf-changes` | bacteria 1.8 to 6.9 Mb, C. elegans 100 Mb, human diploid 6.0 Gb |
| Differences | substitutions, indels, complex replacements, unit changes in tandem arrays, rebuilt stretches beyond 128 kb, rotated and reversed contigs, inversions, contigs merged, split or moved | polishing rounds (Medaka, Polypolish, Pypolca), human release patches, SPAdes drafts against closed genomes (4.7) |
| Files attributed | alignments (SAM/BAM/CRAM), VCF/BCF, GFF3/GTF, protein and CDS FASTA, BED, PAF, AGP, BUSCO, compleasm, QUAST, Merqury, contig tables, subsets of an assembly | files made by BWA-MEM, minimap2, bcftools, Prodigal, QUAST, Liftoff, compleasm; synthetic files |
| Annotations lifted | GFF3, GTF, BED12, VCF | HG002 Liftoff-IsoSeq annotation |

## 3. Development data

Used to design the methods, find failures and set constants. Results on these
data are development or regression evidence and do not constitute a blind
estimate of generalization.

- Bouras et al. 2024: nine ATCC isolates, 81 polishing rounds (diff).
- HG002 Q100 releases v1.0.1, v1.1, v1.2, whole genome (diff, including the
  satellite fixtures); chr20_MATERNAL v1.0.1 to v1.1 (lift); chr20 versions of
  equal names and lengths (attribution against GATK).
- HG002 v0.9 to v1.0: held out under the first freeze, it exposed that a
  stretch beyond the window ended the comparison of its contig; after the
  fix it is development data.
- NanoVarBench projects (six isolates, below): their attribution was scored
  under the first freeze and exposed that Prodigal protein files were not
  linked to their GFF; after the fix their attribution is development data.
- PRJEB51164 projects (four isolates, section 4.2 of the second freeze): their
  attribution was scored under the second freeze and exposed that protein files
  were read against another run's GFF, that GTG starts were translated as
  valine, that a QUAST report of a missing version was confidently assigned by
  its length, and that the validation environment lacked pysam; after the
  fixes their attribution is development data. Their original diff evaluation
  retains its original version-specific status; later reruns are regression
  evidence (4.1).
- The synthetic hard cases (`synthetic_suite.py`, `synthetic_attribution.py`):
  written and first run after the second freeze's held-out runs, they exposed
  that swapped contig names, rotated and reversed contigs and an inversion
  ended the comparison of their contigs; they are development data at seed 1
  and are rerun at scale on new seeds (section 4.4).
- The synthetic attribution benchmark (`attribution_benchmark.py`) and the
  C. elegans UA460 project.

## 4. Historical evaluation cohorts

The following subsections describe cohorts introduced at successive freezes,
starting with commit `d1596a8` (`freeze-3`) where specified. The frozen version,
first use and subsequent changes must be read together with section 6.
Comparisons of events or byte-identical lifted features establish regression
agreement. They cannot establish a new held-out claim for a later freeze.
All reuse of these cohorts for version 1.0.1 is explicitly regression
validation; new generalization claims require previously uninspected projects
or simulation units and an implementation fixed before evaluation.

### 4.1 Diff
- NanoVarBench (Hall et al. 2024; reads PRJNA1087001): Klebsiella pneumoniae
  KPC2, K. variicola AJ292, Mycobacterium tuberculosis AMtb_1, Staphylococcus
  aureus BPH2947, Streptococcus dysgalactiae MMC234, S. pyogenes RDH275. A Flye
  draft from ONT reads, then Medaka, Polypolish and Pypolca (default and
  careful, Illumina 5x and 50x); each draft-to-round pair.
- PRJEB51164 (Sanderson et al. 2024): Escherichia coli CFT073, K. pneumoniae
  MGH78578, Pseudomonas aeruginosa PAO1, S. aureus MRSA252 (ONT R10.4/R10.4.1
  and Illumina MiSeq). The same rounds from a Flye draft of ONT reads at 25x.
- T2T-CHM13 v1.0 to v1.1, whole genome.

- Eight isolates from five studies not used before (freeze 3): Klebsiella
  pneumoniae KP09-PS, Staphylococcus aureus SA74-PS and Enterococcus faecium
  EF24-PS (PRJNA1091452, R10.4.1 and MiSeq from one DNA extraction),
  Pseudomonas aeruginosa PA28 with a plasmid (PRJNA1435884), Streptomyces canus
  NBC 00636 (PRJNA747871, 11.2 Mb, GC about 71%), Candida auris F1580
  (PRJNA1000034, 12.4 Mb), Saccharomyces cerevisiae I-118 (PRJNA1019646,
  12.1 Mb), Mycobacterium tuberculosis TDR188 (PRJNA1010209). The same rounds
  from a Flye draft of ONT reads at 25x; Medaka with the R10.4.1 or R9.4.1
  model of each run.

### 4.2 Attribution
For each of the eight freeze-3 isolates, every version receives files made by
BWA-MEM and minimap2 (BAM with MD tags, @PG lines removed), bcftools (VCF,
reference lines removed), Prodigal (GFF and proteins; metagenomic mode where
single mode fails) and QUAST, under neutral file names. One version (Pypolca
careful, 5x) is withheld from the project, so its files are negative controls.
The PRJEB51164 and NanoVarBench projects are rescanned as development data.

### 4.3 Lift
HG002 Liftoff-IsoSeq annotation, whole genome, maternal and paternal
haplotypes, v1.0.1 to v1.1 and v1.1 to v1.2 (Liftoff's v1.1 output as the
source of the second step), against the official patches; Liftoff and LiftOn
at defaults. These runs used the first freeze (1f30947); the lift code is
unchanged in the second freeze, and the second freeze's lift output is
compared with the first byte for byte.

### 4.4 Synthetic hard cases
`synthetic_suite.py` at seeds 2 to 10 and scale 4 (1.2 Mb contigs; development
ran seed 1 at scale 0.5), and `synthetic_attribution.py` at seeds 2 to 10 with 2 Mb
genomes (development: seed 1, 300 kb); the constants were set at seed 1.

### 4.5 Fourth-freeze attribution and diff
Eight isolates from eight studies not used before, all ONT R10.4.1 with
Illumina: Campylobacter hepaticus USA1 (PRJNA1145931, 1.5 Mb, GC 28%), Vibrio
parahaemolyticus AG1 (PRJNA1193633, two chromosomes and three plasmids),
Burkholderia contaminans PCR-C_Y9 (PRJNA1175622, three chromosomes and two
plasmids, GC 66%), Bacillus xiamenensis B0331 (PRJNA1426980), Actinobacillus
pleuropneumoniae serovar 5 (PRJNA1178821), Neisseria gonorrhoeae SGC-24-001
(PRJEB73456), Enterobacter hormaechei AJ3 (PRJEB93885, four plasmids),
Cryptococcus neoformans (PRJNA1141203, about 19 Mb). Versions and files as in
4.1 and 4.2.

### 4.6 Final held-out isolates
Eight isolates from eight studies not used before, ONT R10.4.1 with Illumina:
Clostridioides difficile NCTC 12727 (PRJNA1464271; a prophage and a Tn916-like
element at two loci each), Yersinia pestis 6/69 (PRJNA1128573), Brucella
abortus 57324 (PRJEB105433, two chromosomes), Borreliella burgdorferi Bb16 33
(PRJNA1293716, a linear chromosome and ten linear and circular plasmids),
Pasteurella multocida IMT11084 (PRJNA1176323), Legionella anisa SPF1050
(PRJEB107406), Streptococcus uberis 21CS0143 (PRJEB67942) and the filamentous
fungus Dryadomyces quercivorus RA1541 (PRJNA1235289, 26 Mb). Versions and
files as in 4.1 and 4.2. Data were prepared (downloads, assemblies, polishing,
project files) before the initial AssemblyTrace evaluation. The original
results belong to that frozen evaluation; reuse after inspection is labelled
regression or development, as recorded in section 6.

### 4.7 Lift across layouts
For every isolate of 4.1 to 4.6, a SPAdes 4.0.0 assembly (`--isolate`, the 50x
Illumina subsample, contigs of 500 bp and more) is compared with the Medaka
version of the same isolate in both directions: genes predicted by Prodigal on
the source are lifted by AssemblyTrace, Liftoff and LiftOn
(`draft_lift_compare.py`). The isolates of 4.1 to 4.5 are development data for
this comparison; those of 4.6 were initially held out for its first frozen
evaluation. A SPAdes draft breaks the genome at
repeats, so each pair holds merged, split and reversed contigs and repeat
contigs with no unique place.

### 4.8 Lineage
Added after the tenth freeze, when the C. elegans scan placed the Flye version
below the second Racon version. Development data: the 26 development projects
of 4.1 to 4.5 (every version polished directly from the draft, no workflow
record), the C. elegans chain of section 3 (its recorded script, and a copy of
the project without it), and synthetic projects of known lineage, seeds 1 to
100 (`synthetic_lineage.py`: random trees of Polypolish, Racon, Medaka,
pypolca and unnamed steps with each tool's header and layout behaviour, an
inner version left out in 40% of projects, shuffled file times, the release
declared in half, half with some steps recorded in a script with variables and
loops). The original freeze-11 held-out design comprised the 8 isolates of
4.6; the
C. elegans project with four more versions made after the code is frozen in
design but scanned only under it (Racon on the Flye version with another read
subsample, Medaka on the first Racon version, Polypolish on the second Racon
version, Polypolish on the Flye version), with and without its script; and
synthetic seeds 101 to 400.

### 4.9 Census of public deposits

The census describes compatibility findings among selected accessible public
deposits. Zenodo was searched on 7 November 2026 (21:40 UTC) with eight fixed
queries (`census_select.py`; raw responses retained). Selection required open
access, a nucleotide FASTA and an assembly-associated file or archive, and a
total size of at most 5 GB. The fixed selection contained 249 of 1,002 records,
243 GB. These search, access, format and size criteria define a selected
cohort; they do not constitute a probability sample of all genome deposits.

Files are fetched with checksums and archives unpacked (`census_fetch.py`).
Each selected deposit receives an explicit execution outcome and inclusion
reason, including failed or incomplete downloads, extraction or scanning,
and absence of a usable assembly or an assembly-bound file. Inclusion in the
analysed denominator requires the declared criteria and a completed scan.
The first 40 deposits became development data after the reading-frame issues
in the pilot were inspected. The remaining 209 were the original freeze-12
census cohort. Their later reanalysis is regression evaluation.

Independent format and compatibility checks, their coverage and their limits
are specified in [CENSUS_VERIFICATION.md](../validation/CENSUS_VERIFICATION.md). A header
name match alone does not establish biological provenance. A reference absent
from the deposited FASTAs can explain why local attribution is impossible
without establishing a mislabelled file. Checks of alerted files estimate
alert confirmation in the checked subset; they do not measure sensitivity or
prevalence among all files. Negative controls must be sampled and verified
explicitly before claiming an error-detection rate. Selection, execution,
inclusion, alert and verification denominators remain separate.

## 5. Metrics and current reporting contract

All results identify the evaluated commit, cohort, truth source and evaluation
role. The unit of generalization is a project for real-data experiments or a
simulation seed for synthetic experiments. Files, reads, features and
versions within one project are repeated or dependent measurements; they are
not independent biological replicates. The micro summary describes pooled
files, while the macro summary gives equal weight to each eligible project
or seed. Both are conditional on the selected evaluation units.

- **Diff:** sequence reconstruction of the later version from the earlier
  version and the reported events, per contig; comparison of normalized
  events with independent callers; unresolved contigs and replaced spans;
  time and peak memory. Reconstruction means equality of sequences and
  sequence identifiers in the declared comparison, not preservation of FASTA
  line wrapping or other serialization details.
- **Attribution of listed-version files:** correct confident, correct weaker,
  ties confined to identical content, unresolved with or without the truth
  retained, no evidence, not scanned, and wrong confident or weaker. The
  accuracy numerator includes the first three categories; its denominator is
  **all files whose generating version is listed**, including no-evidence and
  unscanned files. A tie confined to identical content resolves content but
  not a unique version identifier. Confident wrong assignment uses the same
  listed-origin denominator. Confidence is the implemented likelihood-based
  status (strong, very strong or decisive, corresponding to a Bayes factor
  of at least 10 before applicable caps); a high posterior is not itself a
  confidence label. Version and content-class results are reported separately.
- **Omitted-version files:** detection as matching no listed version or being
  inconsistent with every version, confident or weaker assignment to a listed
  version, unresolved and other explicit outcomes. Every proportion uses all
  omitted-origin files as its denominator. These controls are excluded from
  listed-version accuracy. Mixed-origin controls form a third stratum with
  their own flagging denominator; they are never counted as a correctly
  resolved single-version file.
- **Attribution uncertainty:** report complete origin-stratum accounting,
  micro proportions, macro project/seed accuracy and the observed range
  across units. Optional 95% percentile bootstrap intervals resample whole
  projects or seeds with replacement and recompute both accuracy estimands.
  Record the number of resamples and seed. Units with zero listed files have
  undefined accuracy and are recorded explicitly. Fewer than two eligible
  units or a degenerate empirical resampling distribution yields no interval.
  Zero observed errors are counts, not a zero population error rate; no
  zero-width error-rate interval is generated. These empirical intervals do
  not justify extrapolation beyond the selected organisms and designs.
- **Lift:** exact, shifted, missing and unsupported feature types, plus time
  and peak memory. For lift across layouts (4.7), among genes with a known
  exact target sequence, report exact, overlapping with different ends,
  misplaced and unplaced outcomes. Genes absent from the target have a
  separate denominator. Misplacement uses genes with known target positions
  as its denominator. Per-gene proportions are descriptive; uncertainty for
  generalization must account for project or genome clustering.
- **Lineage:** for non-root versions, report correct parent claims, wrong
  claims and abstentions; separately report whether an available true parent
  remains among candidates after abstention. Roots have their own count.
  An ancestor is distinct from a direct parent: preserve `correct_ancestor`
  as a separate outcome where the scorer uses it. If an intermediate version
  is deliberately omitted and the generator defines truth as the nearest
  retained ancestor, label that estimand explicitly. Preserve the declared
  truth relation and scorer definitions in output metadata. Per-version rates are
  descriptive; project/seed summaries provide independent-unit comparisons.
- **Census:** show selected, completed, included, alerted and independently
  checked counts, together with exclusions and explicit verification coverage.
  A completed scan can legitimately have a review or fail audit verdict.
  Execution completion, compatibility evidence and a confirmed provenance
  error are different reported outcomes.

## 6. Frozen code and deviations

- First freeze, 1f30947 (1 November 2026), included a read-based judge of the
  changes between versions. The judge was removed from the tool on 1 November
  2026 after its held-out validation (tag `v0.9-with-judge` keeps it); its
  results are not reported for this version.
- Second freeze, 07ce46f: the diff crosses a stretch with no shared anchor
  within 128 kb by probing unique anchors further ahead (contigs without such
  a stretch get the same events as before), and protein and CDS FASTA headers
  are linked to GFF features also through an `ID=` field. Consequences are in
  sections 3 and 4.
- Third freeze, d1596a8 (1 November 2026), after the second freeze's held-out
  attribution runs and the synthetic hard cases. Changes: (a) protein and CDS
  files are compared with what each version encodes, through gene models moved
  exactly into each version, with coordinates from Prodigal headers or from the
  GFF that reproduces the sequences (the second freeze took the first GFF with
  matching identifiers, which Prodigal repeats across runs), and initiator
  codons read as methionine under code 11; (b) no attribution is confident
  without content evidence (layout-only files are capped at substantial);
  M5 tags and sequence digests form their own group; (c) MD tags are read for
  every BAM whose contig names a version has, and VCF records at changed sites
  are all checked wherever they are in the file; fit samples of genes away from
  changed sites; (d) the diff orients rotated and reverse-complemented contigs,
  repairs pairings by name or length that its own result contradicts, writes an
  anchorless remainder before the common suffix as one replacement and marks
  exact inversions; (e) lift follows orientations and inversions and marks the
  ORF state of changed CDS; (f) pysam is a dependency except on Windows and is
  installed in the validation environment. Consequences: attribution results of
  the second freeze (PRJEB51164, NanoVarBench) are development data. Earlier
  diff and lift results retain their original commit-specific status; their
  freeze-3 reruns are regression comparisons regardless of output identity.
  Newly evaluated isolates (4.1, 4.2) and synthetic seeds (4.4) support the
  original freeze-3 held-out claims.
- Fourth freeze (1-2 November 2026), after the third freeze's held-out
  synthetic attribution seeds (2 to 10) showed files of a withheld version with
  a listed version's layout assigned confidently (14 of 729: Illumina BAM and
  proteins of `withheld_same_layout`, one 10-record VCF): MD reads are sampled
  at up to 5000 places spread over the whole reference (2 Mb of aligned bases)
  instead of from the start of the file; every protein away from changed sites
  is tested for fit (up to 20000); a confident label needs at least 50 content
  observations (VCF records, MD sites and reads, genes tested) unless whole
  sequence digests are present (`basis: content_sparse` otherwise); staleness
  in the verdict follows content evidence against the latest version. The
  diff and lift code is unchanged, so their freeze-3 held-out results stand;
  attribution results of freeze 3 (the eight isolates of 4.1 and synthetic
  seeds 2 to 10) are development data. Held out for freeze 4: eight further
  isolates (4.5) and synthetic attribution seeds 11 to 30.
- Fifth freeze (2 November 2026), after the third freeze's held-out synthetic
  diff seeds (2 to 10, scale 4) showed that in repeat-rich synthetic genomes
  the walk could describe small edits inside a tandem array, or a stretch
  aligned to another copy of a repeat, as moved units (events editing up to 5.5
  times as many bases as the true edits; still rebuilding B exactly): clusters
  holding an event of 50 bases or more, or an insertion and deletions that
  nearly cancel within 20 kb, are re-aligned by banded affine-gap alignment
  (Gotoh; mismatch 1, gap open 4, extension 0.1) and the new events are kept
  only when they cost less and rebuild the span exactly. The synthetic scorer
  now counts as misplaced only features the tool marks exact (or inverted)
  whose bases differ from the source. Consequences: synthetic diff seeds 2 to
  10 are development data; held out for freeze 5 are synthetic diff seeds 11
  to 30 and lift-comparison seeds 11 to 13. Every real diff of earlier freezes
  is recomputed, rebuilt and compared as a regression evaluation, with event
  agreement recorded. The fourth freeze's attribution changes are carried
  over unchanged, and its earlier evaluation cohorts (4.5, seeds 11 to 30)
  are replayed on the fifth freeze; the original held-out claims remain
  attached to freeze 4.
- Sixth freeze (2 November 2026), after the fifth freeze's held-out runs (4.5
  and synthetic seeds 11 to 30): the fit test of an evidence group counts
  every observation (records, genes and reads that every version fits had
  been left out of its denominator, so seven unexplained proteins among 3,941
  made a correct protein file `inconsistent_with_every_version`); genes cut by
  a contig end (Prodigal `partial` other than 00) are not fit tests; the error
  of an MD-checked read is 1e-5, set on the development projects (0 of
  1,913,427 reads fitting no version; at 0.001 a dozen reads that fit nothing
  passed, and 9 Illumina BAM files of a withheld version with a listed
  version's layout were assigned confidently on seeds 11 to 30). Diff and lift
  code is unchanged, so the fifth freeze's diff results stand. Consequences:
  the attribution results of 4.5 and of seeds 11 to 30 are development data;
  held out for freeze 6 are eight further isolates (4.6) and synthetic
  attribution seeds 31 to 50, reported as they come out.
- Seventh freeze (2 November 2026), before any AssemblyTrace run on the
  isolates of 4.6. Contigs that no one-to-one pairing explains (merged, split
  or moved pieces) are diffed and lifted through frames: blocks of the earlier
  version between 40-mer anchors unique in both versions, joined in the order
  a contig of the later version holds them (methods, Frames); rotated and
  reversed contigs are frames of one or two blocks, so every coordinate map
  (lift, attribution, curation tracks, index checks) goes through one
  mechanism; a CDS whose segments land on different contigs is unmapped; a
  re-aligned cluster is kept only when the alignment matches at least 80% of
  its span; the bases a draft assembler repeats at the ends of two contigs
  belong to both blocks or are written once in the frame. All three came from
  the development pairs of 4.7 (a 7 kb piece of an
  Enterococcus draft inverted inside a longer block had been aligned to
  unrelated sequence as hundreds of small edits; genes in the bases SPAdes
  repeats at contig ends were lifted from one of the two copies). On the 26
  development isolates of 4.7 the frozen code lifts 99.49% of 104,333 genes
  held once by the target exactly from SPAdes to Medaka (Liftoff 99.38%,
  LiftOn 99.28%) with 22 misplaced (Liftoff 33, LiftOn 32), and 98.88% of
  102,801 from Medaka to SPAdes (Liftoff and LiftOn 99.27%) with none
  misplaced (Liftoff and LiftOn 1); freeze 6 lifted 1.7% and 2.9%. On
  the synthetic hard cases at seeds 1 and 2 every case of freeze 6 gives the
  same events and lift results; merged and split contigs, which freeze 6
  paired one to one (120 of 246 and 30 of 144 untouched features placed at
  seed 1), are placed in full, with eight new cases (merged with one piece
  reversed, a scaffold split at its gap, a draft against its closed genome and
  back, a small contig inside a large one, a piece moved between contigs, a
  piece inverted inside a reversed contig, an unrelated replacement) passing
  every check. The synthetic scorer now counts an untouched feature
  over the origin of a rotated contig as unplaceable (it has no single
  interval in B) instead of missing. Consequences: earlier diff, lift and
  attribution cohorts are replayed as regression evaluations, with event and
  result agreement recorded. Their original held-out status remains attached
  to the original evaluated implementation. The lift-across-layouts comparison
  (4.7) is new; the original freeze-7 held-out evaluation uses the isolates of
  4.6 and synthetic seeds 51 to 70.
- Eighth freeze (2 November 2026), after the seventh freeze's held-out
  synthetic attribution seeds (51 to 70) and a first reading of the sixth
  freeze's held-out seeds (31 to 50): protein files of a withheld version with
  a listed version's layout were assigned decisively to that version (37 of 40
  seeds; freeze 6 the same on 20 of 20; freeze 5 on 2 of 20). Their 14 to 27
  proteins that fit no listed version passed the fit test, whose error for
  proteins was 0.01. The seven unexplained proteins in a correct file that had
  led to the freeze-6 change came from gene models read in the numbering of
  another version: versions that differ at a few places tie on the 300-gene
  sample that chooses the numbering, and the first listed one was taken. Changes:
  (a) such a tie is broken on every gene of the file; (b) the error of a
  protein is 1e-5, set on the development data after (a): 1 of 3,697,504
  proteins in 1,650 correct protein files of the 26 development projects and
  synthetic seeds 31 to 50 fit no version. Diff and lift code is unchanged, so
  every diff and lift result of freeze 7, held-out ones included (4.6, 4.7,
  synthetic seeds 51 to 70), stands. Consequences: attribution results of
  freeze 7 on the isolates of 4.6 are reported as held out for freeze 7 and,
  rerun with freeze 8, as no longer held out; synthetic attribution seeds 31 to
  70 are development data; held out for freeze 8 are synthetic attribution
  seeds 71 to 90.
- Ninth freeze (3 November 2026), after the eighth freeze's held-out
  synthetic attribution seeds (71 to 90) and the scan of the C. elegans
  project used as the example (development data, not held out). That scan
  showed three faults on eukaryotic projects: (a) the five protein files made
  by gffread from the Liftoff models of each version raised an error and were
  reported `no_evidence`, because gffread writes `.` for a stop codon; (b) the
  five compleasm `miniprot_output.gff` files were reported
  `inconsistent_with_every_version`, because protein-to-genome alignments
  (frameshifts and stops included by design) were tested for reading-frame
  integrity like predicted genes; (c) each QUAST
  `transposed_report_misassemblies.tsv` was split into one artefact per
  column (21 per run), because a transposed report was recognised only by the
  `# contigs (>= 0 bp)` column. Changes: (a) `.` in a protein FASTA is read as
  a stop; (b) a GFF whose records carry `Target=` gives no `cds_frame`
  evidence, as transferred models already did; (c) a QUAST report whose header
  row holds metric columns (`#`-prefixed or the `(>= 0 bp)` rows) is read as
  transposed. Prodigal and Prokka files never contain `.` or `Target=`, and
  the QUAST reports of the bacterial and synthetic projects are already read
  as before, so no result on them is expected to change; this is checked, not
  assumed. Diff and lift code is unchanged, so every diff and lift result of
  freeze 7 stands. Consequences: attribution is rerun with freeze 9 on the
  development projects, the isolates of 4.6 and synthetic seeds 71 to 90.
  These are regression evaluations on previously inspected units, whether
  or not every file retains its status and best version. The original
  held-out claims remain attached to freeze 7 (4.6) and freeze 8 (seeds 71 to
  90).
- Tenth freeze (7 November 2026), after the ninth freeze's reruns (development
  projects, the isolates of 4.6, synthetic seeds 71 to 90) and its scan of the
  C. elegans project. The reruns gave every file of every project the same
  result category and best version as before (two protein files of Brucella
  abortus rose from `very_strong` to `decisive`; no synthetic file changed),
  but the C. elegans scan showed two faults left by the ninth freeze: (a) the
  five gffread protein files were `matches_no_version` with 29 to 373 of about
  650 proteins fitting no version, because a Liftoff model carried onto a draft
  through an indel has a CDS length that is not a multiple of three, which the
  comparison rejected while gffread writes the translation of the complete
  codons (on contig_1 of the Flye version, 6 of 183 proteins; all 6 equal the
  translation of the complete codons); (b) the QUAST transposed misassembly
  reports were still one artefact per column, because their descriptors had
  been cached by the eighth freeze and `DESCRIPTOR_VERSION` was not raised with
  the ninth freeze's reader, so the cached descriptors were reused. Changes:
  (a) a CDS is translated to its last complete codon before the comparison, and
  a gene with an ambiguous base is no observation (neither for nor against a
  version); (b) `DESCRIPTOR_VERSION` is 5, so every cached descriptor is
  recomputed. Prodigal writes complete codons, so no result on the bacterial
  or synthetic projects is expected to change; this is checked, not assumed.
  Diff and lift code is unchanged, so every diff and lift result of freeze 7
  stands. Consequences: attribution is rerun with freeze 10 on the development
  projects, the isolates of 4.6 and synthetic seeds 71 to 90 as regression
  evaluation; the C. elegans project is rescanned with the
  latest version declared (`--latest assembly/v5_polypolish.fasta`), as a user
  releasing it would do.

  Results of the tenth freeze's reruns (7 November 2026). Attribution on the
  34 real projects (26 development, 8 isolates of 4.6) and on synthetic seeds
  71 to 90 gave every file the same result category, status and best version
  as the ninth freeze (0 files changed). The historical report found no
  confident wrong assignment and gave per-file binomial intervals using all
  2,040 real and 11,360 synthetic files as denominators (0.00 to 0.19% and
  0.00 to 0.03%, respectively). Those historical intervals mix origin strata
  and do not account for within-project or within-seed dependence; they are
  not used as current uncertainty estimates. Current reporting separates
  listed, omitted and mixed origins and treats projects or seeds as units
  (section 5). The HG002 lift of both haplotypes is
  identical to the third and fifth freezes. The C. elegans scan (`audit12`,
  3,352 s, 12.1 GB) attributes the five gffread protein files decisively to
  their own versions and finds the planted fault: `final_annotation.gff3` has
  the content of the first Racon version's annotation and is attributed to that
  version (substantial), not to the declared release. Open finding, not yet
  changed: the inferred lineage is wrong. The workflow script names the
  assemblies through shell variables in a loop, so no assembly-to-assembly
  edge is recorded, and the inferred tree places the Flye version below the
  second Racon version, with the first Racon version as root. Two causes: the
  fixed penalties for unresolved (1,000,000 each) and unmatched contigs
  (100,000 each) outweigh the changed bases (Flye to Racon 1: 2 unresolved and
  15 unmatched contigs; Flye to Racon 2: 26 unmatched), and the root is the
  version with the earliest file time, while the script rewrote the Flye file
  on a resumed run, so its file time is later than both Racon versions'. The
  report gives no warning, because the file times along the wrong tree do
  increase.

- Eleventh freeze (8 November 2026), lineage. The tenth freeze's C. elegans
  scan placed the Flye version below the second Racon version (above). Before
  any change, what the sequences say about lineage was measured on the
  development data with haplotype windows over all versions
  (`lineage_content.py`; the pivot's bases plus a version's edits rebuild each
  of its paired contigs exactly). Where Y differs from the true source R, a
  version Z made from Y should hold R's bases only where it undoes Y. In the
  C. elegans chain the second Racon version returns 13.9% of the first
  version's changed windows to Flye's bases, Medaka 13.6% of the second Racon
  version's, Polypolish 25.0% of Medaka's; among the 1,166 ordered pairs of
  versions polished side by side from one draft in the 26 development
  projects (pairs with 20 or more changed windows), the median is 22.5% and
  44.5% return less than 13.6%. Sequence similarity therefore does not order
  polished versions, and the spanning tree of earlier freezes had named the
  true parent for 30 of the 184 polished versions of the development
  projects. Changes: a parent is taken only from records or from the declared
  release; shell scripts are read with their assignments, arithmetic,
  `basename`/`dirname`, loops and globs spelled out; a step through files
  outside the project is followed, and a version recorded as made from reads
  alone is a root; where no record names a source, the versions the inherited
  layout allows (contig names and dropped contigs, Polypolish and Racon header
  marks) are listed and none is named (synthetic seeds 1 to 100 showed that a
  sole fit can be a sibling when the source is not in the project); FASTA
  header descriptions are kept in the descriptor (`DESCRIPTOR_VERSION` 6).
  Development results under this code: the 26 development projects keep every
  attribution result (0 of 1,560 files changed), every draft is found as a
  root and every polished version gets no parent with its source among the
  candidates; the C. elegans project gets its four recorded steps and Flye as
  the recorded origin, so its latest version is recorded without
  `--latest`; synthetic seeds 1 to 100 give 133 recorded steps right, no wrong
  claim, and the true source among the candidates of all 239 unrecorded
  versions whose source is in the project. Consequences: attribution, which
  reads the same records, is rerun with freeze 11 on the 34 real projects and
  synthetic seeds 71 to 90; diff and lift code is unchanged; lineage is run
  once on the held-out data of 4.8.
  Deviation, validation code only: the first run of synthetic seeds 101 to 400
  stopped at seed 382, where a Racon step dropped a contig and changed no base,
  so its FASTA held a subset of its input's sequences and was, correctly, read
  as a file made from that version rather than a version, while the generator
  declared it the release. The generator now makes every step change at least
  one base; seeds 1 to 100 were rerun with it (results as above, unchanged) and
  seeds 101 to 400 run once.
- Twelfth freeze (8 November 2026), reading frames of published annotations.
  The census pilot (4.9) was scanned with freeze 11 and its flags checked
  before any change. Of the 15 GFF files flagged, 5 were flagged on reading
  frames alone although the independent check found their sequence names and
  coordinates in the deposited FASTA, and one on its `##sequence-region`
  lines; translating their models outside the tool showed all 6 to be faults
  of the tool: (a) AUGUSTUS and BRAKER give the CDS of every exon its own ID,
  so a multi-exon model was read exon by exon; (b) RAST writes the frame of a
  CDS on the contig (start modulo 3) in the phase column; (c) the fit of
  models away from changed sites counted only broken models, so with no
  denominator a handful of broken models in 13,662 made a file fit no
  version; (d) BRAKER models carry stop codons split by an intron (all 420 in
  two files), PASA-based and JGI catalogues keep models that are no whole
  number of codons (690 to 1,428 in four files), and hard-masked repeats put
  N in models; (e) TriTrypDB writes the span of the features in
  `##sequence-region`, not the sequence length. Changes: CDS segments are
  grouped by transcript unless a protein or transcript identifier joins them;
  a model reads as an open frame from its phase or, failing that, from its
  first base; a stop split by an intron does not break it; code 4 or 6 is used
  when it opens most of a sample of 300 models and at least twice as many as
  the standard code, or `transl_table` where the CDS carries it; a model over
  an ambiguous base or of no whole number of codons under its phase is no
  observation; models away from changed sites form their own group
  (`cds_fit`) in which every checked model is an observation, at an item
  error of 0.002, ten times the highest rate of broken models measured on the
  20 pilot annotations whose names fit their FASTA (2 of 198,474 models, at
  most 1 in 5,572 in one file; `frame_background.py`); `##sequence-region`
  lines are lower bounds when one does not start at 1. `census_verify.py`
  now translates the models of a GFF whose names fit with gffread (a file
  fits when fewer than 5% of its proteins carry an in-frame stop), checks BED
  and AGP files, and gives the reason for a file whose names are in no FASTA
  of its deposit (`external_reference` for public accessions,
  `sequences_not_deposited` otherwise). Development results under this code:
  the 26 development projects change 1 of 1,560 files (a GFF of a withheld
  version of Q7_Eho_AJ3, weakly assigned to v4 before, is now detected as
  fitting no version); synthetic seeds 1 to 10, run with freeze 11 and this
  code side by side, change 0 of 5,680 files; in the pilot no GFF is flagged
  on reading frames or sequence regions, and the 12 remaining flags are files
  whose sequence names are in no FASTA of their deposit (3 of them public
  accessions). Consequences: the 40 pilot deposits are development data of
  the census; the census proper is deposits 41 to 249 of the fixed candidate
  list (indices 40 to 248), each scanned once with freeze 12 and checked with
  `census_verify.py` of this freeze. Attribution is rerun with freeze 12 on
  the isolates of 4.6, synthetic seeds 71 to 90 and the C. elegans project as
  regression evaluation. Output agreement does not restore held-out status.
  Lineage, diff and lift code is unchanged; historical results remain
  attributed to their original frozen version, with later replays labelled
  separately.


## 7. Version 1.0.1 repair regression contract

### 7.1 Scope and implementation identity

The comparison baseline is freeze 12, commit
`8b50b8e1f457768dc3528853daefefdbe45ecd9e`. The repair release is version
1.0.1. Every executed repair evaluation records its actual source identity;
this protocol does not assign a future commit identifier. A dirty checkout
must be identified as such and accompanied by source hashes. A release
version string alone is insufficient to identify tested code. Environment,
external-tool versions, commands, parameters, random seeds and execution
records accompany the quantitative outputs.

These are targeted regression evaluations on previously inspected material.
They test the repaired contracts and quantify changes relative to the
baseline. Passing them does not turn the original evaluation cohorts into a
new blind test or establish general error rates in other organisms and
project structures.

### 7.2 Required invariant and boundary checks

The regression suite includes independent expected values and counterexamples
for the following contracts. Existing failure cases remain in the suite;
assertions change only when the documented semantic contract changes.

| Contract | Required evidence |
|---|---|
| Likelihood and posterior | Analytical likelihood ratios and class-uniform posteriors; duplication of indistinguishable candidates cannot create evidence against their class |
| Version and content resolution | A supported content class can be resolved while renamed versions within it remain tied; discriminating header evidence can resolve a version; cross-class conflicts remain detectable |
| Missing candidate references | GFF and other reference-dependent inputs without candidate FASTAs produce controlled missing-reference results; raw reads remain not version bound |
| Integrity coverage | Every required pin is checked or explicitly unverified; unreadable or malformed pinned content cannot pass; missing pinned digests give partial coverage; drift remains a failure |
| Input and output safety | Output aliases cannot overwrite inputs, including symlink/hardlink aliases and parent/child paths; failed invocations preserve existing results |
| API lifecycle and identifiers | Repeated comparisons do not leak thread settings; duplicate FASTA identifiers are rejected where coordinate mapping requires uniqueness; malformed and empty inputs have controlled behavior |
| Provenance export | Entity identifiers and derivation references resolve under the declared namespaces and follow the validated source relations |
| Validation scoring | Truth joins are unique and complete; unknown version identifiers fail; all truth rows, including unscanned files, remain in denominators |
| Independent census checks | Unknown candidates remain unknown under existential aggregation; protein coverage uses the whole query; tool failure and partial output cannot count as a compatibility result |
| Publication accounting | Origin strata are disjoint; counts reconcile to source rows; project/seed micro and macro summaries use declared units; duplicate identifiers and source-hash mismatches fail |

Relevant tests include `test_attribution_audit_repairs.py`,
`test_audit_integrity_repairs.py`, `test_sequence_audit_repairs.py`,
`test_attribution_scoring_repairs.py`, `test_census_verifier_repairs.py`,
`test_scan_runner.py` and `test_publication_tables.py`, alongside the existing
integration and reconstruction tests. The executed test report, rather than
this checklist, establishes which checks passed for a particular revision.

### 7.3 Completion and resource measurements

`validation/scan_runner.py` runs each project in a fresh output directory and
records the command, child environment, elapsed time, peak resident memory,
process exit code and execution status. The completed `scan-summary.json`
(schema `assemblytrace.scan-summary.v1`) is written after the full scan
exports. Its run identifier, source identity, project path and output
manifest are checked against the execution. A pre-existing `scan.json`, or an
exit code without validated outputs, does not establish completion.

A completed scan may have audit verdict `pass`, `review` or `fail`. The
wrapper reports execution independently of that verdict; a timeout, crash,
incomplete output set or interrupted process is reported with its reason.
Resource summaries retain these failures instead of reporting only successful
jobs. Memory units and the measurement mechanism are stated. Repeated timing
runs, if performed, remain technical replicates of one project.

### 7.4 Data-driven attribution tables

`validation/publication_tables.py` consumes real-project `row*.json` objects
with `detail` and `made_from`, or `real_*.json` copies of those objects, and
synthetic `synthetic_attribution_seed*.json` row lists with `truth`, `case`
and `kind`. It checks each real object's `files`, `results` and supplied
`by_kind` counts against its detail rows. The normalized key is
`(dataset, project_or_seed, case, file)`; duplicate keys fail. File identifiers
are relative paths, and backslashes are normalized to slashes. Real-project
labels and synthetic seed filenames identify the unit unless an explicit
metadata mapping supplies it.

Each source file receives a SHA-256 record. A supplied source manifest is
verified before aggregation. Expected unit counts, record counts and unit
identifiers can enforce cohort completeness. The historical alias
`withheld_assigned` means confident assignment in the original real scorer;
it is harmonized to `withheld_assigned_confident` while retaining the original
outcome. No other outcome is inferred from a missing category. Illumina and
Nanopore BAM kinds are separated only where the source has the explicit
`ill.bam` or `ont.bam` suffix or a supplied kind; other BAMs remain unspecified.

Outputs include normalized file rows, counts by dataset, unit and file kind,
per-unit accuracy, a JSON summary, Markdown tables, managed manuscript blocks
and an output hash manifest. Numerators and denominators accompany every
micro proportion. Macro accuracy excludes only units with zero listed-origin
files, which remain visible as undefined; it does not discard difficult
projects or failed files. The optional bootstrap resamples whole units and
recomputes pooled and unweighted accuracy. The reference table calculation
uses 10,000 resamples with random seed 20261111; a different run records its
chosen values.

A rerunnable command for a directory containing both historical input types
is shown below. `source_manifest.json` supplies the recorded source hashes;
this command summarizes existing freeze-12 rows and does not run version
1.0.1 or create new observations.

```bash
python validation/publication_tables.py \
  --real publication_inputs/historical12 \
  --synthetic publication_inputs/historical12 \
  --metadata publication_inputs/historical12/source_manifest.json \
  --commit 8b50b8e1f457768dc3528853daefefdbe45ecd9e \
  --freeze freeze-12 --evaluation regression \
  --expected-real-units 8 --expected-real-records 480 \
  --expected-synthetic-units 20 --expected-synthetic-records 11360 \
  --bootstrap 10000 --seed 20261111 \
  --out-dir publication_tables/historical12
```

The reconciled historical reference has 480 real files (432 listed-origin,
48 omitted-origin) and 11,360 synthetic files (9,720 listed-origin,
1,620 omitted-origin, 20 mixed controls). Correct resolution, including
content-identical ties, is 416/432 and 9,230/9,720, respectively. The
synthetic listed-origin denominator contains 120 no-evidence files; it does
not include the 20 mixed controls. These are freeze-12 reference counts and
must not be presented as measured performance of the repair release.

### 7.5 Publication synchronization and interpretation

The article manuscript is kept outside this repository; `validation/publication_tables.py --apply-manuscript` updates its five managed blocks,
`abstract_results`, `attribution_results`, `attribution_table`,
`eukaryotic_results` and `census_results`. Attribution data generate the first
three. Application or census blocks are generated only when their corresponding
completed summary or explicit deposit accounting is supplied. The application
summary must explicitly mark completion. A census summary retains each
selected deposit, its execution category and its inclusion decision; a legacy
file cannot be silently converted to a fresh successful run.

`--apply-manuscript` updates only blocks supported by the supplied inputs and
requires one correctly ordered pair of markers for each replaced block.
It does not run an analysis. It preserves all unsupported blocks, so the
article must retain explicit version labels when different sections report
different frozen evaluations. Captions, discussion, supplementary descriptions
and numerical claims outside managed blocks require a consistency review
before publication. New repair results can replace historical reference
values only after their complete row-level inputs and implementation identity
have been captured and checked.

Independent verification endpoints, coverage and interpretation are specified
in [CENSUS_VERIFICATION.md](../validation/CENSUS_VERIFICATION.md). In
particular, historical alert labels are not revalidated by changing the
verifier's code. New verification results require a new execution with the
recorded verification protocol and evidence for every assessed candidate.
