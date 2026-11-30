# 1.1.0 — clearer HTML report (2026-11-30)

- The `report.html` written by `assemblytrace scan` is rewritten for readers who do not program. It opens with the result (PASS, REVIEW or FAIL), its meaning in one sentence and the next steps to take, followed by key counts.
- Findings are grouped into problems, points to review and notes, and each comes with a suggested action, for example declaring the release with `--latest`.
- A table of assembly versions gives the file names, total length, number of sequences, a shortened seqcol digest with the full value, and which version is taken as the latest and why.
- Differences between versions are summarised per pair in plain words (substitutions, insertions, deletions, identical contigs, contigs not compared).
- A table of files gives each file's type, version (or undecided), strength of evidence, status and a short reason. Status colours carry text labels and border styles that remain distinguishable in greyscale.
- A collapsible provenance section gives the run id, creation time (UTC), tool version and source hash, the command line and the SHA-256 of the input files; a glossary explains every status word used.
- The probability matrix, content-class resolution, inventory, integrity, reference indexes, raw reads, declared versus observed provenance, derivation chains, stages per version and evidence per file remain under Technical details.
- The page stays one self-contained file: inline CSS, no scripts, fonts or network resources, `<details>` for collapsing, print styles, light and dark colour schemes, scrollable tables on small screens. Every value from the project is HTML-escaped.
- Severities and actions come from the same logic that writes the verdict (`project.assess`); `scan.json`, the TSV files, the other outputs, the CLI options and the exit codes are unchanged. `run_project` takes an optional `command`, shown in the report only.
- New tests cover the report sections, escaping of hostile file names, the run identity and the absence of external resources.

# 1.0.1 — audited repair (2026-11-11)

Baseline: freeze-12, upstream commit `8b50b8e1f457768dc3528853daefefdbe45ecd9e`.

- Separate likelihood-ratio Bayes factors from posterior odds and report version and content-class resolution independently. Equivalent copies cannot manufacture confident attribution.
- Reject incomplete integrity verification as full success; validate known FASTA extensions and duplicate coordinate identifiers; refresh sequence data across public API calls.
- Protect inputs from all static and dynamic export paths, and preserve directed PROV edges, relation labels and insertion/deletion counts in either pair order.
- Produce a controlled report when no candidate assembly exists. Publish an explicit incomplete marker before exports and the completed compact summary last.
- Add exact local-matching and crosswalk optimizations, checked against independent implementations. Component timing improvements do not establish that every large-project timeout is resolved.
- Repair tri-state independent verification, including malformed or unreadable reference discovery. Record execution status separately from the audit verdict.
- Add immutable-input benchmark replay, source/environment/run identities, complete cohort accounting and publication tables with distinct truth strata and whole-unit uncertainty.
- Version the repair as 1.0.1, preserve byte-pinned fixtures across platforms, and identify historical results separately from new regression evaluation.

The final Linux application/validation suite passed all 681 tests with unchanged
source bytes during execution. Full-corpus validation has a separate run record;
historical freeze-12 results are not presented as measurements of repaired code.

# Historical changes (freezes 3 to 12, 2026-11-01 to 2026-11-08)

Scope reduced to versions, exact differences, attribution of files, exact lift
and provenance records: the read-based judge of changes (`judge`, ledger,
reconciled sequence, copy-number model, impact classes, gene history,
`read-evidence`) is removed; tag `v0.9-with-judge` keeps it.

- `diff`: rotated and reverse-complemented contigs are oriented before the walk and the orientation is stored with the pair; exact inversions are one event marked `inversion`; an anchorless remainder before the common suffix is one replacement instead of an unresolved contig, unless it is most of the contig; pairings by name, unique length or elimination that the diff contradicts are repaired by k-mer containment.
- `lift`: follows orientations (features change strand on a reversed contig, spans across a rotated origin are unmapped) and mirrors features inside exact inversions (`at_lift=inverted`); changed CDS are marked `at_orf=intact` or `at_orf=broken`.
- Attribution: proteins, CDS and protein MD5s are compared with what each version encodes through gene models moved into each version; gene models from Prodigal headers or from the GFF that reproduces the sequences; initiator codons read as methionine; a confident label needs content evidence (layout-only files are capped at substantial, with `basis` and `capped_from` in the record); MD tags read for every BAM; VCF records at changed sites always checked; fit samples away from changed sites; M5 and sequence digests as their own group.
- `diff` (freeze 7): contigs merged, split or moved between versions are diffed through frames, blocks of the earlier version between 40-mer anchors unique in both versions joined in the order a contig of the later version holds them; rotated and reversed contigs are frames too, stored with the pair as `frames` (replacing `transforms`).
- `lift` (freeze 7): moves records through frames (a merged contig's features land on the scaffold, a split contig's on each part; spans across a block end are unmapped, and so is a CDS whose segments land on different contigs); `lift_pair` lifts from a stored pair; curation BED tracks are on each version's own contigs and the changes VCF states the blocks of each frame.
- Attribution (freeze 8): the numbering of a protein file's gene models is chosen on every gene when versions tie on the sample; a protein that fits no listed version counts at an error of 1e-5 (set on development data), so files of a missing version of the same layout are reported inconsistent with every version.
- pysam is a dependency except on Windows.
- Attribution (freeze 12, from the census pilot): GFF reading frames as published annotations write them: CDS segments grouped by transcript when each exon's CDS has its own ID (AUGUSTUS, BRAKER); a phase column holding the frame on the contig (RAST) read from the first base; a stop split by an intron does not break a model; code 4 or 6 when most models open only under it, or `transl_table`; models over ambiguous bases or of no whole number of codons are no observation; the fit of models away from changed sites (`cds_fit`) is judged against every model checked at an item error of 0.002 instead of counting only broken ones; `##sequence-region` lines are lower bounds when one does not start at 1 (TriTrypDB). `validation/frame_background.py` measures the background rate.
- Lineage (freeze 11): a parent is taken only from records or the declared release, no longer from a spanning tree over sequence differences (polished siblings are closer to each other than to their source); shell scripts are read with assignments, arithmetic, `basename`/`dirname`, `for` loops and globs spelled out, a step through files outside the project (a work directory copied into it) is followed, and a version recorded as made from reads alone is a root; where nothing records a source the versions it can have been made from are listed (`parent_candidates`, from contig names, dropped contigs and the header marks of Polypolish and Racon), and a recorded parent that the layout rules out is reported; FASTA header descriptions are kept in the descriptor (`DESCRIPTOR_VERSION` 6). `latest_status` is declared, recorded, single or ambiguous.
- Attribution (freeze 10): a CDS whose length is not a multiple of three (a Liftoff model carried onto a draft through an indel) is translated to its last complete codon before the comparison with the protein file, as gffread writes it, and a gene with an ambiguous base is no observation; `DESCRIPTOR_VERSION` is 5, so descriptors cached by earlier builds (QUAST transposed misassembly reports split into one artefact per column) are recomputed.
- Attribution (freeze 9): a `.` in a protein FASTA is a stop codon (gffread `-y` writes it), so protein files made by gffread from spliced gene models are read instead of raising an error; GFFs of protein-to-genome alignments (a `Target=` attribute: miniprot, compleasm, spaln, exonerate) give no reading-frame evidence, as Liftoff and LiftOn models already did; a QUAST transposed report is recognised by its metric columns, so `transposed_report_misassemblies.tsv` is one file rather than one artefact per column.
- `diff` (freeze 7): the bases a draft assembler repeats at the ends of two contigs are shared by their blocks, so features in them lift from and to either contig.
- `diff` (freeze 7): a re-aligned cluster is kept only when the alignment matches at least 80% of its span (unrelated sequence stays one replacement).
- Validation (freeze 11): `synthetic_lineage.py` (projects of known lineage with each polisher's header and layout behaviour, left-out versions and shuffled file times), `lineage_eval.py`, and `lineage_content.py` (haplotype windows over all versions, behind the finding that sequence similarity does not give lineage).
- Validation: `synthetic_suite.py` (32 diff and lift hard cases, eight of them for merged, split and moved contigs, with a truth that follows a split contig into each part); `draft_lift_compare.py` (genes lifted between a SPAdes draft and the closed genome by AssemblyTrace, Liftoff and LiftOn, scored by the exact occurrence of each gene in the target); and `synthetic_attribution.py` (10 attribution hard cases); `diff_compare.py` rebuilds through orientations and renamed contigs; `attribution_real.py` separates undecided files whose set covers the true version.

# 1.0.0, project layer (2026-11)

New in this build: the project layer. One command, `assemblytrace scan`,
identifies the assembly versions in a directory, diffs them, attributes every
other artefact to a version and records the project in standard provenance
formats.

- GA4GH refget seqcol digests (`seqcol`), passing the GA4GH compliance vectors; comparisons in the specification's form.
- Alignment-free diff of near-identical assemblies with left-aligned events (`diff`).
- Attribution of alignments (names, lengths, M5, @PG, MD tags at shared coordinates and over sampled reads), VCF, GFF3/GTF, proteins, BUSCO, compleasm, QUAST, BED, PAF and AGP, with bounded evidence groups, Bayes factors, goodness of fit (`inconsistent_with_every_version`, `matches_no_version`) and `conflicting_evidence`; raw reads are not version-bound.
- Project control: workflow records (scripts, logs, header command lines, Snakemake metadata) checked against content, derivation links attributed jointly with break detection, file integrity, stale reference indexes, read pairs and QC reports, stage coverage; lineage from a declared release, recorded edges or inference, with its basis reported.
- `judge`: reads judge every change between versions with tract-exact k-mer panels, template counting, internal controls, beta-binomial errors per context, tract length and direction, four hypotheses (old, new, both, a third allele) fitted by EM, accurate sources alone at tract indels, a copy-number model for changes inside repeats, and an exact ledger of errors fixed and introduced with bounds for unjudged changes; mates joined with `--reads R1,R2`; `--reconcile` writes the assembly the reads support.
- Curation files per transition: the changes as VCF (FILTER from the call, posteriors in INFO; for `bcftools consensus` or Merfin), the reverts as VCF, BED tracks coloured by call and an IGV batch script.
- `diff`: edits that touch after left alignment, with an empty side, are one event, and left alignment never crosses the previous event, so reverting the events always rebuilds the first version (two deletions sharing one anchor in B had an undefined order).
- Ledger call bounds, which hold whenever confident calls are right, beside the posterior intervals.
- `lift`: exact GFF3/GTF, BED12 and VCF transfer between versions (whole-CDS unmapping, recomputed phases, INFO/END); `history`: consequence of every round for every CDS.
- Impact classes per transition for annotated CDS.
- Outputs: self-contained HTML report, PROV-JSON, detached RO-Crate 1.2 with a Process Run Crate action, lockfile with `verify` (new and drifted files fail).
- VCF accepted by `normalize-indels` and `read-evidence`, with BGZF detected by content.
- Linux, macOS and Windows in the CI matrix; `pysam` optional.
- Benchmarks: judging by stratum against planted correct, wrong, both-allele and third-allele changes with systematic ONT errors, and attribution with negative controls (`validation/judge_benchmark.py`); real polishing rounds against curated truth with Merfin side by side (`validation/truth_benchmark.py`); example project with a hidden truth (`validation/make_example_project.py`).

Earlier 1.0.0 builds (2026-10-15 and 2026-10-16) added input protection, atomic
publication, component-level audit records, repeat-example packaging and the
corrections of zero-record FASTA handling and terminal STOP normalisation; their
dated acceptance reports remain valid for those builds.
# 0.6.2 — 2026-10-14

- Require explicit CRAM references and reject missing CRAM EOF containers.
- Reject missing BAM/BGZF EOF markers in fallback and preflight paths.
- Account explicitly for CDS groups without protein mappings.
- Correct a test fixture that accidentally recompressed BAM as plain gzip.
- Add real codec/CLI, corrupt-input and version-specific EOF tests.
- Include small fixtures and validation imports in source distributions.
- Add retained public ONT/Illumina counting validation and full yeast annotation checks; synchronize documentation with demonstrated scope.

## 0.6.1 (2026-10-12)

- Fixed GFF3 `Parent` attribute parsing when an identifier contains a percent-encoded comma (`%2C`). List separators are now recognized before percent-decoding, preventing false `MISSING_PARENT` errors.
- Added independent validation of authentic public ONT FASTQ (634 bp), Medaka consensus BAM (25 alignments, 7 zero-length query records), and 14 Illumina alignments from SRR26899115, with pinned SHA-256 values.
- Re-ran Identity Engine on three real *Pseudoterranova decipiens* assemblies and independently verified results with Biopython/BLAKE2b-256.
- Audited historical BUSCO JSON against two assemblies: no authenticated input fingerprint or comparable metrics, correctly reported as `unknown` rather than proof of consistency.
- No new claim of biological ONT read-level sensitivity, full RefSeq integration, or CRAM CLI validation.
- Public Medaka fixtures are deliberately excluded from the redistributable source release due to their separate upstream license; download with `validation/fetch_public_medaka.py`.

## 0.6.0 (2026-10-12)

- Reference-normalized INS/DEL alleles across repeat-shifted CIGAR placements, with explicit 4096-shift fail-closed behavior and a new `normalize-indels` command.
- NCBI translation tables and valid alternative initiation codons in protein concordance; special translation exceptions and incomplete CDS are explicitly not evaluable.
- Safely skip real zero-query-length BAM alignments instead of terminating evidence analysis; count these as unusable data.
- Release Guardian warns when protein concordance is only partially evaluable.
- Added independent small-haplotype normalization oracle, public authentic ONT-read semi-synthetic SAM/BAM checks, and real Illumina SAM independent oracle.
- Added full RefSeq integration workflow (requires network and is not claimed as executed in this release environment).

# Changelog

## 0.5.0 — 2026-10-08

- Added reproducible validation of published biological error windows with independent Biopython alignment and 31 negative controls.
- Added 160-window semi-synthetic challenge from authentic *Pseudoterranova decipiens* genome sequences (40 SNV, 40 INS, 40 DEL, 40 unchanged).
- Added a conservative, bounded, independent whole-genome comparison benchmark for nine published ONT-only versus curated bacterial genomes (31,261,168 bp; 32 events; 37 changed bases).
- Validated AssemblyTrace's PAF event extraction on the independently generated full-genome alignment representation (32/32).
- Rechecked identity on actual *Pseudoterranova* assembly versions (5,934 and 5,901 exact matches in two distinct comparisons).
- Added external pysam SAM/BAM/CRAM round-trip validation record (4/4 alignment records; library-level, not full AssemblyTrace CRAM integration).
- Prepared JOSS-format manuscript, verified bibliography, source hashes, and scientific validation dossier.
- Added ten regression tests for the external benchmark utilities; core functional modules otherwise preserved.

### Scope warning

This release is not a validated universal polishing caller. PAF extraction depends on supplied alignment quality. No matched project-specific ONT/Illumina BAMs were publicly accessible; CRAM CLI integration and general biological sensitivity remain open.

## External validation addendum — 2026-10-08 (software code remains 0.5.1)

- Two public *Campylobacter* ONT-only assemblies were polished with independently subsampled 5x and 25x Illumina reads using Polypolish 0.7.1.
- Independent whole-genome comparisons, public RefSeq annotation checks, refget/SeqKit functional comparisons, and two real-read/real-gene AssemblyTrace CLI integration tests were added.
- No new software capability is claimed. Full BAM/CRAM/ONT biological validation and indel normalization remain open.
