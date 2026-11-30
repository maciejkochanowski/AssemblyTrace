# Validation and release acceptance

**Review update, 2026-10-16:** the repeated installed-package checks and biological benchmarks pass their stated controls, but additional review confirms two open defects. See [KNOWN_ISSUES_20261016.md](KNOWN_ISSUES_20261016.md) and its reproducible failing cases. The existing feature matrix does not cover every practical input.

AssemblyTrace audits relationships among supplied files. An artifact relationship is the unit of a release audit, not a biological replicate or a genome-wide error rate. `review` is expected when file consistency is assessable but historical input binding cannot be authenticated.

The authoritative installed-package results are `acceptance.json` from `validation/run_release_acceptance.py` and the environment-matrix JSON accompanying the distribution. They identify the wheel SHA-256, installed module hashes, interpreter, dependencies, input hashes, exact commands, outcomes and logs. Source tests or CI configuration alone do not establish that a distribution passed. Historical records are in `docs/archive/` and date/version-labelled validation directories.

## Reproduced biological and artifact outcomes

These outcomes were reproduced during completion and must remain unchanged in installed-package acceptance.

| Check | Outcome and denominator | Scope |
|---|---|---|
| Pseudoterranova first FASTA pair | 5,934 exact shared sequences | File content equivalence |
| Later comparison | 5,901 shared; 33 earlier-only; 10 later-only | 43 unmatched records are not 43 mutations |
| Actual project annotation | 798,749 GFF rows; 36,638 matched CDS; zero mismatches | Coordinates and supplied CDS reconstruction; complete FAA absent |
| Paired-file benchmark | 9 genome pairs, 16 contigs, 32 events, 37 changed bases | Independent discovery and PAF extraction with both FASTA files; unchanged controls |
| ONT/Illumina counts | 40/40 event-by-technology comparisons; 20 events and two isolates | Same alignments; no population sensitivity estimate |
| E. coli annotation | 4,294 matched + 0 mismatched + 24 not evaluable = 4,318 CDS groups | 18 missing protein mappings and six exceptions |
| Yeast annotation | 5,974 matched + 0 mismatched + 53 not evaluable = 6,027 groups | 47 slippage cases and six missing mappings |
| Yeast phase checks | 359 boundaries; 282 accepted multipart CDS | Independent stdlib checker and full-file controls on both strands |
| E. coli controls | Seven annotation and six release cases | Expected identities/statuses enumerated independently; partial model adds one exclusion |

Project materials include three historical FASTA versions, an annotation-directory FASTA, GFF/CDS files, BUSCO materials and gVolante outputs. A complete annotation proteome, standalone QUAST report and authenticated historical execution records were unavailable. BUSCO/MetaEuk subsets are not substituted for the complete proteome. The accompanying artifact-to-assembly matrix identifies evidence and unresolved origin for every supplied file.

## Read design and exclusions

The retained deterministic prefixes contain 899,476 individual reads and 299,615,589 bases: 50,972 ONT records for C. lari ATCC 35221, 48,504 for C. jejuni ATCC 33560, and 200,000 Illumina pairs per isolate. They are not random samples or complete runs. Input hashes, FASTQ integrity, mate identifiers/order and unique names are verified. Run IDs are SRR27638396/SRR26899115 and SRR27638397/SRR26899120 respectively.

Minimap2 2.30 uses `map-ont` or `sr`, two threads per alignment. Counts use MAPQ ≥20 excluding 255, base quality ≥20 and documented flags/spanning rules. SAM, pysam BAM, native sequential BAM and CRAM 3.0 must agree; both CRAM CLI results must match the API. The independent counter uses htslib coordinate projections and local indel equivalence rather than the production CIGAR parser. Shared alignments and a shared decoder limit independence. Twenty events observed with two technologies do not constitute 40 biological samples.

Terminal indels without both actual aligned flanks remain unresolved; this is missing information, not allele absence. Invalid annotation models are excluded from nucleotide and protein concordance denominators. Reference annotation agreement does not establish biological gene-model correctness.

## Reproduction and distribution gates

Install the supplied wheel in a clean environment with `bam`, `validation` and `test` extras; retain the sdist for its validation scripts and small fixtures. Large public and project inputs are provided separately or fetched from recorded sources under their original terms. Four optional Medaka fixture tests are absent from ordinary sdist-only testing; full acceptance requires all four to execute.

After building both distributions, install the wheel in a fresh environment and verify the actual sdist without adding missing fixtures:

```bash
python validation/check_sdist_readme.py --sdist dist/assemblytrace-VERSION.tar.gz --wheel dist/assemblytrace-VERSION-py3-none-any.whl --python /clean/venv/bin/python --out /new/sdist-readme
```

Replace VERSION with the built version. This gate safely extracts the archive, runs the unmodified offline README block there against the installed wheel, verifies expected outputs and checks input/code immutability. It must fail if a required example is absent. The dedicated `sdist-readme` workflow runs this gate; its configuration alone is not evidence of a hosted CI execution.

Prepare a JSON using the schema in `INSTALL_PL.md`, including wheel path/SHA-256/version, tests, benchmark manifest, mapped reads, yeast raw files and project manifest. Run with the installed interpreter:

```bash
python validation/run_release_acceptance.py --inputs inputs.json --out /new/acceptance --tier full
```

`fast` executes tests and a repeated complete CLI example. `integration` adds public genomes, annotation controls and read counts. `full` also requires the actual project. Missing mandatory inputs yield `NOT_RUN` and nonzero exit, never a pass. Output directories must be new. Code/input hashes are compared before and after execution; substantive CLI results must repeat after excluding execution paths, timestamps and run IDs.

The matrix runner exercises actual independent CPython 3.10–3.13 environments on Linux, declared lower dependency versions and a minimal installation without pysam. Imports must resolve to installed `site-packages`; tests use that package. Native Windows/macOS and newer Python versions are not covered. The accompanying matrix records actual tested versions and omissions.

Per-child wall time, CPU time and peak RSS use `os.wait4` on Linux. They are observations on the recorded machine and input size, normally one repeat per full scenario; no universal performance threshold is asserted. Exploratory failures remain in the engineering evidence archive and are not counted as accepted final runs.


## October 2026 repair contract (version 1.0.0)

Comparison APIs reject each zero-record FASTA with `ValueError` containing `No FASTA records` and its path. CLI `changes`/`paf-changes` return 2, create no new result and retain an existing report with a warning. PAF without FASTAs remains available with sequence validation not evaluated.

Translation and supplied FAA independently omit at most one terminal `*`, exactly once. Different normalized sequences are mismatches; equal sequences retaining a STOP are `not_evaluable` with reason `unexpected_internal_stop`. Partial/pseudo/translation-exception exclusions remain. Tests cover gzip, each empty input position, both strands, multipart phases, alternative starts and codes 1/4/11.

The validation-only strict RefSeq oracle has its own GFF reader and uses `cds=True`; it never imports the auditor's parser or STOP helper. It shares Biopython, which limits backend independence. A strict exclusion need not equal an auditor mismatch. Every acceptance tier requires all eleven post-audit cases. The sdist README validator checks citation, source and wheel/installed versions.

Final archive results are in the dated external acceptance report. Historical runs retain their dates and do not certify later builds. Full project FAA, original QUAST and authenticated historical input binding remain separate material gaps when unavailable. Valid `review` is an audit result for insufficient provenance. No genotype truth, experimental gene function or unknown genome-error sensitivity is established.
