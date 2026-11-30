# AssemblyTrace 0.6.2 validation — 2026-10-14

This is the current engineering evidence record. Version-specific older reports are retained as historical evidence; their counts must not be substituted for these results. All results below were executed locally on Linux/Python 3.12.14. This package has not been published as 1.0.0, and independent human usability testing was excluded by the user.

## Executed checks

| Check | Result | Evidence |
| --- | --- | --- |
| Source tests with optional external fixtures | 147 passed; 0 failed; 0 skipped | `continuation_20261014/source_tests.log` |
| Installed wheel, imported from fresh environment site-packages | 147 passed; 0 failed; 0 skipped | `continuation_20261014/clean_install/wheel_full_tests.log` |
| Installed sdist, tests contained in unpacked distribution | 143 passed; 0 failed; 4 skipped | `continuation_20261014/clean_install/sdist_distributed_tests.log` |
| Minimal wheel without pysam | 16 real-event BAM results matched full installation | `continuation_20261014/clean_install/minimal_real_bam_fallback.log` |
| All three clean environments | Dependency checks, import location and CLI passed | `continuation_20261014/clean_install/executions.json` |
| Real-read formats | SAM, pysam BAM, native BAM and CRAM 3.0 gave identical outputs | `continuation_20261014/real_read_summary.json` |
| Real-read CRAM CLI | Both isolates matched API outputs | same summary and `*_cram_cli.json` |
| Separate allele counter | 40/40 event-by-technology comparisons agreed on all six count fields | `continuation_20261014/allele_count_ledger.tsv` |
| E. coli RefSeq annotation | 4,294 matches; 0 mismatches; 24 not evaluable | `continuation_20261014/ecoli_refseq.json` |
| Full yeast RefSeq annotation | 5,974 matches; 0 mismatches; 53 not evaluable | `final_euk_20261014/results/annotation_after.json` |
| Separate yeast parser/translation | 6,027 CDS groups accounted for; 359 phase boundaries checked | `final_euk_20261014/results/independent_summary.json` |
| Yeast full-file negative controls | Two altered phases and two altered residues detected as expected | `final_euk_20261014/results/negative_controls_summary.json` |

Evidence paths in this table are relative to `validation/`. The four sdist skips are the explicitly optional Medaka BAM/ONT tests; the separately retained inputs enabled all 147 tests in the complete validation checkout. Raw Medaka data are not part of the MIT code distribution. The source package previously failed collection with four missing-validation-module errors. The package manifest was repaired to include required imports and small fixtures; the successful sdist result tests the corrected contents.

## Binary integrity and reference contract

Tests use actual codecs, not only mocked headers. They cover SAM/BAM/CRAM parity, truncated binary bodies, missing BAM and CRAM EOF, BAM CRC damage with an intact EOF marker, an absent CRAM reference argument, a missing reference path, a same-length but wrong reference sequence, successful CLI output and failure without a success-output file. CRAM 2.1, 3.0 and 3.1 have explicit successful-read and missing-EOF tests.

Missing BAM EOF is an error, consistently across fallback and pysam preflight. CRAM requires a user-specified FASTA even if the header URI could locate a reference automatically. The explicit CRAM EOF check is necessary because pysam 0.24.1/htslib 1.24 did not raise on that condition in the tested case. Full decoding remains necessary: EOF alone cannot rule out internal damage. Legacy CRAM 1.0/2.0 does not have the same EOF contract and is outside this validation.

A previous test recompressed a modified BAM with ordinary gzip. It was corrected to valid BGZF, retaining the same mixed-missing-quality assertion. The red-phase logs and the initially failing full-suite log were retained.

## Real-read inputs, design and denominators

| Isolate | ONT run | ONT records | ONT bases | Illumina run | Illumina pairs |
| --- | --- | ---: | ---: | --- | ---: |
| C. lari ATCC 35221 | SRR27638396 | 50,972 | 100,000,304 | SRR26899115 | 200,000 |
| C. jejuni ATCC 33560 | SRR27638397 | 48,504 | 100,000,452 | SRR26899120 | 200,000 |

The six FASTQ subsets contain 899,476 individual reads and 299,615,589 bases in total. Prefix selection stopped after the first complete ONT record reaching 100 million bases, or 200,000 records in each Illumina mate. FASTQ record integrity, lengths, unique names and exact mate-name/order alignment were verified. These are deterministic prefixes, not random samples or complete runs. Compressed subset SHA-256 values and uncompressed-content SHA-256 values are retained; the latter permit verification despite gzip timestamp differences. Whole-source FASTQ MD5 values were not verified.

Draft and curated assemblies came from the source repository commit `08dab620bffa104d1e3f827f6d4e8461766ad908`; their SHA-256 values matched the retained earlier manifest. All 20 author-curated events exactly reconstructed the two curated chromosomes from the drafts: 16 SNVs, three insertions and one deletion. No new polishing run was performed.

Minimap2 2.30 used `map-ont` or paired-end `sr`, with two threads per alignment. Primary mapped counts were 22,036/50,972 ONT reads and 383,559/400,000 Illumina read records for C. lari, and 38,741/48,504 ONT reads and 382,138/400,000 Illumina records for C. jejuni. The low mapped fraction in the C. lari ONT prefix limits generalization; its cause was not investigated, and no contamination or biological explanation is inferred. Counts use MAPQ >=20 (excluding 255), base quality >=20, and the documented flag and spanning rules.

| Isolate / technology | Known events | Usable depth: minimum / median / maximum |
| --- | ---: | --- |
| C. lari / ONT | 16 | 5 / 13.5 / 34 |
| C. lari / Illumina | 16 | 9 / 31 / 41 |
| C. jejuni / ONT | 4 | 14 / 21.5 / 38 |
| C. jejuni / Illumina | 4 | 17 / 19 / 28 |

The independent counter imports no AssemblyTrace code, uses htslib aligned coordinate pairs, and determines repeat equivalence by reconstructing local strings. Two hand-specified insertion/deletion tests independently check alternate repeat placements, strands and quality filtering. It shares the alignments and htslib decoding with one production path; agreement is computational cross-checking, not independent biological truth. Counts from the two technologies at the same event are not independent biological replicates. No binomial confidence interval or genome-wide sensitivity is inferred from 40/40 concordance.

During initial concurrent preparation, one CRAM file was incomplete and decoded only 380,000 of 400,034 BAM records. The failed-input hash and failure log were retained. Serial re-encoding yielded the complete 400,034 records and passed quickcheck and full readback. The preparation script now executes codecs sequentially and checks outputs. Concurrent dispatch was a plausible contributor, not a proven upstream cause; this input-generation failure is separate from AssemblyTrace's missing-EOF contract repair.

## Annotation denominators

The E. coli reference GCF_000005845.2 contains 9,523 GFF3 rows. Its 4,294 matched proteins, six translation exceptions and 18 unmapped CDS groups are distinct categories. The unmapped groups include multipart features and must not be equated with raw CDS rows; the old six-exclusion result omitted them. The bacterial auxiliary checker shares Biopython and some parsing logic, so its independence is limited.

The yeast reference GCF_000146045.2 (SGD R64-5-1) has 27,135 GFF3 rows, 6,386 CDS rows and 6,027 CDS groups. Of these, 5,974 matched, 47 had ribosomal-slippage exceptions and six lacked protein IDs. The 282 accepted multipart CDS include 149 on the plus strand and 133 on the minus strand; 5,955 matched proteins use code 1 and 19 use code 3. The separate yeast checker uses only the Python standard library. All supplied raw NCBI files were retained with their original MD5/SHA-256 provenance. Reference agreement is not experimental confirmation of gene models.

## Reproduction

Unpack the code/evidence package, then the private input package in the same parent directory. The source distribution alone is sufficient for ordinary distributed tests, but does not contain the large validation inputs.

```bash
python -m venv .venv
.venv/bin/python -m pip install -e '.[bam,validation,test]' build
.venv/bin/python -m pytest -q
# If raw public prefixes are absent:
.venv/bin/python validation/fetch_continuation_reads.py
# Use the recorded minimap2 version or explicitly record any change:
.venv/bin/python validation/prepare_continuation_alignments.py --minimap2 /path/to/minimap2
.venv/bin/python validation/validate_continuation_reads.py
.venv/bin/python validation/validate_refseq_full_v060.py --out validation/continuation_20261014/ecoli_refseq.json
.venv/bin/python validation/final_euk_20261014/scripts/independent_check.py
.venv/bin/python validation/final_euk_20261014/scripts/check_negative_controls.py
.venv/bin/python -m build
.venv/bin/python validation/validate_clean_install.py --out /new/empty/check_directory
```

The full yeast command and download procedure are in `validation/final_euk_20261014/README.md`. The checker requires the tool annotation JSON, so rerun that documented command before the independent checker when inputs or code change. Current tests require optional Medaka fixtures to avoid the four declared skips; obtain them with `validation/fetch_public_medaka.py` under upstream terms. Exact dependency versions, code/input hashes, command logs and the final artifact hashes accompany the package. Hosted CI and other operating systems were not executed here.

## Primary sources

- BAM/BGZF format and EOF: https://samtools.github.io/hts-specs/SAMv1.pdf
- CRAM 3.0/3.1 format and EOF: https://samtools.github.io/hts-specs/CRAMv3.pdf
- CRAM 2.1: https://samtools.github.io/hts-specs/CRAMv2.1.pdf
- pysam API: https://pysam.readthedocs.io/en/stable/api.html
- Public benchmark and run mapping: https://github.com/gbouras13/depth_vs_polishing_analysis
- NCBI yeast reference: https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/
