# AssemblyTrace 0.3.2 — independent biological and engineering validation

**Date:** 2026-10-08. **Status:** executed research-prototype validation, not full biological or clinical qualification.

## Data provenance and independent reference

The study-specific FASTA files were obtained from the user's Google Drive folder `Pseudoterranova_genome` and a related genome analysis folder. These large FASTAs are not redistributed with this software. Their names are preserved in the reproducibility script and JSON results.

The independent reference comparator was Biopython `SeqIO.parse`, SHA-256 over uppercase contig sequences and multiset intersection, implemented separately from AssemblyTrace. This is independent code for exact sequence identity, **not** an independent sequence alignment or polishing truth set.

A separate public Illumina SAM excerpt was taken from `pysam-developers/pysam`, file `tests/pysam_data/example_aligned_pairs.sam`, Git blob `e6f9830b4549fd652916cf67fd5b3a67428118d0`, at https://github.com/pysam-developers/pysam/blob/master/tests/pysam_data/example_aligned_pairs.sam. The three alignment records are from the example NA12892 Illumina data, not *Pseudoterranova*. The excerpt preserves original read sequences, flags, coordinates, base qualities and MD tags.

## Real *Pseudoterranova* assembly comparison

| Comparison | Contigs | Total bases | Exact shared contigs (Biopython and AssemblyTrace) | Exact renamed pairs | Residual unmatched |
|---|---|---|---|---|---|
| `6polished.fasta` vs `Pseudoterranova_decipiensKO1.fasta` | 5,934 vs 5,934 | 140,318,848 vs 140,318,848 | **5,934** | 5,934 | 0 |
| `Pseudoterranova_decipiensKO1.fasta` vs `Pseudoterranova_decipiens_genome.fasta.txt` | 5,934 vs 5,911 | 140,318,848 vs 140,110,440 | **5,901** | 5,846 | 33 before + 10 after |

The first pair differs in headers, not the multiset of DNA sequences. The second pair has 5,901 exact shared sequences and 43 residual contig records. The software intentionally reports **zero verified variants** for this second pair because these residual records require alignment. Zero verified variants is not evidence of zero real sequence changes.

An exploratory 21-mer overlap analysis of the 43 residual contigs suggested high-containment candidates for nine of the ten post-processing contigs. This is **not** a validated liftover, not an inferred biological polishing mechanism, and not a substitute for a whole-genome aligner. See `residual_candidate_matches.json` in the validation results package.

## Real-derived mutation truth set

A reproducible random generator (seed `20261008`) introduced 400 controlled SNV, insertion and deletion events into 500-bp fragments drawn from a real *Pseudoterranova* contig. Every generated PAF `cs` string was checked against both corresponding FASTAs. Each returned variant was compared to the known injected event and independently applied to reconstruct the edited haplotype.

**400/400 trials passed**, including reverse-strand cases. These are **semi-synthetic**, not naturally occurring polishing changes. The tested distributions and sequence contexts are limited; this result does not establish sensitivity or specificity on genuine complex alignments or variant calls.

A further 100 forged `cs` allele strings were tested and rejected (100/100). This demonstrates fail-closed behavior for these particular malformed examples, not a general false-positive bound for all possible invalid alignments.

## Real Illumina alignment evidence

In three public NA12892 Illumina alignment records overlapping `chr22:16084151`, the independent MD tag `17A130` identifies reference base A in the third read, whose observed base is G (Phred 15). The other two reads have A (Phred 40 each). AssemblyTrace returned:

| Base-quality threshold | Reference A | Alternative G | Usable depth |
|---|---:|---:|---:|
| Q >= 0 | 2 | 1 | 3 |
| Q >= 20 | 2 | 0 | 2 |

This matches independent inspection of the three SAM records. No full human reference FASTA was supplied, so the program correctly labels reference identity `unverified_reference`. When a FASTA is supplied, the status `observed_reference_not_authenticated` explicitly distinguishes an allele check from authenticated alignment provenance. The sample is not an ONT validation and not a *Pseudoterranova* read-validation dataset.

## Engineering tests and negative controls

- Original suite plus adversarial tests: **74/74 passed** on Python 3.13.
- Statement coverage: **84%** across 971 executable statements, not branch or mutation coverage.
- Tests include renamed/reordered/reverse-complemented contigs, recycled identifiers, PAF forged alleles, reverse-strand PAF, zero usable depth, MAPQ 255, malformed SEQ/QUAL, malformed CIGAR, gzip SAM and real Illumina quality filtering.
- Missing alignment is `not_evaluated`, zero usable depth is `no_coverage`, reference mismatch is an error state. Missing data are never imputed as zero biological evidence.

## Outstanding validation and scientific limitations

1. **ONT evidence:** no genuine ONT BAM/SAM with a validated assembly-reference match was available in the connected materials. The user's ONT FASTQ files are in a Zenodo draft but are not aligned BAM/CRAM files accessible to this runtime. ONT support has not been independently validated.
2. **BAM/CRAM:** `pysam` could not be installed in the isolated environment (package index/network unavailable); the optional BAM/CRAM path was not executed. Passing SAM tests does not validate BAM/CRAM.
3. **Indel read support:** not implemented; indels remain `not_evaluated` rather than unsupported zero counts.
4. **Biological polishing truth:** no authenticated pair of before/after polishing assemblies with independent truth calls and mapped ONT/Illumina reads was available. The actual 43 residual contigs require alignment before variant or gene-effect claims.
5. **Alignment confidence:** even when PAF `cs` matches both FASTAs, mapping uniqueness, rearrangements, split/merged contigs and repetitive-region ambiguity are not established.
6. **Molecule-level counts:** paired-end overlap, PCR duplicates, UMIs and clonal/non-independent reads are not deduplicated; output units are alignment records.
7. **Full reference identity:** a matching SAM/BAM reference header name and length does not cryptographically prove the sequence reference.

## Reproducibility

```bash
python -m pip install -e '.[test,validation]'
python -m pytest -q
coverage run --source=assemblytrace -m pytest -q
coverage report -m
PYTHONPATH=src python validation/validate_real.py \
  --before Pseudoterranova_decipiensKO1.fasta \
  --after Pseudoterranova_decipiens_genome.fasta.txt \
  --control 6polished.fasta \
  --output independent_validation_results.json
```

The real FASTAs and raw sequencing reads are intentionally excluded from the source distribution; obtain them from the authorized project repository or published data DOI when available.

## Interpretation

**Supported:** exact-content reconciliation on real parasite assemblies, conservative unresolved classification, sequence-checked simple PAF events in real-derived controlled experiments, and SAM SNV counting on a small real Illumina excerpt.

**Not supported:** claims of genome-wide biological polishing variant accuracy, validated ONT/BAM/CRAM evidence, comprehensive indel support, or JOSS submission readiness.
