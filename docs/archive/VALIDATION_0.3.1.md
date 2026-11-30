# AssemblyTrace 0.3.1 — executed validation

Date: 2026-10-08. Environment: Linux x86_64, CPython 3.13.5.

## Checks executed

1. Baseline source audit of 0.3.0: 36/36 original tests passed; failures were discovered by additional adversarial tests rather than the original suite.
2. Test-first repair: 23 new adversarial regression tests written and observed to fail for newly discovered defects before implementation (one pre-existing GFF3 embedded FASTA test already passed). 60/60 total tests passed after repairs.
3. Python `coverage` branch-independent statement coverage: see below; no claim of branch or mutation coverage.
4. Source wheel build and installation into a fresh isolated virtual environment; installed CLI smoke tested.
5. Synthetic real-scale identity benchmark with 5,934 contigs and 140,339,100 bases, with renamed headers. Both baseline and hardened tools returned sequence-equivalent and 5,934 unique mappings.
6. Installed-CLI smoke test with actual GFF3, FAA, QUAST and BUSCO fixture files; this test exposed and fixed a `KeyError` in actionable report generation that had escaped the earlier suite.
7. Negative tests: missing files, truncated gzip, duplicate IDs, invalid GFF parent relationships, unlinked FAA, empty checksum manifest, missing provenance artifacts, incompatible/missing SAM @SQ, compensating indel example, CLI strict review exit status.

## Test result

```text
60 passed (pytest)
Statement coverage: 84% (coverage.py)
```

Statement coverage does **not** establish scientific correctness. No third-party independent code review was performed.

## Synthetic benchmark (single run each, not a controlled performance study)

| Version | Dataset | Wall time | Peak RSS |
|---|---|---:|---:|
| 0.3.0 baseline | 5,934 synthetic contigs; 140,339,100 bp | 7.64 s | 112,020 KiB |
| 0.3.1 hardened | same dataset | 4.29 s | 113,832 KiB |

Difference in wall time is a **single observed difference**, not a stable speedup estimate; CPU caches, disk state, and process scheduling were not controlled. Both outputs agreed on identity and contig mapping counts. The synthetic benchmark is not a biological validation of polishing or read evidence.

## How to reproduce

```bash
python -m pip install -e '.[test]'
python -m pytest -q
coverage run --source=assemblytrace -m pytest
coverage report -m
python -m pip wheel . --no-deps -w dist
python -m assemblytrace --version
assemblytrace release-check --assembly examples/assembly_before.fa \
  --out-dir example_report --fail-on-review
# Expected: exit code 3 (review), not 0, when provenance is unverified
```

## Scope of validation

- Verified: deterministic FASTA identity behavior, duplicate multiplicity and identifier ambiguity, reverse complement and palindromic orientation, basic GFF3 containment/phase and exact CDS/FAA matching, QC compatibility semantics, checksum handling, provenance hash consistency, synthetic SAM SNV counts and reference header-length guards.
- Not verified: real ONT/Illumina BAM/CRAM behavior (`pysam` was not installed), variant truth-set sensitivity/specificity, indel read support, full reference hash matching for BAM, independent genome polishing comparisons, large-scale GFF3 interoperability, real NCBI/ENA submission acceptance.
- The **previous** AssemblyTrace 0.3.0 validation report recorded a real *Pseudoterranova decipiens* assembly audit (5,911 contigs; 140,110,440 bp; N50 44,049 bp). The original 140 MB biological FASTA was not available in the local runtime for this hardening pass, so those measurements were **not rerun** with 0.3.1.

## Go/no-go

- GO: local testing, reproducibility work, conservative audits with human review, public development as a research prototype.
- NO-GO: claiming fully authenticated historical QC provenance, validated variant calling, certified release acceptance by NCBI/ENA, or immediate JOSS submission eligibility without its separate public development history and review criteria.
