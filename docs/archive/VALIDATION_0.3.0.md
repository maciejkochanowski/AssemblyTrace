# Validation record — AssemblyTrace 0.3.0 (2026-10-07)

## Test methods

- `pytest` tests covering all six modules, including regression cases, malformed FASTA/GFF3/PAF, missingness, duplicate contigs, reverse complements, CDS phase and translation, synthetic SAM read counts, checksums and QC incompatibility.
- Seeded metamorphic test of identity invariance under reordering, renaming, reverse complement and duplicate multiplicity.
- 100 deterministic controlled single-base changes, each checked for exact 1-based coordinate and one detected SNV.
- Real-data audit of *Pseudoterranova decipiens* assembly and comparison against an existing BUSCO 5.5.0 text report.
- Independent contig count, total length and N50 using `awk` and `sort`; independent raw SHA-256 with `sha256sum`.
- Real-scale header-renaming metamorphic experiment (not a biological polishing comparison).
- Installed CLI smoke tests and source wheel build.

## Real data

Source: `Pseudoterranova_decipiens_genome.fasta.txt`, 140,162,532 bytes, from the user's research files. **The biological FASTA is not included in this software distribution.**

| Metric | AssemblyTrace | Independent computation | BUSCO 5.5.0 report |
|---|---:|---:|---:|
| Contigs | 5,911 | 5,911 | 5,911 |
| Total bases | 140,110,440 | 140,110,440 | 140,110,440 |
| N50 | 44,049 bp | 44,049 bp | 44 KB (rounded; not compared exactly) |

Raw file SHA-256: `7145b85080ab6d5895d2ef4405b0ec8032d3677d3816c24a9283bef622df3ae4`.

The BUSCO report has exact count and total-length agreement, classified as `compatible_only`. **The historical provenance of the BUSCO report was not authenticated.**

### Performance — single observations, not a comparative benchmark

| Workload | Wall time | Peak resident memory |
|---|---:|---:|
| Full 140.1 Mb assembly + BUSCO text release audit | 2.28 s | 96,172 KB |
| Real-scale assembly vs identical sequences with 5,911 renamed headers | 7.72 s | 108,204 KB |

For the renamed-header test, the result was `sequence_equivalent=true`, `byte_identical=false`, 5,911 unique mappings, 0 ambiguous groups and 0 unmatched groups. This does not validate SNV calling or polishing effects on the biological sample.

## What has NOT been validated

- No full biological before/after polishing pair was available for an empirical SNV/indel sensitivity analysis.
- No real mapped ONT/Illumina SAM/BAM/CRAM was available for independent read-evidence validation; synthetic SAM controls were used.
- Optional BAM/CRAM `pysam` path was not executed in this environment.
- No independent external dataset, aligner benchmark or JOSS peer review has been completed.
- No uncertainty coverage or biological truth-set validation has been claimed.

## Reproduce

```bash
python -m pip install -e '.[test]'
pytest -q
coverage run --source=assemblytrace -m pytest
coverage report -m
assemblytrace release-check --assembly path/to/Pseudoterranova_decipiens_genome.fasta.txt \
  --busco path/to/BUSCO_summary.txt --out-dir audit_real
```

The full-genome FASTA and original BUSCO report must be supplied separately. Tests and synthetic examples are bundled with the source distribution.
