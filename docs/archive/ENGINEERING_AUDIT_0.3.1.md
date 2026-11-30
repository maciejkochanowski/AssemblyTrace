# AssemblyTrace 0.3.1 — critical engineering review

This review is based on reading the actual 0.3.0 source distribution, writing failing regression tests, implementing targeted repairs, and rerunning the test suite. It is **not** an independent validation of all scientific capabilities.

## Confirmed defects and implemented repairs

| Severity | Defect in 0.3.0 | Consequence | Repair in 0.3.1 |
|---|---|---|---|
| Critical | Snapshot manifest with matching hashes could produce `pass_with_scope_limits` | A historical QC relationship appeared certified despite no execution evidence | Require `review` unless input binding is verifiably attested; report unverified generation |
| High | Missing provenance artifacts were not added to release issues | Incomplete result sets could be treated as release-ready | Missing artifact now raises `PROVENANCE_ARTIFACT_MISSING` warning |
| High | Empty MD5 manifest could pass without verifying any file | False impression of checksum completeness | Explicit `EMPTY_CHECKSUM_MANIFEST` warning |
| High | GFF3 Parent existence was checked without genomic containment or contig/strand consistency | Wrong transcript/gene coordinates were missed | Check parent contig, strand and child interval |
| High | Duplicate CDS FASTA identifiers were overwritten; unlinked FAA sequences were silently ignored | False or incomplete sequence concordance | Reject duplicate identifiers, report unmatched FAA as not evaluable |
| High | SAM alignment `@SQ` could disagree with the supplied reference while SNV evidence remained `verified_reference` | Potentially misleading allele support | Validate `@SQ` contig lengths, suppress counts when absent/mismatched; do not claim reference identity from lengths |
| High | Equal-length contigs with compensating indels produced many false positional SNV calls | Spurious polishing changes | Require alignment for >1 difference unless user explicitly opts into a collinearity assumption |
| Medium | `capture-run(cwd=...)` resolved relative output paths against the calling process directory | False missing-artifact errors and incorrect manifests | Resolve assembly and artifacts under the execution directory |
| Medium | `capture-run` method implied that an arbitrary successful command used the supplied FASTA | Unwarranted provenance confidence | Record `input_binding=not_verified` and an explicit caveat |
| Medium | Identity mappings lacked strand orientation and could give ambiguous ID crosswalks when headers were duplicated | Misleading rename mapping | Report orientation and withhold unique ID crosswalks when identifiers collide |
| Medium | Release CLI returned exit code 0 for review status without a strict option | CI could silently accept unresolved release evidence | Added `--fail-on-review` (exit 3) |
| Low | SHA-256 of each input file was computed twice in `compare` | Unnecessary disk I/O | Hash each file once |
| Medium | User-facing CLI could emit a full traceback on missing inputs | Difficult to interpret failures in pipelines | Clean error message and exit code 2 |
| Medium | A single release status hid the difference between locally consistent files and unproven provenance | Users could not distinguish a clean local audit from an attested release | Added separate `local_consistency_status` and `evaluated_components` |
| High | `next_actions` accessed a missing `status` key when a real GFF3 was supplied | Complete annotation-enabled release audit crashed | Added safe status handling and a regression test using real example file combinations |
| Medium | Corrupted gzip annotation could raise an uncaught EOFError | Abrupt CLI failure instead of auditable issue | Convert to `ANNOTATION_PARSE_FAILED` |

## Evidence semantics

- `hash_verified` means a file matches a user-supplied manifest, **not** that the report was generated from the nominated FASTA.
- `compatible_only` means that selected exact numerical statistics agree; not authenticated provenance.
- `review` means no detected hard error, but some relationship or input remains unverified.
- `fail` means a detected error or incompatible evidence.
- `pass_with_scope_limits` is reserved for a future provenance mode with demonstrably verified input binding; the current unsigned snapshot/captured-execution modes do not claim it.
- No data are imputed for missing files. Missing evidence is never interpreted as a biological zero.

## Remaining limitations / not fixed in this patch

1. **Full QC provenance:** a general command cannot be proven to consume an input merely because a path appears in argv. The current manifest is unsigned and has no trusted execution sandbox or cryptographic attestation. Historical BUSCO/QUAST provenance remains fundamentally underidentified.
2. **Full reference identity:** SAM/BAM @SQ lengths can exclude obvious mismatches, but matching names and lengths are insufficient to prove the exact reference sequence. Full M5 checksums or trusted aligner provenance are needed.
3. **Read Evidence:** indels, mate-overlap deduplication, alignment bias, duplicate/UMI-aware molecule counting, and real BAM/CRAM validation remain outstanding. Counts are not independent biological replicates.
4. **Change Impact:** complex rearrangements, split/merged contigs, reverse-strand PAF and transcript-aware functional consequences require external alignment and additional implementation.
5. **Annotation Integrity:** alternate genetic codes, complex isoforms, partial CDS, multi-parent CDS, GFF3 embedded FASTA and semantic feature ontology checks need wider independent testing. Existing checks are not a complete GFF3 validator.
6. **QC format coverage:** BUSCO JSON is only syntactically checked; QUAST filtered metrics are not automatically comparable to unfiltered FASTA. Matching QC metrics cannot prove source identity.
7. **Release policy:** this is not a complete NCBI/ENA/Zenodo submission validator. A future configurable release profile is needed to distinguish optional from mandatory artifacts for a specific publication.
8. **Portability:** manifests contain absolute paths and lack relocatable URI resolution. Package has no signed provenance graph or RO-Crate export.
9. **JOSS:** no public development history, independent review, or demonstrated scientific novelty was established by this patch.

## Decision

This patch reduces material false-positive audit outcomes without claiming to have solved the scientific identification problem. Do not use the tool to certify historical QC lineage or interpret unaligned positional differences as true polishing SNVs.
