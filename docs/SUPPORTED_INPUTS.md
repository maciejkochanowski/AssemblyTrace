# Supported inputs and result contract

This is the interface contract of the artefact layer, interpreted alongside [DESIGN.md](DESIGN.md); the acceptance matrix and execution records of version 1.0.0 are in [archive/](archive/). A supported format does not imply support for every producer-specific convention.

## Shared conventions

DNA FASTA accepts plain text or gzip by `.gz` suffix, case-normalized `ACGTRYMKBDHVN`, multiline sequence and nonempty headers/records. It rejects invalid symbols, sequence before a header and empty records. Coordinate operations use the first whitespace-delimited header token as the ID; duplicate IDs cannot define an unambiguous coordinate system. Identity can retain duplicate IDs while withholding unique ID crosswalks. An empty assembly is an error.

| Coordinate field | Contract |
|---|---|
| GFF3 `start`, `end` | 1-based closed intervals on the supplied assembly. |
| PAF input target/query spans | 0-based half-open, per PAF. The target is the before/reference assembly; reverse query sequence is oriented before validation. |
| SNV `ref_pos` | 1-based position of the substituted reference base. |
| DEL `ref_pos` | 1-based first deleted base; `ref` is the deleted sequence and `alt` is empty. |
| INS `ref_pos` | Number of reference bases preceding the insertion; anchor 0 means before the first base, anchor contig length means after the last base. `ref` is empty. |
| Normalization `equivalent_start`, `equivalent_end` | Inclusive equivalent anchors/starts under the same INS/DEL convention, not a deleted interval. |
| SAM input `POS` | 1-based leftmost alignment coordinate; CIGAR determines consumed reference/query bases. |

Variant JSON for `normalize-indels` accepts a list or an object with a `variants` list. Every record requires nonempty string `type` and `contig`, string `ref` and `alt`, and integer `ref_pos` (not boolean), >=1 except INS allows 0. Extra fields are retained. Structural errors are controlled CLI failures. Unsupported biological representations are explicit non-evaluation; reference-dependent bounds and alleles are checked when reference data are available. A VCF file is not accepted directly: convert anchored VCF alleles to this unanchored convention first.

## Identity Engine

- **Input:** two DNA FASTAs, including gzip and ambiguous DNA symbols.
- **Required data:** nonempty parsed assemblies. Names and record order are not identity criteria.
- **Unit/output:** canonical linear contig sequence multiset, preserving copy counts; raw file SHA-256 and normalized multiset fingerprints are separate. `groups` reports counts and duplicate ambiguity; `unique_one_to_one_mappings` requires unique sequences and unique first-token IDs. Relative orientation is forward, reverse, or palindromically ambiguous.
- **Errors:** unreadable/malformed/empty FASTA. Duplicate IDs are reported, not discarded.
- **Unresolved/boundary:** repeated sequences do not establish unique pairings; palindromes do not resolve orientation. Circular rotation, scaffolding and biological sample identity are outside scope.

## Provenance Resolver

- **Input:** DNA assembly, explicit artifact files and `assemblytrace.provenance.v1` JSON; `capture-run` additionally takes an argv command. `resolve` optionally overrides the current assembly path.
- **Required data:** manifests use only `snapshot_only` or `captured_execution`. Schema, field types, SHA-256 format, nonnegative sizes, assembly record/fingerprint, artifact array, creation/limitation text and command key are validated; captured commands must be nonempty argv. See [DESIGN.md](DESIGN.md) for the exact v1 record requirements.
- **Unit/output:** one file-byte digest check per listed assembly/artifact. Resolution exposes recorded path/hash/size and observed hash, `hash_verified`, `conflict`, or `unknown` with a reason. `assembly_fingerprint` is normalized sequence identity metadata; file SHA-256 remains the byte consistency test.
- **Errors:** unsupported schema/method, malformed records, inaccessible nominated capture inputs, failed command, changed assembly, missing outputs, unchanged preexisting nominated artifact, or unsafe input/output aliases. `capture-run` runs with `shell=False`; API `cwd` controls relative paths (CLI uses the current directory).
- **Unresolved/boundary:** a missing file during resolution is `unknown`; a snapshot is `unverified_generation`. Captured execution is `execution_captured_input_binding_unverified`. All supported records retain `input_binding=not_verified`, including legacy v1 records lacking that key. There is no authenticated historical input-binding mechanism. External commands are not sandboxed.

## Release Guardian

- **Input:** assembly FASTA; optional GFF3/FAA/CDS, QUAST TSV/text, BUSCO text/JSON, v1 provenance manifest, GNU md5sum inventory and explicit expected paths. API arguments remain `audit_release(assembly, *, gff=None, faa=None, cds=None, quast=None, busco=None, manifest=None, checksums=None, expected=())`.
- **Required data:** the assembly is always required. Explicitly supplied missing paths and `--expect` missing paths are errors; omitted optional inputs remain unassessed. FAA/CDS need GFF to establish an annotation crosswalk. Project discovery selects unique filename-pattern candidates, skips hidden/symlink paths, is bounded to 5000 files and errors on ambiguity. Explicit paths avoid producer filename assumptions.
- **Unit/output:** requested components and exact compared metrics, with raw assembly contig count, total bp, N50 and SHA-256. `components` separates `requested`, `present`, `parsed`, `evaluated`, `checks`, `reason`, and applicable `manifest_coverage`. A report is covered only by a matching manifest path and its hash result. A zero-feature GFF can be present and parsed while remaining not evaluated (`no_annotation_features`). JSON is `assemblytrace.release.v1`; `audit.json`, `issues.tsv` and escaped `report.html` share `run_id` and `created_utc`.
- **Errors:** invalid assembly/annotation/inventory, missing requested file, mismatching supported metric, hash conflict or unsafe output. `local_consistency_status=fail` and overall `status=fail` reflect errors. Invalid inventories whose nominated input paths cannot be determined block CLI report publication.
- **Unresolved/boundary:** a parsed report with no compared metric is not evaluated. Clean local consistency can be `pass` while overall status is `review`; current manifest types cannot remove unauthenticated provenance. No inferred organism-specific complete-project requirement or archive certification is provided. CLI fail is 2; review is 0 by default or 3 under `--fail-on-review`. Other audit commands emit descriptive results; a mismatch in their JSON does not itself make the CLI exit nonzero.

### Exact QC metric variants

| Input | Compared fields | Explicit exclusions |
|---|---|---|
| QUAST TSV with one assembly value column | `# contigs (>= 0 bp)` -> contigs; `Total length (>= 0 bp)` -> total bp | Bare `# contigs`, `Total length` and `N50` are filter-dependent in this layout. |
| Simple QUAST-like two-column TSV without either `# contigs` label | Also `Number of contigs`, `Total length`, `N50` -> raw assembly statistics | This explicit simplified layout is not a claim of every QUAST version/threshold. |
| BUSCO text, tab-separated value then label | Exact integer `Number of contigs`, `Total length` | Completeness scores are not recomputed; scaffold counts and rounded/filtered N50 are excluded. |
| BUSCO JSON object | Same exact labels directly in object-valued `results`, `assembly_stats` or `assembly_statistics` | Arbitrary nested keys are not searched. Malformed JSON or non-object supported sections fail. |

All compared metrics require exact nonnegative integer values (commas permitted). Duplicate labels, unsupported metrics, invalid integers, unknown filtering, and QUAST multiple assembly columns are skipped with explicit reasons. `checked_metrics` includes source label, field, reported and calculated values; `skipped_metrics` includes each skipped label/reason and absent supported metrics. Agreement is `compatible_only`; any compared mismatch is `conflict`; zero comparable metrics is `unknown`.

MD5 inventories accept GNU `digest  filename` or `digest *filename` lines, ignore blank/comment lines, and reject duplicate names, malformed lines and paths escaping the inventory directory. Missing/mismatching listed files are errors; an empty inventory is not completed validation. MD5 checks declared integrity rather than authenticity.

## Annotation Integrity

- **Input:** DNA FASTA, plain/gzip GFF3 with nine tab-separated fields and `key=value` attributes; optional plain/gzip protein FAA and DNA CDS FASTA. Percent-encoded identifiers and literal multi-Parent separators are handled separately. Parsing stops before embedded FASTA.
- **Required data:** known contig IDs, valid bounds/strand, CDS phase 0/1/2, consistent feature IDs and parent relationships. Repeated IDs are permitted only for a consistent multipart CDS with distinct segments. Parent and child must agree on contig, strand and containment where specified.
- **Unit/output:** GFF feature rows and issue codes; protein groups linked by exact `protein_id` to first-token FAA IDs; nucleotide CDS groups linked by exact Parent ID. Multipart segments are ordered by transcriptional strand; phase continuity is checked. Complete unambiguous mapped CDS use Biopython-supported NCBI `transl_table` codes (default 1), with valid alternative start methionine and terminal stop removal. Counts distinguish `matched`, `mismatched`, `not_evaluable`, reasons and unmatched FAA IDs.
- **Errors:** malformed GFF/FASTA, duplicate protein/CDS FASTA IDs, invalid coordinates, missing parents, incompatible ID reuse/parent relations, inconsistent phases and translated or CDS sequence disagreement. Standalone `annotation` reports biological issues in JSON; release auditing translates them to release errors.
- **Unresolved/boundary:** missing `protein_id`/FAA links, partial ranges, nonzero initial phase, special translation exceptions, pseudogenes, unsupported/inconsistent tables and ambiguous sequence are not protein matches. Missing-ID CDS are counted once by ID, otherwise Parent/contig/strand, otherwise individually by row. Invalid annotation segments exclude the entire corresponding CDS nucleotide comparison as well as protein comparison. No arbitrary isoform inference, RNA editing, origin-spanning support or functional validation. Concordance denominator is matched plus mismatched, with exclusions shown separately.

## Change Impact

- **Input:** two DNA FASTAs for direct comparison; or plain/gzip PAF with minimap2 `cs:Z:` tags, optionally both before/after FASTAs and GFF3; or variant JSON/reference FASTA for normalization.
- **Required data:** unique coordinate IDs. Direct comparison first matches canonical exact content globally, retaining multiplicity and ambiguity. Remaining same-name, same-length sequences permit one positional SNV; `--assume-collinear` explicitly enables multiple positional calls. PAF requires valid spans, MAPQ >=20 by default (255 excluded), a supported `cs` encoding and one qualifying alignment per query. Explicit `tp:A:S` records are rejected; missing or other `tp` values do not independently certify primary status. `--before` and `--after` must be supplied together for sequence validation.
- **Unit/output:** before/reference SNV/INS/DEL events with the shared coordinate conventions, `unresolved` records and source/validation metadata. Both forward and reverse query strands are supported. Supplied FASTAs verify target length, query length, oriented sequence and cs target/query consumption. Optional GFF adds coding overlap and possible frameshift/in-frame categories without replacing base result metadata. Normalization preserves original alleles/coordinates and returns normalized variants plus explicit unresolved records.
- **Errors:** malformed FASTA/PAF numeric fields, invalid coordinate ranges, duplicate reference IDs, malformed variant JSON or incomplete FASTA pair.
- **Unresolved/boundary:** unmatched/ambiguous contigs, multiple direct differences without collinearity, low-MAPQ/secondary/multiple-query hits, missing or unsupported cs, intron cs, sequence mismatch and span mismatch. PAF checks do not prove mapper accuracy, target-wide uniqueness or biological event truth. Repeat normalization is bounded to 4096 shifts; unsupported non-indel records pass through with normalization `not_applicable`, rather than being certified variants.

## Validation entry points

The validation of the project layer (data, development and held-out sets, metrics) is in [VALIDATION_PROTOCOL.md](VALIDATION_PROTOCOL.md) and [SPECIFICATION.md](SPECIFICATION.md). The release-acceptance runners of version 1.0.0 and their records are kept in [archive/](archive/).

## October 2026 repair contract (version 1.0.0)

Comparison APIs reject each zero-record FASTA with `ValueError` containing `No FASTA records` and its path. CLI `changes`/`paf-changes` return 2, create no new result and retain an existing report with a warning. PAF without FASTAs remains available with sequence validation not evaluated.

Translation and supplied FAA independently omit at most one terminal `*`, exactly once. Different normalized sequences are mismatches; equal sequences retaining a STOP are `not_evaluable` with reason `unexpected_internal_stop`. Partial/pseudo/translation-exception exclusions remain. Tests cover gzip, each empty input position, both strands, multipart phases, alternative starts and codes 1/4/11.

The validation-only strict RefSeq oracle has its own GFF reader and uses `cds=True`; it never imports the auditor's parser or STOP helper. It shares Biopython, which limits backend independence. A strict exclusion need not equal an auditor mismatch. Every acceptance tier requires all eleven post-audit cases. The sdist README validator checks citation, source and wheel/installed versions.

Final archive results are in the dated external acceptance report. Historical runs retain their dates and do not certify later builds. Full project FAA, original QUAST and authenticated historical input binding remain separate material gaps when unavailable. Valid `review` is an audit result for insufficient provenance. No genotype truth, experimental gene function or unknown genome-error sensitivity is established.
