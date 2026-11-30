# Specification: scope, contracts and validation evidence

AssemblyTrace compares versions of one assembly, assesses which supplied
versions are consistent with derived files, transfers coordinates and records
provenance. A likelihood-based attribution is evidence of compatibility, not
proof of the process that historically produced a file or of biological
correctness. Reported validation results apply to their recorded code commit,
input manifest and scoring rule.

## 1. Intended use

For laboratory projects, curation and release checks:

- identify assembly versions and content-equivalent renamed or reordered copies;
- describe sequence differences that can be independently checked by reconstruction;
- assess derived files against the supplied candidates and report incompatibility,
  conflict or insufficient evidence;
- move annotations through the same differences and report unresolved coordinates;
- export provenance records and a lockfile whose verification coverage is explicit.

## 2. Input and output contracts

| Input or operation | Contract |
|---|---|
| Assembly identity | Nucleotide FASTA, plain or compressed; seqcol identifies ordered names and sequences and groups equivalent content |
| Coordinate operations | Contig identifiers must be unique within each input; duplicate IDs are rejected before dict-based comparison or lifting |
| Known FASTA extensions | Empty or malformed data are reported as a format/integrity problem, not silently accepted as an unrelated file |
| Derived files | SAM/BAM/CRAM, VCF/BCF, GFF3/GTF, protein and CDS FASTA, BED, PAF, AGP, QC reports, contig tables and assembly subsets; available evidence depends on format and content |
| Project without an assembly | A complete controlled failure report, with `no_candidate_versions` for reference-bound attribution; no fabricated assignment |
| Output paths | Fixed and dynamic export targets are checked against inputs, including directory aliases; writing a report must not overwrite an input |
| Repeated API calls | Sequence loading reflects the current file content; a path alone is not an immutable sequence identity |
| Provenance export | Directed parent-child relations come from the version graph and are independent of pair ordering or file dates |

`scan.json` is the detailed result. HTML and TSV expose version and
content-class attribution separately. `scan-summary.json` is a compact
completion record. After path-safety checks it is first written as incomplete,
before exports are replaced; the completed form is published after every
other export. Failed repeated runs therefore cannot reuse an earlier complete
marker. A completed audit with a negative finding is distinct from a failed
process or a timeout.

## 3. Attribution contract

Evidence groups have bounded likelihoods. Their contamination mixture uses a
prior uniform over content classes and then over versions within a class.
The `best` and `leading` version fields rank total likelihoods. The version
Bayes factor is the likelihood ratio of the first two candidates; posterior
odds are not substituted for it. Equal likelihoods remain `undecided`, even
when unequal prior mass makes individual posterior probabilities differ.

`content_class_attribution` marginalizes likelihoods over the versions in a
class and sums their posterior probabilities. A class can be resolved while
its renamed versions remain indistinguishable. Copying candidates without
adding discriminatory evidence cannot create a strong version assignment.
Headers and other layout evidence can still distinguish versions that have
identical sequence content but different coordinate identifiers.

Confidence labels are conditional on the listed candidates and the model.
Layout-only or sparse content evidence is capped. Incompatibility and group
conflict override a positive attribution. A file from an omitted version can
remain indistinguishable from a listed one if it tests none of the differing
positions; absence detection is therefore not guaranteed.

## 4. Integrity verification contract

`verify` returns `pass` only if every pinned entry is verifiable and no
missing file, changed content or new assembly version is detected. Damaged or
unreadable pinned content is a failure. Missing digest information produces
`partial` unless another failure is already present. `fail` and `partial`
both return exit code 2; `pass` returns 0. The coverage fields report the
number of required and successfully verified pinned entries and their
fraction, which is null for an empty set.

For `scan`, exit code 2 can instead accompany a correctly completed audit
whose verdict is `fail`. Batch execution must record completion, process
exit code and audit verdict separately and use a new output directory per
run so that old output cannot be mistaken for new completion.

## 5. Evidence and independent units

The validation protocol records the code and role of each dataset at its
first use. A later rerun of inspected data is a regression assessment; equal
outputs do not restore held-out independence. Numerical tables and result
manifests are the sources of truth; this specification does not duplicate
publication tables that can become stale after a rerun.

| Function | Reference evidence | Unit and interpretation |
|---|---|---|
| Sequence identity | GA4GH compliance vectors and independent digest calculations | Deterministic conformance on the tested vectors |
| Exact differences | Independent reconstruction, reference-allele checks, simulated truth and real version pairs | Contigs and events within version pairs; projects cluster related pairs |
| Attribution | Known-source files, omitted-version controls, mixed files, class-copy invariance | Files describe operational outcomes; independent generalization is assessed by project or simulation seed |
| Annotation lift | Exact target-sequence checks, independently defined coordinate truth and comparisons on shared inputs | Features within assemblies; features are not independent biological replicates |
| Integrity and exports | Mutation, malformed-input, path-alias and cross-format consistency tests | Behavioral contracts, not estimates of error prevalence |

The historical freeze-12 reference scan of eight projects contains 480 file
assessments: 432 from listed versions and 48 from omitted versions. The
synthetic reference contains 11,360 records: 9,720 listed-version files,
1,620 omitted-version files and 20 mixed controls. These denominators are
separate. Later software changes require their own recorded execution and
must not silently relabel these reference results as new measurements.

## 6. Limits and behavior outside the validated range

The diff targets versions of one assembly, not arbitrary genomes from
different individuals or species. A stretch lacking a suitable anchor may
be represented as one replacement or remain unresolved; exact reconstruction
does not establish a unique evolutionary or biological explanation.
Polyploid and metagenomic use beyond the documented validation remains
unestablished. Annotation transfer does not re-predict damaged gene models.

Sequence similarity can identify nearby candidates but does not establish
which version is a parent. Genealogy follows recorded workflow relations and
explicit declarations; file dates are not evidence of biological ancestry.
An unresolved latest version is reported as ambiguous. A file without
informative evidence remains `no_evidence` or `undecided`, and a feature
without a single supported target interval remains unmapped.

Census results describe the selected, accessible and successfully assessed
deposits. Selection, missing references, resource limits and unverifiable
candidates must be reported. Verification of alerts alone does not estimate
sensitivity, and a missing external reference is not by itself a depositor
error. Large project reports and pairwise comparisons require explicit
resource accounting and bounded batch execution.
