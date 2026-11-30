# Repairs — AssemblyTrace 1.0.0, 2026-10-16

VAL-01 and VAL-02 are corrected in this source. Earlier 1.0.0 archives retain these defects; identify the corrected build by the delivery SHA-256.

Comparison APIs reject each zero-record FASTA with `ValueError` containing `No FASTA records` and its path. CLI `changes`/`paf-changes` return 2, create no new result and retain an existing report with a warning. PAF without FASTAs remains available with sequence validation not evaluated.

Translation and supplied FAA independently omit at most one terminal `*`, exactly once. Different normalized sequences are mismatches; equal sequences retaining a STOP are `not_evaluable` with reason `unexpected_internal_stop`. Partial/pseudo/translation-exception exclusions remain. Tests cover gzip, each empty input position, both strands, multipart phases, alternative starts and codes 1/4/11.

The validation-only strict RefSeq oracle has its own GFF reader and uses `cds=True`; it never imports the auditor's parser or STOP helper. It shares Biopython, which limits backend independence. A strict exclusion need not equal an auditor mismatch. Every acceptance tier requires all eleven post-audit cases. The sdist README validator checks citation, source and wheel/installed versions.

Final archive results are in the dated external acceptance report. Historical runs retain their dates and do not certify later builds. Full project FAA, original QUAST and authenticated historical input binding remain separate material gaps when unavailable. Valid `review` is an audit result for insufficient provenance. No genotype truth, experimental gene function or unknown genome-error sensitivity is established.

## Historical discovery before repair

The following is the retained pre-repair audit, including its 8/11 result.

# Known issues confirmed on 2026-10-16 — version 1.0.0

The original JSON distribution defect is corrected. Additional review found two implementation gaps not covered by the 345-test suite. The suite passing does not close these gaps. Version 1.0.0 is retained by explicit author instruction.

## VAL-01: zero-record inputs to direct changes

`changes` accepts two empty/whitespace-only FASTAs and returns code 0, no variants and no unresolved records. `identity` rejects the same zero-record inputs. A successful empty comparison does not establish that valid genome files were checked. Cause: `change._unique_records` lacks the record-count guard used by `core._fingerprint`.

Until corrected, validate that both direct-comparison FASTAs contain records. Desired acceptance: controlled rejection without publishing a new successful comparison. This is an input-validation defect, not missing genotype truth.

## VAL-02: repeated terminal STOP characters can conceal discordance

Both `annotation._translate` and FAA loading use `rstrip('*')`, which removes every consecutive terminal STOP character. For example, `ATGTAATAA` under table 11 translates to `M**`; after omitting one terminal STOP it is `M*`, yet the tool reports a match with FAA `M`. Similarly, FAA `MK**` can match a translation ending `MK*`. Removing one conventional terminal marker must not silently erase additional STOP characters.

Until corrected, inspect consecutive terminal stops in CDS translations and FAA records separately. Desired acceptance: no concordance match for these examples; a mismatch, explicit exclusion, or controlled input error is acceptable. Conventional single terminal markers and documented genetic codes must continue to work.

## Reproduction

With the installed package, from an unpacked sdist:

```bash
python validation/review_practical_20261016.py --out /new/review-directory
```

Expected current outcome: `COUNTEREXAMPLES_FOUND`, 8 passed / 11 cases, three failed cases caused by the two issues. The process returns 1. Inputs are small synthetic controls. The review does not modify the auditor or existing project files.

These are confirmed defects awaiting implementation work. No general biological gene-function or genome-error detector is implied by the proposed corrections. Current full-project and matched-read evidence from 2026-10-15 remains historical; the corrected build is distinguished by SHA-256, without relabelling those executions.
