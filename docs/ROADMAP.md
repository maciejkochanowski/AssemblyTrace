# Engineering scope and future work

The artefact-layer contract is [SUPPORTED_INPUTS.md](SUPPORTED_INPUTS.md), the specification and its evidence are [SPECIFICATION.md](SPECIFICATION.md) and [VALIDATION_PROTOCOL.md](VALIDATION_PROTOCOL.md); the acceptance matrix of version 1.0.0 is [archive/ACCEPTANCE_MATRIX_1.0.0.tsv](archive/ACCEPTANCE_MATRIX_1.0.0.tsv). Historical release milestones are in [../CHANGELOG.md](../CHANGELOG.md) and versioned validation archives.

The engineering readiness gate is consistent documented behavior, executed acceptance controls, clean package installation, reproducible evidence with named units/denominators, input preservation, and reviewed release artifacts. Native platform testing must be described according to executed logs. A 1.0.0 designation requires that gate; publication remains a separate action.

Future scope extensions include:

- Authenticated portable provenance and stronger program/input binding.
- Additional explicitly normalized BUSCO/QUAST version schemas and archive submission checks.
- Broad eukaryotic isoform, origin-spanning CDS and special translation support.
- Structural rearrangement detection, coordinate liftover and transcript-aware functional interpretation.
- Judging which version is right at each changed site with the reads (removed from this version; tag `v0.9-with-judge`), once curated truth genomes outside the development data are available for its validation.
- Broader species, libraries, full read runs and mapping pipelines for generalization studies.
- Native Windows/macOS and hosted CI evidence, public development/research-use history and author-led publication review.

Independent biological genotype truth is needed for a biological accuracy claim, not for completing the supported identity/provenance/consistency auditor. Human usability testing was excluded from the current task and is not represented as completed.
