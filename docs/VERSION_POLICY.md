# Version policy

The source is version **1.1.0**, which follows the audited repair 1.0.1 with a
clearer HTML report. A change to released behavior requires
a new package version; different source trees are not distributed as
interchangeable builds of `1.0.0`. The source commit, actual source digest,
environment and SHA-256 hashes of distribution files identify the evaluated
build. A dirty checkout is additionally identified by its changed file bytes.

Sequence-collection digests identify biological sequence inputs, not the
software release. Package metadata does not by itself mean a build has been
published to a package index or assigned an archival DOI. An archive identifier
is recorded only after an actual deposit exists.

Historical tags, source bundles, validation results and records in
`docs/archive` retain their original identities and dates. Repaired-code
results use a separate run directory and execution manifest. Historical
results are not relabelled as results of the repaired implementation.
