# Design

AssemblyTrace has two layers. The project layer (`scan`, `diff`, `lift`,
`seqcol`, `verify`) works on the versions of an assembly and the files made
from them. The artefact layer keeps the single-file checks of earlier
releases (`identity`, `annotation`, `changes`, `paf-changes`,
`normalize-indels`, `release-check`, provenance manifests); their
contracts are in [SUPPORTED_INPUTS.md](SUPPORTED_INPUTS.md). The methods
and their parameters are in [SCIENTIFIC_METHODS.md](SCIENTIFIC_METHODS.md).

## Project layer

| Module | Responsibility |
|---|---|
| `scan.py` | walk the directory, classify files by extension and content, compute descriptors (seqcol digests, per-contig MD5, header names, lengths, M5 and @PG lines, QC statistics), cache them by content under `.assemblytrace/cache` |
| `seqcol.py` | GA4GH refget seqcol digests, comparison and relation naming |
| `sparsediff.py` | alignment-free diff of versions of one assembly, left-aligned events, replaced stretches, liftover, reversal of an event list |
| `versions.py` | group FASTA files into versions, pair contigs across versions, diff every pair, infer the lineage (declared, recorded, inferred) |
| `attribute.py` | reference-bound evidence per artefact, grouped and bounded, with goodness of fit |
| `claims.py` | commands from workflow records, declared versus observed provenance, derivation links and their joint attribution |
| `inventory.py` | integrity of every file, stage coverage per version, reference indexes against the FASTA beside them |
| `curation.py` | VCF of the changes and BED tracks per transition |
| `lift.py` | exact transfer of GFF3/GTF, BED and VCF between versions |
| `prov.py` | W3C PROV-JSON, detached RO-Crate 1.2 with a Process Run Crate action, lockfile and `verify` |
| `report.py` | self-contained HTML report |
| `project.py` | the driver: scan, graph, attribution, change tracks, control, verdict, outputs |

## Evidence

Provenance (which version a file was made from) is answered only from
evidence that depends on the reference: headers, coordinates, REF alleles,
translated proteins and statistics. Sequencing reads carry the sample's
alleles whichever version they were aligned to, so read sequences are never
scored; an alignment contributes through its header and MD tags.

## Data flow of `scan`

1. Scan and classify files; read descriptors from the cache when unchanged.
2. Group assemblies into versions; diff every pair; infer the lineage and the latest version.
3. Attribute every version-bound file.
4. Write the changes VCF and BED tracks of every lineage transition.
5. Check the project's control: file integrity, workflow claims against content, derivation chains, reference indexes, read pairs and QC reports, stage coverage.
6. Write the report, tables, PROV-JSON, RO-Crate and lockfile.

The verdict concerns provenance and integrity: `fail` when a version-bound
file decisively belongs to an earlier version than a declared or recorded
release, a workflow record is contradicted by content, a derivation chain is
broken, an index serves an older sequence or a file is corrupt; `review` when
attribution is undecided, missing, inconsistent or conflicting, the latest
version was only inferred or is ambiguous, or a chain is possibly broken;
otherwise `pass`.

## Output safety

Every command checks that its outputs alias none of its inputs, including
through links, and publishes files atomically. Multi-file bundles roll back
on ordinary write errors but are not crash-atomic.
