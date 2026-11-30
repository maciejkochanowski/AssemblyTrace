# Independent census verification protocol

## Protocol identity and interpretation

`census_verify.py` records `verification_protocol = 4.9-repair-20261111` on each output row. This revision changes the treatment of unknown candidates and the denominator of protein agreement. Results from the earlier verifier must remain labelled with their earlier implementation; the historical 70 `confirmed` rows do not become newly verified by a code change alone.

The verifier checks compatibility under the endpoints below. It does not establish the historical program execution or an error by the depositor. The main AssemblyTrace model and these checks use different evidence and thresholds; `not_confirmed` is therefore not automatically a false positive of the main model. Checking only flagged files also does not measure sensitivity among all deposited files.

## Candidate aggregation

For a file checked against candidates, the compatibility predicate is existential:

- At least one candidate is positively compatible: `not_confirmed`.
- No candidate is positively compatible, and at least one candidate is unknown: `unverifiable`.
- Every candidate was checked and all are incompatible: `confirmed`.
- There are no applicable candidates: `unverifiable`.

In particular, `[False, None]` is `unverifiable`, `[True, None]` is `not_confirmed`, and `[False, False]` is `confirmed`. An exception for one candidate does not discard a positive result for another. Tool execution failure, a missing output, invalid or duplicate FASTA identifiers, and insufficient coverage produce unknown evidence rather than a demonstrated mismatch.

### Reference discovery

Candidate discovery is also tri-state. Recognized `.fa`, `.fasta`, `.fna`, `.fas` and `.fsa` paths, optionally gzip-compressed, are parsed to the end before any molecule-type exclusion. Indexing and classification share one streaming pass and retain sequence lengths, observed symbols and a protein-specific residue count; whole sequences are not held in memory. Every record needs a unique nonempty identifier and a nonempty sequence. The nucleotide alphabet is the full IUPAC set `ACGTURYSWKMBDHVN`, case-insensitively. Sequence characters must be ASCII, and text decoding is strict UTF-8.

An unreadable path, missing symlink target, invalid gzip stream, decoding failure, malformed FASTA or unresolved alphabet remains an **unknown candidate**. In particular, one tested incompatible reference plus one unreadable `.fna.gz` cannot confirm absence. Errors beyond the former 200-line sniffing window also remain unknown. Each output row records `reference_discovery`, including all considered reference paths, classifications and reasons; failed compatibility checks identify the reference by its path within the deposit.

For a generic FASTA extension, clear protein content can be excluded only after a successful complete structural parse. The operational exclusion rule requires an amino-acid alphabet, at least two distinct letters from `EFILPQZJO`, and at least 10% of all residues from that protein-specific set. An explicitly nucleotide `.fna` or `.fsa` file with incompatible residues remains unknown even when it looks protein-like. An isolated `X` or an isolated unexpected residue in an otherwise nucleotide sequence is insufficient for protein exclusion.

This classification is a conservative file-discovery rule, not a validated probability of molecule type. A short peptide composed entirely of IUPAC nucleotide letters is indistinguishable from a nucleotide sequence by these data and is retained as a potential nucleotide reference. Conversely, a generic FASTA with substantial protein-specific content may be a mislabeled or corrupted nucleotide file; the logged exclusion criterion makes that remaining ambiguity explicit. Filename/content ambiguity cannot establish the biological identity of a file.

## Protein endpoint and bounds

Every candidate is one assembly FASTA paired with one deposited GFF/GTF. `gffread` translates that pair. Terminal `*` and `.` stop marks are removed and sequences are compared case-insensitively at shared identifiers. Let:

- `N` be the number of query protein records with unique identifiers;
- `C` be the number of query identifiers also present in the translation;
- `M` be the number of identical sequences among those shared identifiers;
- `D = C - M` be the number of known mismatches.

The whole-query agreement is bounded by `M/N` and `(N-D)/N`; unobserved identifiers are not silently counted as matches or mismatches.

| Condition | Candidate result |
|---|---|
| `C >= 10` and `M/N >= 0.90` | `True` |
| `D/N > 0.10` | `False`, because even all unchecked proteins matching cannot reach 90% |
| Otherwise | `None` |

Comparisons use integer inequalities so exact 90%/10% boundaries are retained. Thus 10 matches in a 1000-protein query remain unknown; 90 matches in a 100-protein query suffice; 11 known mismatches in a 100-protein query rule the candidate out. Ten known mismatches with one unchecked protein and 89 matches remain unknown. A small number of available identifiers is not a positive compatibility result merely because all those identifiers agree.

All FASTA/GFF candidates are assessed and combined with the tri-state rule. A nonzero `gffread` exit is unknown even if a partial protein file exists. Each candidate's detail reports matching, mismatching, checked and total query counts.

## Other endpoints and input preservation

GFF/GTF checks compare names and coordinate bounds, then require fewer than 5% of translated proteins longer than 30 residues to contain an internal stop. This remains a structural compatibility check and differs from the main program's `cds_fit` model. BED checks names and ends. AGP checks component or object coordinates as requested. VCF/BCF uses reference-allele checking: a reported reference-allele mismatch is negative evidence, whereas another tool failure is unknown. Alignment checks use `@SQ` names and lengths, not full alignment content.

External tools receive privately staged input paths. Compressed inputs are decompressed in the temporary directory; uncompressed inputs are linked there when supported and otherwise copied. Generated FASTA indexes therefore belong to the temporary tool workspace. No shell-based decompression command is constructed from input filenames.

## Scoring project attribution

`attribution_real.py` records `scoring_protocol = 4.4-repair-20261111`.

Truth artefact paths, attribution paths, version IDs and assembly-file mappings must be unique. Each non-withheld truth source must map to a known version, and every selected candidate ID must exist. Invalid joins fail explicitly instead of silently replacing rows or comparing missing values as equal. Missing content-class identifiers do not make different versions equivalent; an exact version ID still matches itself.

Every truth row is included in `detail`, including `not_scanned` rows, and all rows contribute to the denominator. Existing scoring allows content-equivalent versions to count as correct; it is not proof of uniquely resolved historical provenance. The truth file must use the literal `withheld` for a deliberately absent source version.

Regression evidence is in `tests/test_census_verifier_repairs.py` and `tests/test_attribution_scoring_repairs.py`.
