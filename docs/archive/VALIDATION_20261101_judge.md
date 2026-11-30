# Validation on real data, 2026-11-01 (code 1342511)

All figures below were produced on the Helios cluster with commit 1342511
(diff with merged touching indels and the indel-only repeat rescue, ledger call
bounds, MD sites at shifted numbering). The scripts that ran them are in
`validation/` (`truth_benchmark.py`, `hg002_compare.py`, `judge_benchmark.py`);
the job scripts kept with the results record every command.

## Polishing rounds against curated truth (Bouras et al. 2024)

Nine ATCC isolates, low-quality Trycycler drafts polished by Medaka (ONT 50x),
Polypolish and Pypolca (default and careful, Illumina 5x and 50x); 81
transitions, 177,739 changes. Each change is classed against the curated
reference genome by edit distance in a window (`truth_benchmark.py`). Judges
used Illumina 50x and ONT 50x together, or ONT alone. Merfin 1.0 (`-polish`,
k = 21, Illumina 50x read k-mers) was given the same changes as VCF.

| | Judge, Illumina + ONT | Judge, ONT only | Merfin |
|---|---|---|---|
| Errors introduced by the polisher (truth) | 992 | 992 | 992 |
| Errors contradicted (Merfin: rejected) | 881 (88.8%) | 785 (79.1%) | 555 (55.9%) |
| Errors supported (Merfin: kept) | 8 | 6 | 437 |
| Fixes (truth) | 176,636 | 176,636 | 176,636 |
| Fixes contradicted (Merfin: rejected) | 3 | 0 | 38 |
| Errors left, sum over transitions (polished: 55,307) | 54,426 after reconciliation | 54,522 after reconciliation | 54,789 after filtering |

Ledger. The call bounds (at least the contradicted, at most the not
supported changes are errors introduced; symmetrically for fixes) contained
the true number of errors introduced in 81 of 81 transitions and of fixes in
80 of 81 (Illumina + ONT; 81 and 81 with ONT only). The posterior 95%
intervals contained the true number of errors introduced in 71 of 81 and of
fixes in only 11 of 81: polishers err where reads are ambiguous, so the
posteriors are not calibrated at the changed sites, and the intervals are too
narrow (see SCIENTIFIC_METHODS, Ledger).

## HG002 Q100 releases (v1.0.1, v1.1, v1.2)

Whole-genome diff against the official patch VCFs. Reverting our events
rebuilds the earlier release exactly on every one of the 47 shared contigs for
both transitions (chrEBV is absent from v1.1), and `bcftools consensus` with
our changes VCF rebuilds every contig of the later release.

| Transition | Our events | Patch records | Time, memory |
|---|---|---|---|
| v1.0.1 to v1.1 | 4,295 | 4,013 | 548 s, 12.3 GB |
| v1.1 to v1.2 | 671 | 5,651 | 461 s, 12.3 GB |

The v1.1-to-v1.2 patch encodes a shifted stretch of chr20_PATERNAL as 5,039
single-base records; our diff gives the insertion and the deletion that bound
it. Satellite arrays: before the repeat rescue, one 3.6 kb insertion in the
chrY Yq12 array gave 131,346 events (now 6 in the 200 kb test stretch), and
a 12.8 kb insertion in the chr16 HSat2 array left chr16 unresolved.

Judging chr20 (both haplotypes) with Element and HiFi reads: v1.0.1 to v1.1,
84 changes, 62 not judgeable (long tracts and repeats), 8 supported, 3
contradicted, 10 uncertain, 1 mixed; v1.1 to v1.2, 14 changes, 9 not
judgeable. Planted negative controls on v1.2 (600 changes, every one an
error): 578 contradicted, none supported; in the reverse direction 578
supported. Merfin kept 6 of 84 and 2 of 14 of the real changes.

Attribution against GATK CheckReferenceCompatibility. Releases that differ in
length are separated by both. For a same-length contrast, v1.2snv is v1.1 with
only the single-base records of the v1.1-to-v1.2 patch applied: names and
lengths equal v1.1, and the two differ by an insertion-deletion pair 7 kb
apart. GATK reports BAM and VCF files made against either as compatible with
both (no MD5 in the headers). AssemblyTrace attributes the BAM files to the
right version (very strong, log10 Bayes factor 1.59, from 51 MD sites at
shifted numbering) and the BAM made against v1.0.1 to no listed version; the
VCF files (46 calls, none at a differing site) have no evidence. Reads must
reach the differing stretch: with the first 2 million reads of the
coordinate-ordered FASTQ, none did, and the files stayed undecided.

Lift of the Liftoff-IsoSeq annotation of chr20_MATERNAL from v1.0.1 to v1.1
(90,840 features; truth from the official patch):

| Tool | Exact | Shifted | Missing | Type not written | Time, memory |
|---|---|---|---|---|---|
| AssemblyTrace `lift` | 90,840 | 0 | 0 | 0 | 5.6 s, 0.4 GB |
| Liftoff | 90,840 | 0 | 0 | 0 | 15.9 s, 1.1 GB |
| LiftOn | 84,336 | 17 | 165 | 6,322 (UTR) | 49.4 s, 2.5 GB |

LiftOn writes protein-coding transcripts as mRNA (counted as transcripts here)
and no UTR features; its missing exons and CDS were renamed.
