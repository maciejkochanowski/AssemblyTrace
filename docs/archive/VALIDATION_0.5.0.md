# AssemblyTrace 0.5.0 — independent validation dossier

**Date:** 2026-10-08. **Status:** research release candidate, not yet JOSS-eligible. **Source:** Bouras et al., *Microbial Genomics* (2024), DOI [10.1099/mgen.0.001254](https://doi.org/10.1099/mgen.0.001254), [public code and data](https://github.com/gbouras13/depth_vs_polishing_analysis), commit `08dab620bffa104d1e3f827f6d4e8461766ad908`.

## Whole-genome biological benchmark

Nine complete ONT-only and nine curated bacterial reference assemblies were downloaded and analyzed on an authorized remote Windows machine (Python 3.14.2, Biopython). An independent anchor-guided whole-genome scanner identified changes **without using the authors' error annotations during discovery**. It verified unchanged sequence between every reported event and reconstructed the curated genome. Subsequently, the discovered events were compared with the authors' published `.errors` files.

| Species/strain | ONT bases | Contigs | Events | Altered bases |
|---|---:|---:|---:|---:|
| *Salmonella enterica* ATCC 10708 | 4,801,701 | 2 | 3 | 3 |
| *Vibrio cholerae* ATCC 14035 | 4,142,373 | 2 | 2 | 2 |
| *Vibrio parahaemolyticus* ATCC 17802 | 5,147,089 | 2 | 2 | 2 |
| *Listeria ivanovii* ATCC 19119 | 2,919,544 | 1 | 3 | 5 |
| *Escherichia coli* ATCC 25922 | 5,209,984 | 5 | 1 | 1 |
| *Campylobacter jejuni* ATCC 33560 | 1,768,446 | 1 | 4 | 5 |
| *Campylobacter lari* ATCC 35221 | 1,513,365 | 1 | 16 | 18 |
| *Listeria welshimeri* ATCC 35897 | 2,814,136 | 1 | 1 | 1 |
| *Listeria monocytogenes* ATCC BAA-679 | 2,944,530 | 1 | 0 | 0 |
| **Total** | **31,261,168** | **16** | **32** | **37** |

**Independent discovery:** 32 published events matched, 0 missed, 0 additional, 0 unresolved, maximum position discrepancy 0 bp. Types in ONT-only-to-curated direction: 17 SNVs, 14 insertions and one deletion. The curated reference is the second assembly, **not a third independent truth genome**. These pairs do not represent a documented single polishing round.

**AssemblyTrace validation:** the independent whole-genome comparisons generated 16 PAF records with verified `cs` operations. AssemblyTrace `parse_cs_paf` extracted **32/32** events, with no extra or unresolved calls. This is **conditional extraction given an accurate alignment**, not proof that AssemblyTrace independently performs whole-genome alignment. The original full FASTAs were processed on the remote machine, while the local PAF parser was run without FASTA-based re-verification. The independent producer checked each event and intervening matching sequence against both full FASTAs. PAF SHA-256: `b72d71e7836680322ddfd6d2b9020bd98eff62204a45a1c2a84a33c92c9ca6d1`.

## Published error windows and negative controls

`validation/benchmark_discovery.py` independently aligned 31 error-enriched published windows using Biopython, then evaluated AssemblyTrace event extraction. **32/32** truth events were recovered, with 0 additional events. Thirty-one no-change self-comparison windows generated 0 calls. Fifteen positive windows had multiple equally optimal alignments; repeat-dependent indel coordinates are not asserted to be unique. These deliberately selected windows cannot provide unbiased whole-genome sensitivity or specificity.

## Real-genome semi-synthetic challenge

A fixed-seed (`20261008`) challenge sampled one 200-bp A/C/G/T window from each of 160 distinct contigs of a real *Pseudoterranova decipiens* FASTA. One controlled mutation was introduced into 120 windows: 40 SNVs, 40 single-base insertions, 40 single-base deletions. Forty windows were left unchanged. Biopython provided independent alignments. AssemblyTrace recovered **120/120** edits (40/40 of each class), 0 additional calls and 0 calls in unchanged windows. These are engineered mutations in genuine sequences, **not observed polishing changes or independent biological replicates**.

## Authentic *Pseudoterranova* assembly identity

On actual project FASTAs, `6polished.fasta` and `Pseudoterranova_decipiensKO1.fasta` contained **5,934/5,934** equivalent sequences despite different names/byte representations. Comparing KO1 with a separate later genome produced **5,901** unique one-to-one exact matches and **43** unmatched sequence groups (5,934 versus 5,911 contigs). Unmatched records were not misclassified as polishing substitutions. Two identity comparisons took 14.73 seconds in one local run, peak RSS 112,056 KiB; no repeated performance benchmarking was attempted.

## Read evidence and CRAM

Prior validation included independent BGZF framing of a public Medaka BAM (25 aligned consensus records), selected authentic NA12892 Illumina alignments, and 102 correctly classified controlled modifications of a genuine ONT read among 102 uniquely aligned cases (48 ambiguous cases excluded). These do **not** establish biological ONT/Illumina read-support accuracy for *P. decipiens*.

An additional CRAM test was **executed** on 2026-10-08 under Ubuntu/WSL with `pysam 0.24.1`: public `pysam` test files `ex3.sam` and `ex1.fa` were used to produce BAM and CRAM. **4/4** authentic alignment records had identical query names, flags, reference positions, CIGARs, sequences and qualities across SAM/BAM/CRAM with an explicit reference. CRAM SHA-256: `f5a1364c1e0b777c810427eff6c8dbd0fafbc7608c72463748ea47686986cfad`. This validates the external `pysam` round trip; **the AssemblyTrace CRAM CLI was not executed end-to-end in that environment**.

The *P. decipiens* SRA records were shown as `Suppressed`, and the six FASTQ files in the Zenodo draft were not publicly accessible to this validation environment. Matched project-specific ONT and Illumina read evidence remains **not evaluated**, not negative.

## Inference and acceptance

The 32 observed differences are highly concentrated (16/32 in one *C. lari* genome), and positive regions were selected for error content. A binomial interval treating all events as independent would misrepresent biological generalization. Report numerators and denominators, with no claim of general-purpose sensitivity, specificity or FDR. AssemblyTrace distinguishes missing data, insufficient coverage, reference mismatch, ambiguous indel placement and unverified historical provenance.

**Completed:** independent discovery on nine full biological genome pairs, author-truth concordance, conditional whole-genome PAF extraction, authentic *P. decipiens* identity, published windows and negative controls, semi-synthetic SNV/indel challenge, 94 automated tests, and independent pysam SAM/BAM/CRAM format round trip.

**Still unestablished:** unbiased sensitivity to previously unknown polishing errors; exact consequences of structural rearrangements; end-to-end AssemblyTrace CRAM CLI on authentic data; and allele support on matched project-specific ONT/Illumina BAMs. The article must not claim these are complete.

**Reproduction:** see `docs/REPRODUCIBILITY_0.5.0.md`. External bacterial FASTAs are downloaded by `validation/benchmark_bouras_full.py` and are not redistributed. File hashes and execution results are recorded in `validation/results_v050/`.
