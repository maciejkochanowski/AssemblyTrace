# AssemblyTrace 0.4.0 — niezależna walidacja naukowa i inżynierska

**2026-10-08. Status:** działające oprogramowanie badawcze; walidacja biologicznej czułości wykrywania rzeczywistych zmian polishingu **nie jest zamknięta**.

## 1. Prawdziwe assembly Pseudoterranova decipiens

| Porównanie | Dokładnie zgodne kontigi | Potwierdzone warianty | Nierozstrzygnięte |
|---|---:|---:|---:|
| `6polished.fasta` / `Pseudoterranova_decipiensKO1.fasta` | 5 934 | 0 | 0 |
| `Pseudoterranova_decipiensKO1.fasta` / `Pseudoterranova_decipiens_genome.fasta.txt` | 5 901 | 0 | 43 (33+10) |

Biopython SeqIO i multizbiory SHA-256 potwierdziły niezależnie liczbę wspólnych sekwencji. W drugim porównaniu **0 potwierdzonych wariantów nie oznacza braku zmian**: 43 nieuzgodnione rekordy wymagają alignera genomowego i rozstrzygnięcia powtórzeń. CLI `changes` na pełnym genomie (~140 Mb) wykonało się w 4,27 i 3,97 s; maksymalny RSS wyniósł odpowiednio 381 592 i 381 080 KiB. Pomiary pojedyncze, nie benchmark wielokrotny.

## 2. Rzeczywiste wyniki testowego pipeline medaka

Dwa homologiczne fragmenty z publicznych `poa.fasta` i `consensus.fasta` (nanoporetech/medaka, tandem/truth/decompose):

- hap1: 74→75 bp, reprezentatywna insercja T; **27 równorzędnych optymalnych dopasowań** Biopython.
- hap2: 79→76 bp, reprezentatywna delecja TTC; **3 równorzędne optymalne dopasowania**.

AssemblyTrace odtworzył sekwencje obu wersji i prawidłowo oznaczył `placement_ambiguity=repeat_context`. To **rzeczywiste wyjścia pipeline testowego**, ale nie niezależna prawda biologiczna ani dowód unikalnej pozycji indelu. Użyto Biopython PairwiseAligner: global, match +2, mismatch −3, gap open −5, gap extend −1. PAF `cs` wygenerowano z reprezentatywnego dopasowania; MAPQ 60 było syntetyczne (nie minimap2).

## 3. Rzeczywisty odczyt ONT, kontrolowane zmiany

Źródło: `nanoporetech/medaka/medaka/test/data/bc_model_scrape_minknow.fastq.gz`, Git blob `95329ece8b5d6d0ec69d971801ee68eed74aced3`. **Jeden autentyczny odczyt ONT (634 bp) z rzeczywistymi jakościami**. Zmiany referencji oraz alignmenty wygenerowano sztucznie, weryfikując je niezależnie Biopython.

| Typ | Próby | Niejednoznaczne alignmenty (wyłączone) | Ocenione | Poprawne |
|---|---:|---:|---:|---:|
| SNV | 50 | 0 | 50 | 50 |
| INS | 50 | 29 | 21 | 21 |
| DEL | 50 | 19 | 31 | 31 |
| **Razem** | **150** | **48** | **102** | **102** |

Zgodność wyników SAM i BAM: **102/102**. Nominalny 95% przedział Wilsona dla 102/102: **0,9637–1,0000**, ale **nie jest przedziałem czułości biologicznej**: wielokrotnie wykorzystano tę samą cząsteczkę, a 48/150 (32%) przypadków było niejednoznacznych i wyłączonych z warunkowego mianownika. MAPQ zostało zadane sztucznie.

## 4. Niezależny rzeczywisty BAM

Źródło: `nanoporetech/medaka/medaka/test/data/tandem/truth/decompose/medaka_to_ref.bam`; Git blob `60b62057cf55d0ce7403d6241984c8143466cb74`, SHA-256 `c27e5e3ac9ddb51cb5687d662c28eff8bc815d8391219e1132b87a3aa183bace`.

Niezależne dekodowanie BGZF przez Biopython: **25 rekordów**; parser AssemblyTrace: **25 rekordów**. W 3 rekordach wystąpiły insercje CIGAR, w 10 delecje, w 6 mismatches. Ten BAM zawiera **alignmenty konsensusów, nie surowych odczytów ONT** i brak w nim jakości baz (`QUAL=*`). Potwierdza poprawność dekodowania rzeczywistego BAM, **nie poprawność biologicznych dowodów allelicznych ONT**.

## 5. Nowe zabezpieczenia i brakujące dane

- BAM: natywny sekwencyjny parser BAM 1.6 bez wymogu `pysam` (bez indeksu), porównany z niezależnym dekoderem BGZF i kontrolowanymi plikami BAM.
- CRAM: wymaga `pysam`; **nie przetestowano** w tym środowisku.
- Read Evidence: SNV, proste INS/DEL; filtrowanie MAPQ, Phred, duplicate, secondary, supplementary; opcjonalne łączenie nakładających się odczytów o tej samej nazwie szablonu. To nie deduplikacja PCR/UMI.
- Rozdzielono `not_evaluated` (brak alignmentu), `no_coverage` (brak odczytów w pozycji) i `no_usable_coverage` (odczyty istnieją, ale odpadły na filtrach lub brakuje jakości). Żaden z tych stanów nie oznacza dowodu braku wariantu.
- Kontrola długości referencji w BAM/SAM oraz allelu w FASTA **nie uwierzytelnia pochodzenia alignmentu**.
- Powtarzalne indelowe reprezentacje są oznaczane jako potencjalnie niejednoznaczne; nie przeprowadzono pełnej normalizacji ani unikalnego liftoveru.

## 6. Nieosiągnięte kryteria kompletności

1. **Nie można obliczyć czułości ani swoistości dla rzeczywistych zmian polishingu** bez niezależnego ground truth. Dane z tej sesji nie dostarczają takiego zestawu.
2. **Nie uruchomiono `pysam`/CRAM**: pakiet niedostępny w bieżącym środowisku, a sam parser BAM nie zastępuje CRAM.
3. Brak autentycznych, biologicznie dopasowanych BAM ONT/Illumina użytkownika do konkretnej referencji i rundy polishingu; zdeponowane FASTQ nie zastępują BAM.
4. Nie zwalidowano pełnych rearanżacji, split/merge kontigów, wielokopijnych regionów ani mapowania haplotypów.
5. Weryfikacja struktury BAM nie potwierdza poprawności jego alignmentów.

**Ocena:** mocniejsza implementacja i częściowo niezależna walidacja; nie deklarować gotowości naukowej 1.0.0 ani pełnej walidacji biologicznej. Przed publikacją wymagane są: para FASTA z jednej rundy, próbko-zgodne rzeczywiste alignmenty ONT/Illumina, niezależna prawda wariantowa, uruchomienie CRAM/pysam, porównanie z minimap2/samtools oraz przedziały niepewności na odpowiedniej jednostce.
