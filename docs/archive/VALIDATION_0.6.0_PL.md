# AssemblyTrace 0.6.0 — walidacja i ocena gotowości

**Data:** 12 października 2026 r.  
**Status:** działające, instalowalne oprogramowanie o jasno określonym zakresie. Pełna niezależna walidacja biologiczna ONT nie została zakończona.

## 1. Co naprawiono

1. **Normalizacja indeli w powtórzeniach.** Insercje/delecje są sprowadzane do najwcześniejszej równoważnej reprezentacji w referencji. Dwa zapisy CIGAR uznaje się za równoważne tylko wtedy, gdy wytwarzają tę samą lokalną sekwencję alternatywną. Wydłużone regiony (ponad 4096 przesunięć) kończą się statusem `not_evaluated` zamiast arbitralnym rozstrzygnięciem. Nowa komenda: `normalize-indels`.
2. **Read Evidence.** Odczyty bez odpowiedniej jakości zasad, z niewystarczającymi flankami lub z niekompletną sekwencją nie są liczone jako referencyjne. Publiczny BAM Medaka zawiera siedem rekordów z samą delecją i zerową długością sekwencji; dawniej powodowały błąd CIGAR/SEQ, obecnie są jawnie odfiltrowane.
3. **Annotation Integrity.** Obsługa tabel translacji NCBI (`transl_table`), dopuszczalnych alternatywnych kodonów inicjacji, osobne przyczyny braku ewaluacji dla `transl_except`, `pseudo`, niepełnych CDS, braków FAA i nieobsługiwanych kodów. Brak możliwości ewaluacji nie jest zamieniany na zgodność.
4. **Release Guardian.** Wykrywa częściową ocenę translacji i oznacza ją jako `review`, nie jako pełny sukces.

## 2. Wyniki wykonane w obecnej sesji

| Kontrola | Wynik | Co potwierdza |
|---|---:|---|
| Automatyczne testy | **115/115** | Funkcje i regresje w sprawdzonych scenariuszach |
| Pokrycie instrukcji kodu | **89%** | Zakres wykonanych instrukcji, nie biologiczną poprawność |
| Wyczerpujący oracle małych haplotypów | **13 574/13 574** | Jednolita kanonizacja równoważnych INS/DEL w zdefiniowanym skończonym zbiorze |
| Autentyczny odczyt ONT | **634 bp** | Rzeczywiste jakości zasad w półsyntetycznym eksperymencie |
| ONT: przesunięte reprezentacje insercji | **2/2** | Ta sama alternatywa liczona identycznie dla różnych CIGAR; zgodność SAM/BAM |
| Publiczny BAM Medaka | **25 rekordów, 7 bez SEQ** | Brak awarii i brak fałszywego przypisywania alleli do rekordów bez sekwencji |
| Autentyczne alignmenty Illumina | **14 rekordów; 7/7 ALT dla każdej z 2 SNV** | Zgodność AssemblyTrace z niezależnym prostym parserem SAM |
| Pseudoterranova — Identity Engine | **5 934 kontigi; 140 318 848 bp** | Zawartość identyczna przy różnych plikach/nagłówkach |
| Czas porównania dwóch FASTA po 140 Mb | **6,77 s; 115 856 KiB RSS** | Jednorazowy pomiar wydajności w bieżącym środowisku |

**Interpretacja ONT:** prawdziwy odczyt pochodzi z publicznych testów Medaka. Referencję do eksperymentu indelowego skonstruowano przez kontrolowaną modyfikację tego odczytu. Jest to **półsyntetyczny test algorytmu**, a nie pomiar czułości wykrywania naturalnych zmian polishingu. Publiczny BAM Medaka zawiera alignmenty sekwencji konsensusowych, nie surowych odczytów ONT.

## 3. Wcześniej wykonana walidacja, zachowana bez przepisywania historii

W poprzednim etapie wykonano polishing na dwóch genomach (*C. lari*, *C. jejuni*) przy ~5× i ~25× Illumina; wykazano odpowiednio 6/10/0 i 15/1/0 oraz 2/2/0 i 4/0/0 (poprawione/pozostałe/wprowadzone różnice względem kuratorowanej referencji). Te wyniki pochodzą z **poprzedniego uruchomienia**, a nie z nowej sesji. Szczegóły: `validation/external_20261008/results_external.json`.

Poprzedni **niezależny skrypt** dla pełnego RefSeq *E. coli* K-12 MG1655 (`GCF_000005845.2`) wykazał 9 523 rekordy GFF3 i 4 294/4 294 zgodnych ewaluowalnych translacji. **Nie jest to wynik pełnego bezpośredniego uruchomienia aktualnego AssemblyTrace**. Do takiego sprawdzenia przygotowano `validation/validate_refseq_full_v060.py` oraz CI `.github/workflows/full-refseq-integration.yml`.

## 4. Co nadal nie jest potwierdzone

- Pełna biologiczna czułość i swoistość Read Evidence na autentycznych alignmentach ONT z niezależną prawdą wariantową. Przygotowano `validation/run_bouras_full_ont_illumina.sh`, ale nie uruchomiono go w tej sesji (brak dostępu do dużych publicznych FASTQ i brak połączonego komputera).
- Bezpośrednie wykonanie aktualnej wersji na wszystkich 9 523 rekordach GFF3 RefSeq. Test integracyjny jest przygotowany, lecz nie uruchomiony tutaj.
- Test CRAM przez CLI aktualnej wersji (wymaga `pysam`; wcześniejszy round-trip pysam nie jest jego zamiennikiem). Workflow CRAM jest dostępny.
- Złożone rearanżacje genomowe, haplotypy, allele złożone, zduplikowane cząsteczki/UMI i normalizacja bardzo długich powtórzeń. Nie są częścią zwalidowanego zakresu.
- Uwierzytelnienie pochodzenia historycznych raportów QC, jeżeli nie zachowano manifestu wykonania. Zgodność statystyk nie wystarcza.

## 5. Odtwarzalność

```bash
python -m pip install -e '.[test,validation,bam]'
python -m pytest -q
python validation/fetch_public_medaka.py   # osobna licencja upstream
python -m pytest -q tests/test_real_ont_read_v060.py tests/test_real_external_bam_v060.py
python validation/validate_refseq_full_v060.py --out validation/results/refseq_full_v060.json
bash validation/run_bouras_full_ont_illumina.sh /path/to/workdir
```

Pełne dane biologiczne należy pobrać z pierwotnych źródeł; nie należy publikować jako własnych. Zastosowanie kodu do analiz badawczych wymaga kontroli wersji referencji i odczytów, porównania z niezależnym narzędziem oraz oceny przypadków `not_evaluated`.

**Wniosek:** program jest przygotowany do użycia i instalacji w deklarowanym zakresie. Nie można jednak uczciwie stwierdzić, że wszystkie żądane walidacje biologiczne zostały zakończone, ani że oprogramowanie spełnia już formalne kryteria zgłoszenia JOSS.
