# AssemblyTrace 0.3.2 — audyt naukowy, naprawy i niezależna walidacja

**Data wykonania:** 8 października 2026 r.  
**Status:** działający prototyp badawczy, nie w pełni zwalidowane narzędzie do analizy biologicznych zmian polishingu.

## 1. Najważniejszy wynik

Zidentyfikowano i naprawiono błąd koncepcyjny w module Change Impact: identyfikatory kontigów nie są stabilnymi identyfikatorami sekwencji. Porównywanie plików po nazwach mogło prowadzić do fałszywych różnic, zwłaszcza po zmianie nazw i filtrowaniu kontigów. Nowy algorytm najpierw uzgadnia globalnie zawartość sekwencji (z zachowaniem krotności duplikatów), a dopiero potem analizuje nierozstrzygnięte rekordy.

Niezależna implementacja porównania, oparta na Biopython SeqIO i multizbiorach SHA-256, dała identyczne wyniki dla rzeczywistych genomów *Pseudoterranova decipiens*.

| Porównanie rzeczywistych FASTA | Dokładnie wspólne sekwencje | Kontigi wymagające dalszego dopasowania | Zweryfikowane warianty |
|---|---:|---:|---:|
| `6polished.fasta` vs `Pseudoterranova_decipiensKO1.fasta` | 5 934/5 934 | 0 | 0 |
| `Pseudoterranova_decipiensKO1.fasta` vs `Pseudoterranova_decipiens_genome.fasta.txt` | 5 901 | 33 + 10 | 0 |

W drugim porównaniu zero *zweryfikowanych* wariantów nie oznacza braku zmian sekwencji. Oznacza, że 43 nieuzgodnione rekordy wymagają prawidłowego alignmentu. Eksploracyjna analiza 21-merów wskazała silne podobieństwo dla 9 z 10 pozostałych kontigów drugiego assembly, ale nie stanowi potwierdzenia wariantów ani przyczyny różnic.

## 2. Niezależna walidacja Change Impact

- **400/400** kontrolowanych zdarzeń poprawnie odtworzonych: 134 SNV, 133 insercje, 133 delecje, w tym 80 przypadków orientacji odwrotnej.
- Sekwencje źródłowe pochodziły z rzeczywistego genomu pasożyta; mutacje zostały sztucznie wprowadzone. Jest to walidacja **półsyntetyczna**, a nie analiza prawdziwych błędów polishingu.
- Każdy wynik porównano z wcześniej ustalonym zdarzeniem i sprawdzono przez odtworzenie zmodyfikowanego haplotypu.
- **100/100** celowo sfałszowanych ciągów `cs` odrzucono po kontroli z oboma plikami FASTA.
- PAF w orientacji odwrotnej jest obsługiwany po odwróceniu i komplementacji odpowiedniego odcinka zapytania.
- Dla zduplikowanych identycznych kontigów program zachowuje krotność, ale nie wymyśla jednoznacznych mapowań identyfikatorów.

Wyniki nie pozwalają jeszcze oszacować czułości wykrywania rzeczywistych zmian w złożonych, powtarzalnych fragmentach genomu ani poprawności dopasowania przy podziałach i połączeniach kontigów.

## 3. Niezależna walidacja Read Evidence

Wykorzystano trzy rzeczywiste rekordy alignmentów Illumina NA12892 z publicznego repozytorium testowego `pysam-developers/pysam` (`example_aligned_pairs.sam`, SHA bloba Git `e6f9830b4549fd652916cf67fd5b3a67428118d0`). **To nie są odczyty Pseudoterranova.**

Dla pozycji `chr22:16084151` (1-based) niezależna kontrola pól `MD`, `SEQ` i `QUAL` wykazała dwa odczyty A (Phred 40) i jeden G (Phred 15). AssemblyTrace uzyskał:

| Filtr jakości zasad | A | G | Użyteczne pokrycie |
|---|---:|---:|---:|
| Phred ≥ 0 | 2 | 1 | 3 |
| Phred ≥ 20 | 2 | 0 | 2 |

Odczyt G został prawidłowo wykluczony przy Phred 20. Bez dostarczonej referencji pełnogenomowej program oznaczył tożsamość referencji jako niezweryfikowaną. Wynik dotyczy **rekordów alignmentu**, nie niezależnych cząsteczek DNA ani replik biologicznych.

Naprawiono również błędne oznaczanie braku użytecznego pokrycia, obsługę MAPQ 255 (nieznana jakość), kontrolę zgodności długości `SEQ/QUAL/CIGAR` i dodano obsługę skompresowanych plików `SAM.GZ`.

## 4. Inżynieria i testy

- **74/74** testów automatycznych zaliczonych w Pythonie 3.13.
- **84%** pokrycia instrukcji kodu (974 instrukcje; 152 niepokryte); nie jest to pokrycie gałęzi ani miara poprawności biologicznej.
- Zbudowano wheel `assemblytrace-0.3.2-py3-none-any.whl` i zainstalowano go w osobnym środowisku wirtualnym.
- Uruchomiono CLI na rzeczywistym FASTA, potwierdzając 5 934 identyczne sekwencje mimo zmian nazw.
- Release Guardian wykonał audyt rzeczywistego assembly (5 911 kontigów) i raportu BUSCO, zwracając `review` oraz kod wyjścia 3 przy `--fail-on-review`. Nieznane pochodzenie raportu jest teraz jawnie wskazane jako `PROVENANCE_NOT_AUTHENTICATED`, mimo lokalnie spójnych danych.

## 5. Ograniczenia, których nie wolno przemilczeć

1. **Brak rzeczywistego ONT BAM/SAM:** odczyty FASTQ zdeponowane w roboczym rekordzie Zenodo nie są wyrównanymi plikami dostępnego środowiska. Nie wykonano walidacji Read Evidence na danych ONT użytkownika.
2. **Brak testu BAM/CRAM:** opcjonalny `pysam` nie mógł zostać zainstalowany ze względu na niedostępność repozytorium pakietów. Ścieżka BAM/CRAM pozostaje niezweryfikowana obliczeniowo.
3. **Brak obsługi dowodów indeli z odczytów:** moduł Read Evidence ocenia SNV; dla indeli zwraca `not_evaluated`.
4. **Brak biologicznego zestawu prawdy:** nie ma potwierdzonej pary rzeczywistych assembly przed/po polishingu wraz z niezależnymi wariantami referencyjnymi i dopasowaniami ONT/Illumina. Nie można obecnie podać biologicznej czułości i swoistości narzędzia.
5. **Niepełne uzgodnienie strukturalne:** 43 nieidentyczne rekordy wymagają minimap2/nucmer i kontroli obszarów powtarzalnych; porównanie k-merów jest wyłącznie metodą wskazywania kandydatów.
6. **Brak deduplikacji molekularnej:** nakładające się odczyty paired-end, duplikaty PCR i UMI nie są redukowane do niezależnych cząsteczek.
7. **Niepotwierdzona tożsamość referencji BAM:** zgodność nazw i długości kontigów w nagłówkach nie dowodzi identyczności sekwencji. Narzędzie jawnie rozróżnia zgodność allelu z FASTA od uwierzytelnionego pochodzenia alignmentu.

## 6. Dane potrzebne do zamknięcia walidacji biologicznej

Potrzebne są: (a) dokładne wersje assembly przed i po konkretnej rundzie polishingu; (b) rzeczywiste dopasowania ONT i Illumina do **tej samej** wersji referencji, z udokumentowanym pochodzeniem próbek; (c) niezależny wariantowy zestaw referencyjny lub wiarygodne dane kontrolne; (d) adnotacje GFF3/CDS/FAA dla interpretacji zmian w genach.

Przykładowe przygotowanie danych (po sprawdzeniu pochodzenia biologicznego bibliotek):

```bash
minimap2 -t 16 -ax map-ont assembly_before.fa ont_reads.fastq.gz \
  | samtools sort -@ 8 -o ont.before.bam
samtools index ont.before.bam
minimap2 -t 16 -ax sr assembly_before.fa illumina_R1.fastq.gz illumina_R2.fastq.gz \
  | samtools sort -@ 8 -o illumina.before.bam
samtools index illumina.before.bam
minimap2 -x asm5 -c --cs=long --secondary=no assembly_before.fa assembly_after.fa > before_after.paf
assemblytrace paf-changes before_after.paf \
  --before assembly_before.fa --after assembly_after.fa --output changes_verified.json
```

Przed użyciem BAM/CRAM należy doinstalować `pysam` i przeprowadzić osobny test integracyjny. Samo wygenerowanie alignmentów nie ustanawia niezależnej prawdy biologicznej.

## 7. Wniosek

Wersja **0.3.2** ma silniejszą podstawę inżynierską i wykazaną użyteczność do uzgadniania wersji rzeczywistych genomów. Moduł Change Impact ma pozytywne wyniki testów półsyntetycznych, a Read Evidence — ograniczoną walidację na autentycznych rekordach Illumina. **Pełna niezależna walidacja na danych ONT i rzeczywistych zmianach polishingu nie została zakończona.** Zgłoszenie do JOSS nadal wymaga odrębnej oceny zakresu, nowości, publicznej historii rozwoju i recenzji.
