# AssemblyTrace 0.5.0 — raport walidacji naukowej

**Data:** 8.10.2026. **Status:** kandydat na wydanie badawcze, nie publikacja JOSS.

## 1. Rzeczywiste, kompletne genomy

Pobrano dziewięć genomów ONT-only i dziewięć kuratorowanych genomów referencyjnych z repozytorium Bourasa i wsp. (2024), DOI [10.1099/mgen.0.001254](https://doi.org/10.1099/mgen.0.001254), commit `08dab620bffa104d1e3f827f6d4e8461766ad908`. Porównano **31 261 168 bp w 16 kontigach**. Niezależny algorytm przeszukiwał całe sekwencje, wykorzystując dokładne kotwice i lokalne dopasowania Biopython; opublikowane listy błędów wykorzystano dopiero do końcowej kontroli.

**Wynik odkrywania zmian:** 32/32 opublikowane zdarzenia (17 SNV, 14 insercji, 1 delecja; 37 zmienionych nukleotydów), 0 pominięć, 0 dodatkowych zdarzeń, 0 nierozstrzygniętych regionów, maksymalna rozbieżność współrzędnych 0 bp. Jeden z dziewięciu genomów nie zawierał różnic. W genomie *Campylobacter lari* występowało 16/32 zdarzeń.

**Wynik AssemblyTrace:** niezależny skrypt wygenerował 16 pełnogenomowych rekordów PAF, uprzednio sprawdzonych względem obu FASTA. Moduł `parse_cs_paf` odczytał **32/32** zmian, bez dodatkowych zdarzeń. Jest to potwierdzenie poprawności **ekstrakcji zmian z prawidłowego alignmentu**, a nie dowód, że AssemblyTrace sam wykonuje alignment całych genomów. Kuratorowany genom jest zarazem drugim elementem porównania i referencją, a nie trzecią, ortogonalną prawdą biologiczną.

## 2. Pozostałe walidacje

| Test | Wynik | Interpretacja |
|---|---|---|
| 31 opublikowanych okien z błędami | 32/32 zmian | Zgodność typu i długości, bez nieobciążonego mianownika całogenomowego |
| 31 niezmienionych okien kontrolnych | 0 fałszywych zmian | Kontrola techniczna |
| 160 fragmentów prawdziwego genomu *P. decipiens* | 120/120 celowo wprowadzonych SNV/INS/DEL | Po 40 na typ; eksperyment półsyntetyczny |
| 40 niezmienionych fragmentów *P. decipiens* | 0 fałszywych zmian | Kontrola techniczna |
| `6polished.fasta` kontra `KO1.fasta` | 5 934/5 934 zgodnych sekwencji | Rzeczywiste pliki genomowe |
| `KO1.fasta` kontra osobny późniejszy genom | 5 901 dokładnych par, 43 nieuzgodnione grupy | Nie przypisano fikcyjnych mutacji |
| Zewnętrzny BAM Medaka | 25/25 rekordów | Walidacja odczytu formatu BAM |
| Publiczny SAM → BAM → CRAM | 4/4 zgodne rekordy | `pysam 0.24.1` i jawna referencja; walidacja biblioteki, nie całego CLI |

**Testy automatyczne wersji 0.5.0: 94/94 zaliczone.** Poprzednie testy ONT obejmowały 102 poprawnie ocenione przypadki z autentycznego odczytu, ale ze zmianami kontrolowanymi; 48 niejednoznacznych przypadków wyłączono z mianownika. Nie stanowi to biologicznej czułości na prawdziwe zmiany polishingu.

## 3. Granice wnioskowania

1. Wartość 32/32 dotyczy znanych zmian między rzeczywistymi genomami ONT-only i kuratorowanymi referencjami. **Nie jest czułością wszystkich możliwych zmian biologicznych ani pojedynczego programu do polishingu.**
2. Wartość 120/120 dotyczy zmian sztucznie wprowadzonych w autentyczne sekwencje. Nie oznacza 120 niezależnych próbek biologicznych.
3. Test CRAM potwierdził zgodność dekodowania `pysam` na czterech prawdziwych alignmentach, ale **nie uruchomiono pełnego modułu AssemblyTrace na CRAM**.
4. Odczyty ONT/Illumina *P. decipiens* z roboczego rekordu Zenodo nie były publicznie dostępne; numery SRA wskazano wcześniej jako `Suppressed`. Nie policzono więc wsparcia biologicznego zmian na tych konkretnych danych.
5. Zgodność metryk BUSCO/QUAST z FASTA nie dowodzi pochodzenia historycznego raportu; brak dowodów nie oznacza zgodności.
6. Przy powtórzeniach pozycja indelu może być niejednoznaczna. Weryfikacja typu i długości nie oznacza unikalnej lokalizacji.

## 4. Stan pracy

**Zakończono:** niezależne porównanie pełnych genomów, zgodność z autorskimi listami błędów, walidację parsera PAF, testy półsyntetyczne, ponowne porównanie genomów *P. decipiens*, kontrolę formatu BAM/CRAM i aktualizację manuskryptu JOSS.

**Nie zakończono:** walidacji pełnego interfejsu CRAM, biologicznej oceny wsparcia zmian na dopasowanych ONT/Illumina *P. decipiens*, analizy złożonych rearanżacji i oceny uogólnialnej czułości wobec wcześniej nieznanych błędów. Nie należy przedstawiać tych punktów jako wyników dodatnich ani ujemnych.

Pełne tabele, sumy SHA-256, kod odtwarzający i szczegółowy opis: `docs/VALIDATION_0.5.0.md` oraz `validation/results_v050/`.
