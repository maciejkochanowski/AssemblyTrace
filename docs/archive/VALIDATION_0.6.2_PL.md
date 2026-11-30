# AssemblyTrace 0.6.2 — zakończenie kontynuacji inżynierskiej

Data: 14 października 2026 r. Pakiet roboczy 0.6.2; bez publikacji wydania 1.0.0.

## Wykonane poprawki

1. CRAM wymaga jawnej referencji FASTA. Brak pliku, błędna sekwencja referencyjna i brak argumentu są sprawdzane rzeczywistymi plikami, także przez CLI.
2. Czytnik awaryjny BAM i kontrola poprzedzająca pysam odrzucają brak znacznika końca BGZF. CRAM 2.1, 3.0 i 3.1 ma osobną kontrolę końca pliku. Kontrole obejmują także ucięcie danych i uszkodzenie CRC.
3. CDS bez `protein_id` są jawnie liczone jako nieweryfikowalne. Wieloczęściowe modele nie zwiększają mianownika o każdy segment.
4. Archiwum źródłowe zawiera potrzebne moduły walidacyjne i małe dane testowe. Wcześniejszy pakiet kończył zbieranie testów czterema błędami brakujących modułów; poprawiony pakiet wykonuje testy.
5. Uaktualniono README, opis metod i ograniczeń, instrukcję instalacji, podsumowanie wyników oraz manuskrypt. Poprzednie raporty pozostały jako oznaczone materiały historyczne.

## Wyniki wykonanych kontroli

| Kontrola | Wynik |
| --- | --- |
| Pełny zestaw testów kodu | 147 zaliczonych, 0 błędów, 0 pominięć |
| Świeża instalacja wheel | 147 zaliczonych, import z `site-packages` |
| Świeża instalacja z archiwum źródłowego | 143 zaliczone, 4 jawne pominięcia opcjonalnych danych Medaka |
| Minimalna instalacja bez pysam | Poprawna obsługa BAM i zgodność 16 rzeczywistych wariantów |
| Rzeczywiste odczyty ONT/Illumina | 899 476 odczytów, 299 615 589 zasad, 2 izolaty |
| SAM, BAM/pysam, awaryjny BAM, CRAM | Identyczne wyniki dla 20 wariantów i obu technologii |
| Osobny licznik alleli | 40/40 zgodnych porównań; sześć pól liczników w każdym |
| CLI CRAM | Zgodność z API dla obu izolatów |
| E. coli, pełna adnotacja | 4294 zgodne translacje, 0 niezgodnych, 24 nieweryfikowalne grupy |
| Drożdże, pełna adnotacja | 5974 zgodne, 0 niezgodnych, 53 nieweryfikowalne grupy |
| Wieloegzonowe modele drożdży | 282 zgodne CDS; 359 granic z kontrolą fazy |
| Celowo uszkodzone pełne adnotacje drożdży | Wykryte wszystkie cztery wprowadzone niezgodności |

Cztery pominięcia w testach dystrybucji wynikają z braku osobno licencjonowanych danych Medaka w pakiecie kodu. Z kompletnym zestawem wejść wykonano wszystkie 147 testów. Nie pomijano testów, które zakończyły się niepowodzeniem; zachowano logi fazy błędów i poprawnych przebiegów.

## Znaczenie wyników

Porównania odczytów dotyczą *C. lari* ATCC 35221 i *C. jejuni* ATCC 33560. Wykorzystano znane zmiany między szkicami ONT i sekwencjami kuratorowanymi: 16 SNV, trzy insercje i jedną delecję. Analizowano deterministyczne początki przebiegów: około 100 mln zasad ONT oraz 200 tys. par Illumina na izolat. Zweryfikowano nazwy, kolejność par, liczbę odczytów, długości i skróty danych. Nie wykonano nowego polerowania genomów.

Zgodność liczników sprawdza implementację. Nie jest oszacowaniem czułości biologicznej, nie stanowi potwierdzenia poprawności mapowania i nie daje 40 niezależnych replik biologicznych. Szczególnie ograniczający jest udział odczytów mapujących się w podzbiorze ONT *C. lari*: 22 036 z 50 972. Przyczyny nie badano; nie przypisano jej zanieczyszczeniu ani innemu mechanizmowi.

W pierwszym przygotowaniu jeden CRAM był niekompletny i kończył się po 380 000 rekordów. Ponowne kodowanie sekwencyjne dało pełne 400 034 rekordy, potwierdzone kontrolą końca i odczytem całości. Zachowano skrót wadliwego pliku i log błędu. Zmieniono skrypt przygotowania tak, aby wykonywał operacje kodeków kolejno i sprawdzał wyniki. Nie udowodniono szczegółowej przyczyny wcześniejszego uszkodzenia.

Adnotacja drożdży obejmuje oba kierunki, wieloegzonowe CDS i kody genetyczne 1 oraz 3. Osobny walidator nie importuje AssemblyTrace ani Biopython. Nadal korzysta z tych samych danych referencyjnych, więc nie jest niezależnym doświadczeniem biologicznym.

## Zakres zamknięty i pozostałe ograniczenia

Ukończono lokalne etapy inżynierskie objęte kontynuacją: poprawki, wskazaną walidację, dokumentację, instalacje i przygotowanie pakietu. Niezależna próba użytkowa została wyłączona zgodnie z poleceniem i nie jest oznaczona jako wykonana.

Nie deklaruje się pełnej walidacji biologicznej, wsparcia wszystkich konwencji eukariotycznych, czułości dla nieznanych błędów genomowych ani gotowości publikacyjnej 1.0.0. Pozostają odrębne kwestie: rzeczywiste odczyty dla *Pseudoterranova*, szersza walidacja biologiczna, uruchomienie CI na innych systemach oraz autorska akceptacja i publikacja. Nie wysłano manuskryptu ani nie opublikowano oprogramowania.

## Materiały

Pakiet kodu i dowodów zawiera źródła, testy, wheel/sdist, manuskrypt, dokumentację, logi, tabelę 40 porównań i manifesty. Osobne archiwum wejść zachowuje podzbiory FASTQ i dane referencyjne; nie zmienia warunków licencji źródłowych. Duże pośrednie SAM/BAM/CRAM można odtworzyć zapisanymi poleceniami. Szczegółowe procedury i źródła podano w `docs/VALIDATION.md`.
