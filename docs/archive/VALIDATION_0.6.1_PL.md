# AssemblyTrace 0.6.1 — niezależna walidacja na dostępnych danych (12.10.2026)

## Cel i jednostka analizy

Celem było sprawdzenie poprawności narzędzia na rzeczywistych genomach *Pseudoterranova decipiens* i małych, autentycznych plikach sekwencjonowania udostępnionych publicznie. Jednostkami walidacji są **pliki FASTA, artefakty i alignmenty**, a nie niezależne biologiczne próbki. Weryfikowano rozpoznawanie tożsamości, liczenie alleli i bezpieczną obsługę braków. Nie estymowano biologicznej czułości i swoistości wykrywania błędów polishingu.

## 1. Uruchomione kontrole

| Analiza | Bezpośredni wynik AssemblyTrace | Niezależna kontrola | Interpretacja |
|---|---|---|---|
| `6polished.fasta` ↔ `Pseudoterranova_decipiensKO1.fasta` | 5 934/5 934 dopasowanych kontigów; równoważne sekwencje; pliki różne bajtowo | Biopython + BLAKE2b-256: 5 934 wspólne kopie, identyczna kolejność sekwencji | Zmiana nagłówków nie jest zmianą genomu |
| `KO1` ↔ późniejszy genom | 5 901 jednoznacznych par; różne zbiory sekwencji | Biopython: 5 901 wspólnych kopii; 33 wyłącznie w KO1 i 10 wyłącznie w późniejszym FASTA | Nie przypisywać 43 nieuzgodnionym kontigom SNV/indeli bez alignmentu |
| Rozmiar drugiej pary FASTA | 140 318 848 → 140 110 440 bp; 5 934 → 5 911 kontigów | Niezależny parser FASTA | Zmiana netto −208 408 bp i −23 kontigi |
| Publiczny Medaka ONT FASTQ | Testy z autentycznym odczytem 634 bp | Biopython FASTQ: 1 odczyt, 634 wartości jakości | Dane rzeczywiste, ale test wariantowy półsyntetyczny; nie ma ortogonalnej prawdy wariantowej |
| Publiczny Medaka BAM | 25 rekordów, w tym 7 bez SEQ; brak błędnej klasyfikacji allelu dla takich rekordów | Niezależny dekoder struktury BAM (gzip/struct): 25 i 7 | To alignmenty konsensusowe, nie surowe ONT |
| Publiczny Illumina SAM z SRR26899115 | Dla każdej z 2 SNV: 7 ALT, 0 REF, 0 OTHER; orientacje 5/2 i 3/4 | Niezależny parser CIGAR/Phred: identyczne wyniki | 14 rekordów alignmentu, brak kryptograficznego dowodu referencji |
| BUSCO JSON z projektu vs oba FASTA | `evidence=unknown`, brak porównywalnych metryk i fingerprintu | Bezpośrednia kontrola kluczy i zawartości JSON | Nie można retrospektywnie przypisać raportu do konkretnego FASTA |
| GFF3 z `%2C` w Parent | Po poprawce brak fałszywego `MISSING_PARENT` | Dwa testy kontrolne: jeden i dwóch rodziców | Wykryto i naprawiono błąd parsowania poprawnej składni GFF3 |

Wyniki zapisano w `validation/results_v061_*.json` i `validation/qc_audit_*/audit.json`. Pomiary Identity Engine w tej sesji były pojedynczymi uruchomieniami, nie benchmarkiem statystycznym.

## 2. Testy i regresje

W pełnym lokalnym środowisku, z dwoma dodatkowymi plikami Medaka pobranymi od oryginalnego wydawcy, wykonano **118/118 testów** (`pytest`, Python 3.13). Testy obejmowały m.in. rzeczywisty ONT FASTQ, publiczny BAM Medaka, rzeczywisty Illumina SAM i dwie nowe regresje GFF3.

Po usunięciu z dystrybuowanego pakietu dwóch plików Medaka (odrębna licencja upstream) testy wymagające tych plików powinny być pominięte; po pobraniu ich skryptem `validation/fetch_public_medaka.py` zestaw można wykonać ponownie. **Testy automatyczne nie zastępują walidacji biologicznej.**

## 3. Ustalone źródła i integralność

- Autentyczny ONT FASTQ: [`nanoporetech/medaka`, `bc_model_scrape_minknow.fastq.gz`](https://github.com/nanoporetech/medaka/blob/master/medaka/test/data/bc_model_scrape_minknow.fastq.gz), SHA-256 `5339fad8a997dd255ceb4cdfd184140045b8127817443d034c15f7cf7fe7ed26`.
- Publiczny BAM: [`nanoporetech/medaka`, `medaka_to_ref.bam`](https://github.com/nanoporetech/medaka/blob/master/medaka/test/data/tandem/truth/decompose/medaka_to_ref.bam), SHA-256 `c27e5e3ac9ddb51cb5687d662c28eff8bc815d8391219e1132b87a3aa183bace`.
- Autentyczny Illumina SAM: 14 alignmentów z ENA [`SRR26899115`](https://www.ebi.ac.uk/ena/browser/view/SRR26899115), wygenerowanych w poprzednim etapie za pomocą minimap2; SHA-256 skompresowanego wycinka `5f9bf13bd74617dc05ea1a24bb37d9202703011019c065b6b702cbfaebaf76f6`.
- Genomy *P. decipiens*: rzeczywiste pliki udostępnione w projekcie; manifest ich rozmiarów i wyników znajduje się w `validation/results_v061_independent_biopython.json`.

Pliki Medaka **nie są redystrybuowane** w archiwum źródłowym AssemblyTrace. Są objęte odrębnymi warunkami Oxford Nanopore Technologies Public License 1.0; skrypt pobierający weryfikuje oryginalne identyfikatory Git blob SHA-1.

## 4. Co nadal pozostaje poza zakresem potwierdzenia

1. **Pełna biologiczna czułość Read Evidence na ONT**: dostępny rzeczywisty odczyt nie ma niezależnie ustalonego genotypu w testowanych pozycjach. Medaka BAM to alignmenty konsensusowe. Nie ma podstaw do podawania sensitivity/precision dla naturalnych wariantów ONT.
2. **Pełny bezpośredni audyt RefSeq**: brak w bieżącym środowisku kompletnych plików GFF3/FASTA/FAA `GCF_000005845.2`. Wcześniejsze niezależne wyniki 4 294/4 294 zgodnych translacji nie są ponownym uruchomieniem aktualnego AssemblyTrace.
3. **CRAM przez CLI**: w bieżącym środowisku brak `pysam` i pliku CRAM z odpowiednią referencją; test kontraktowy nie jest testem rzeczywistego dekodowania.
4. **Zmiany strukturalne, haplotypy i błędy w długich powtórzeniach**: poza zwalidowanym zakresem. Równoważność orientacji liniowego kontigu nie oznacza równoważności rotacji genomu kolistego.
5. **Historyczna autentykacja pochodzenia QC**: nie można jej odtworzyć z samych metryk lub sum plików. Wymagany prospektywny manifest wykonania.

## 5. Odtwarzalność

```bash
python -m pip install -e '.[test,validation]'
python -m pytest -q
python validation/fetch_public_medaka.py  # oddzielna licencja upstream
python validation/validate_public_inputs_v061.py --output validation/results_v061_public_inputs.json
python -m pytest -q tests/test_real_ont_read_v060.py tests/test_real_external_bam_v060.py tests/test_public_validation_v061.py

# Gdy lokalnie dostępne są trzy pełne FASTA projektu:
python validation/independent_pseudoterranova_v061.py \
  --polished /path/to/6polished.fasta \
  --ko1 /path/to/Pseudoterranova_decipiensKO1.fasta \
  --later /path/to/Pseudoterranova_decipiens_genome.fasta \
  --output validation/results_v061_independent_biopython.json

# Po odzyskaniu pełnego RefSeq i autentycznych BAM/CRAM:
python validation/validate_refseq_full_v060.py --out validation/results/refseq_full_v060.json
```

## 6. Konkluzja

AssemblyTrace 0.6.1 uzyskał niezależne potwierdzenie tożsamości sekwencji na pełnych genomach oraz zgodności z niezależnym parserem w małym, rzeczywistym zbiorze alignmentów Illumina. Dodatkowo usunięto błąd GFF3 związany z zakodowanymi przecinkami w identyfikatorach. **Nie jest naukowo uzasadnione twierdzenie, że zamknięto pełną biologiczną walidację ONT, RefSeq lub CRAM.**
