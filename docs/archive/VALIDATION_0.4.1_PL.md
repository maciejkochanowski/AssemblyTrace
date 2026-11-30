# AssemblyTrace 0.4.1 — niezależna walidacja na opublikowanych błędach genomów

**Data:** 2026-10-08. **Status:** wykonana walidacja ograniczona do znanych, opublikowanych fragmentów oraz rzeczywistych genomów. Nie ukończono walidacji całogenomowej czułości zmian polishingu ani obsługi CRAM w środowisku z `pysam`.

## Cel i jednostki oceny

Rozdzielono (a) identyfikację tożsamości całych assembly, (b) poprawność ekstrakcji zdarzeń SNV/indel z alignmentów, (c) działanie dekodera BAM, (d) interpretację dowodów z odczytów i (e) rzeczywistą czułość odkrywania biologicznych zmian polishingu. **Te estymandy nie są zamienne.**

## Zewnętrzny biologiczny zbiór odniesienia

Bouras G. i wsp., *How low can you go? Short-read polishing of Oxford Nanopore bacterial genome assemblies*, Microbial Genomics 2024, DOI: [10.1099/mgen.0.001254](https://doi.org/10.1099/mgen.0.001254). Źródło: [repozytorium autorów](https://github.com/gbouras13/depth_vs_polishing_analysis/tree/main/ont_assemblies). Opublikowano 37 błędnych nukleotydów w 32 zdarzeniach na tle dziewięciu genomów bakteryjnych; osiem genomów zawiera opublikowane pliki `.errors` (jeden nie zawierał błędów). Dla tej walidacji pobrano z plików `.errors` **31 wyrównanych okien** zawierających **32 zdarzenia** i **37 różniących się zasad**. Jedno okno zawiera dwa SNV. Zachowano rzeczywiste, opublikowane sekwencje po obu stronach zmian, bez generowania sztucznych mutacji. SHA1 obiektów źródłowych Git w `validation/published_truth/SOURCE_MANIFEST.tsv`; SHA256 zrekonstruowanego TSV w JSON.

**Ważna orientacja:** autorzy podają górny wiersz jako genom ONT-only, dolny jako kuratorowany genom referencyjny. Przy kierunku ONT → referencja otrzymano **17 SNV, 14 insercji i 1 delecję**; w opisie błędów oryginalnego ONT jest odwrotnie: 14 delecji i 1 insercja. Suma zmienionych nukleotydów = 37. Nie należy mylić 31 okien, 32 zdarzeń i 37 nukleotydów.

### Test A: podane przez autorów alignmenty biologiczne

`validation/validate_published_truth_windows.py` niezależnie wyprowadza zdarzenia z par wyrównanych znaków, konstruuje PAF `cs`, a następnie sprawdza wynik `assemblytrace.change.parse_cs_paf()` względem sekwencji FASTA. **Wynik: 32/32 zdarzenia zgodne typem i allelem, 0 FN, 0 FP**; 15 zdarzeń indelowych oznaczono jako potencjalnie przesuwalne w powtórzeniach. Kontrole bez zmian, złożone z 31 autentycznych sekwencji zestawionych z samymi sobą: **0/31 fałszywych zdarzeń**. Nie jest to test swoistości na reprezentatywnym tle genomowym.

### Test B: niezależny alignment Biopython

`validation/validate_independent_alignment_pipeline.py` ponownie dopasowuje *niegapped* sekwencje 31 okien algorytmem Biopython `PairwiseAligner` (global; match 2, mismatch −3, gap open −5, extend −1), tworzy PAF `cs` i porównuje zdarzenia do opublikowanej klasy i długości. **32/32 zgodne typem i długością, 0 FN, 0 FP**; w **15/31 oknach** istnieje więcej niż jedno równie optymalne dopasowanie (maksimum 16). Zatem **nie wolno deklarować jednoznacznych współrzędnych** ani 100% czułości całogenomowej. Wynik jest warunkową zgodnością przy znanych oknach i niezależnym alignerze, nie samodzielnym odkrywaniem błędów z surowego genomu.

### Rzeczywisty genom Pseudoterranova decipiens

Ponownie wykonano analizę na prawdziwych plikach projektu (nie dołączonych do archiwum): `6polished.fasta.bin`, `Pseudoterranova_decipiensKO1.fasta.bin`, `Pseudoterranova_decipiens_genome.fasta.txt`. Biopython i AssemblyTrace uzgodniły 5934/5934 dokładnych kontigów w pierwszej parze; w drugiej 5901 identycznych sekwencji, a 33+10 rekordów pozostało nieuzgodnionych. **Nie są to potwierdzone zmiany jednej rundy polishingu.** Raport `validation/results/pseudoterranova_v041.json`.

### Autentyczne BAM i dane Illumina

Wersja 0.4.1 ponownie odczytała publiczny BAM `nanoporetech/medaka/.../medaka_to_ref.bam`: **25/25 rekordów** zgodnie z niezależnym odczytem ramek BGZF w Biopython. Jest to BAM z dopasowaniami konsensusów, a **nie** surowych odczytów ONT, bez bazowych jakości. Ponowiono kontrolę trzech autentycznych alignmentów Illumina NA12892, ale nie jest to reprezentatywna próba walidacyjna. Wyniki `validation/results/external_bam_v041.json` i `validation/results/pseudoterranova_v041.json`.

### CRAM i pysam

W aktualnym środowisku `pysam` nie był zainstalowany; próba instalacji `pysam==0.23.3` zakończyła się niepowodzeniem z powodu braku rozwiązywania nazw sieciowych (pip). **Nie wykonano dekodowania rzeczywistego CRAM.** Zidentyfikowano i naprawiono błąd: ścieżka referencji nie była przekazywana do `pysam.AlignmentFile` podczas odczytu nagłówka CRAM. Nowy test kontraktowy potwierdza przekazanie argumentu, ale **nie jest testem rzeczywistego pysam/CRAM**. Dodano `validation/validate_cram_pysam.py` oraz workflow GitHub Actions, które umożliwiają wykonanie rzeczywistego testu integracyjnego po uruchomieniu w środowisku z pysam. **Workflow nie został uruchomiony w tej sesji.**

### Odczyty ONT i Illumina z projektu P. decipiens

Publiczny [BioProject PRJNA1014214](https://www.ncbi.nlm.nih.gov/bioproject/1014214) potwierdza obecność ONT i Illumina oraz finansowanie NCN. Użytkownik wcześniej pokazał sześć FASTQ w *nieopublikowanym* depozycie Zenodo. Pliki FASTQ i próbko-zgodne BAM/CRAM nie były dostępne w obecnym środowisku. Wyszukiwanie Drive nie ujawniło dopasowanych BAM/CRAM; nie można ich wygenerować z niedostępnych FASTQ. **Nie wykonano walidacji odczytowej dla tej próbki.**

## Wniosek o czułości

**Wykonane:** warunkowa zgodność ekstrakcji zdarzeń z niezależnie opublikowanych alignmentów biologicznych: 32/32 zdarzenia i 37/37 zmienionych zasad; 31 okien w 8 genomach. **Niewykonane:** estymacja czułości i swoistości *de novo* wykrywania rzeczywistych błędów polishingu w całym genomie, z ortogonalnym ground truth i dopasowanymi odczytami. W szczególności 32/32 **nie** jest oszacowaniem czułości wobec nieznanych zmian biologicznych; próba została dobrana na podstawie uprzednio wykrytych błędów, a alignments są znane albo uzyskane niezależnym alignerem na wyciętych oknach. Bez niezależnego mianownika zmian, oceny pominiętych regionów i danych odczytowych nie można uczciwie podać takiej czułości.

## Reprodukcja

```bash
python -m pip install -e '.[validation,test]'
PYTHONPATH=src:. python validation/validate_published_truth_windows.py
PYTHONPATH=src:. python validation/validate_independent_alignment_pipeline.py
PYTHONPATH=src:. python validation/validate_external_bam.py --bam validation/external/medaka_to_ref.bam
PYTHONPATH=src:. pytest -q
# W środowisku z pysam, nieprzeprowadzone tutaj:
python -m pip install 'pysam>=0.22'
PYTHONPATH=src:. python validation/validate_cram_pysam.py
```

## Kryteria zamknięcia wersji 1.0.0

1. Udokumentowana para assembly z jednej rundy polishingu i dopasowane odczyty ONT/Illumina z potwierdzonym sample mapping.
2. Niezależny, ortogonalny ground truth (np. kuratorowane referencje/HiFi) i testy obejmujące wszystkie regiony możliwe do oceny, z liczbą FN i FP.
3. Realny test `pysam`/CRAM, wraz z porównaniem BAM/SAM/CRAM na tym samym zestawie.
4. Ocena normalizacji indeli, wieloznaczności, strukturalnych split/merge, mapowania haplotypów i próbek z powtórzeniami.
5. Reprodukowalne wersje programów, sprawdzone zależności i niezależny przegląd kodu.

**Status końcowy:** rozszerzona walidacja zakończona w zakresie dostępnych biologicznych okien i BAM; całościowa walidacja naukowa nie została zamknięta. Nie deklarować gotowości 1.0.0/JOSS.
