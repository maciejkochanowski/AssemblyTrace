# Instalacja i szybki start

Wymagania deklarowane: Python >=3.10 i Biopython >=1.81,<2. Zakres wsparcia systemowego obejmuje Linux; zamierzona bazowa macierz Pythona to 3.10–3.13. Faktycznie wykonane instalacje i kombinacje wersji podaje [VALIDATION.md](VALIDATION.md). Nowsze wersje Pythona oraz natywne Windows i macOS pozostają niesprawdzone.

Z katalogu repozytorium w powłoce Linux:

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test,bam,validation]'
assemblytrace --version
python -m pytest -q
```

Instalacja podstawowa: `python -m pip install .`. Dodatek `bam` instaluje pysam. BAM można czytać także sekwencyjnym dekoderem bez pysam; CRAM wymaga pysam i jawnego `--reference`. AssemblyTrace nie wykonuje mapowania odczytów ani dopasowania genomów.

Kompletny przykład offline dla wszystkich komend publicznych znajduje się w [README](../README.md#offline-quick-start-and-command-examples). Używa nowego katalogu tymczasowego i małych danych syntetycznych, bez nadpisywania wejść. Oczekiwane wyniki podano bezpośrednio pod poleceniami. Wynik `capture-run` z plikiem demonstracyjnym nie jest raportem prawdziwego QC.

| Komenda | Wymagane wejście | Najważniejsza interpretacja |
|---|---|---|
| `identity before.fa after.fa` | Dwa DNA FASTA | Zgodność multizbioru liniowych sekwencji; liczba kopii ma znaczenie. |
| `snapshot` / `capture-run` / `resolve` | FASTA i jawne artefakty / manifest | Zgodność sum plików nie uwierzytelnia użycia wejścia przez program. |
| `release-check` (alias `audit`) | `--assembly` lub jednoznaczny `--project-dir` | `local_consistency_status` i ogólny `status` to różne oceny. |
| `annotation` | `--assembly`, `--gff`; opcjonalnie `--faa`, `--cds` | Brak mapowania i modele nieocenialne nie są zgodnymi białkami. |
| `changes` / `paf-changes` | Dwa FASTA / PAF z `cs` | PAF obsługuje obie orientacje i proste indele; obie FASTA pozwalają sprawdzić sekwencję. |
| `normalize-indels` | JSON wariantów, `--reference` | Normalizacja reprezentacji nie dowodzi biologicznej poprawności wariantu. |
| `read-evidence` | JSON; `--ont` lub `--illumina` do liczenia | SNV i proste indele; domyślnie jednostką jest rekord dopasowania. |

Dla PAF można użyć zewnętrznego minimap2: `minimap2 -cx asm5 --cs=long before.fa after.fa > aligned.paf`. Następnie `assemblytrace paf-changes aligned.paf --before before.fa --after after.fa --output variants.json`. Bez obu FASTA sekwencja nie jest zweryfikowana.

`--counting-unit template` grupuje odczyty po kontigu i nazwie, w tym nakładające się pary; nie usuwa duplikatów PCR/UMI. MAPQ=255, brak jakości i niedostateczne pokrycie flank nie stanowią wsparcia allelu. `no_coverage` oznacza brak kandydatów przecinających pozycję, a `no_usable_coverage` obecność kandydatów bez użytecznej obserwacji po filtrach. `not_evaluated` nie jest zerowym pokryciem. Zgodność `@SQ` i FASTA nie uwierzytelnia pochodzenia dopasowań.

`release-check` zapisuje `audit.json`, `issues.tsv` i `report.html` ze wspólnymi `run_id` i `created_utc`. Wykryta niezgodność daje `fail` i kod 2. Nierozstrzygnięte pochodzenie daje `review`, domyślnie kod 0, a z `--fail-on-review` kod 3. Błędne wejście daje kontrolowany komunikat i kod 2. `--expect plik` wymaga istnienia konkretnego pliku. Nieobecne opcjonalne wejścia nie są potwierdzeniem poprawności ani automatycznym błędem kompletności projektu.

Manifest `snapshot` lub `capture-run` nadal ma `input_binding=not_verified`; nie istnieje komenda gwarantująca uwierzytelnienie historycznego użycia genomu. Można dostarczyć brakujące pliki, poprawić błędy, sprawdzić sumy i przejrzeć jawne wyłączenia. Warstwy odbioru uruchamia `python validation/run_release_acceptance.py --inputs acceptance-inputs.json --out nowy-katalog --tier full`. Warstwy `fast`, `integration`, `full` są kumulatywne; brak wymaganych danych daje `NOT_RUN`, a nie zaliczenie. Wymagany jest pakiet zainstalowany w `site-packages`, zgodny z wersją i sumami wskazanego wheel. Schemat manifestu i nowe flagi samodzielnych przebiegów opisuje [SUPPORTED_INPUTS.md](SUPPORTED_INPUTS.md#validation-entry-points). Szczegóły formatów i współrzędnych: [SUPPORTED_INPUTS.md](SUPPORTED_INPUTS.md). Dane opcjonalne Medaka pobiera `python validation/fetch_public_medaka.py`; zachowują licencje źródłowe i nie są domyślnie redystrybuowane.


## October 2026 repair contract (version 1.0.0)

Comparison APIs reject each zero-record FASTA with `ValueError` containing `No FASTA records` and its path. CLI `changes`/`paf-changes` return 2, create no new result and retain an existing report with a warning. PAF without FASTAs remains available with sequence validation not evaluated.

Translation and supplied FAA independently omit at most one terminal `*`, exactly once. Different normalized sequences are mismatches; equal sequences retaining a STOP are `not_evaluable` with reason `unexpected_internal_stop`. Partial/pseudo/translation-exception exclusions remain. Tests cover gzip, each empty input position, both strands, multipart phases, alternative starts and codes 1/4/11.

The validation-only strict RefSeq oracle has its own GFF reader and uses `cds=True`; it never imports the auditor's parser or STOP helper. It shares Biopython, which limits backend independence. A strict exclusion need not equal an auditor mismatch. Every acceptance tier requires all eleven post-audit cases. The sdist README validator checks citation, source and wheel/installed versions.

Final archive results are in the dated external acceptance report. Historical runs retain their dates and do not certify later builds. Full project FAA, original QUAST and authenticated historical input binding remain separate material gaps when unavailable. Valid `review` is an audit result for insufficient provenance. No genotype truth, experimental gene function or unknown genome-error sensitivity is established.
