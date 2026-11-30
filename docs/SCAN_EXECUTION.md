# Reliable batch execution and compact census accounting

## Scan completion

`scan` uses a tenth output, `scan-summary.json`, as a completion marker. After
all destination safety checks and before replacing any export, it writes an
explicit `complete=false` record with the new run identity. The completed
record is published only after the full JSON, HTML, tables, provenance,
lockfile and change tracks have been written. A failed repeated scan retains
an incomplete marker and cannot reuse a previous completion record, even if
replaced outputs have the same byte sizes. Rejected unsafe destinations and
failure to publish the initial marker leave existing outputs untouched.
The schema is
`assemblytrace.scan-summary.v1`. It carries the scan UUID, creation time, project
path, package version, source-code digest, Git commit/dirty state when available,
minimal version records, per-file attributions, integrity findings and verdict.
It does not contain pairwise event arrays, raw sequences or detailed evidence
arrays. The full `scan.json` remains the source of those details.

The summary records each other output's relative path and byte size. This is a
completion manifest, not a cryptographic integrity proof of those outputs. At
most the first 30 verdict findings are retained, with `findings_total` giving
the full count; all per-file attributions and integrity rows remain present.

`source.python_sources_sha256` hashes a canonical mapping from every package
Python module name to its SHA256. It identifies actual code bytes even when a
checkout is dirty or the package was installed without Git metadata. A Git
commit alone does not identify uncommitted changes.

## One fresh run per execution

```bash
python validation/scan_runner.py /data/project \
  --out /results/project/run_20261111_001 \
  --source-root /path/to/AssemblyTrace \
  --python /path/to/environment/bin/python \
  --threads 4 --timeout-seconds 25200 --full-hash
```

The `--out` directory must not already exist and must lie outside the scanned
project. This prevents stale outputs from being accepted as fresh and prevents
the wrapper's changing logs from becoming input artefacts. The scanner's
outputs are under `--out/audit/`; stdout, stderr and `run-status.json` are beside
that subdirectory. Raw input contents are not changed. Normal scanner descriptor
caching can create `.assemblytrace/cache` in a writable input project.

The source-root option explicitly selects code for the child interpreter. The
wrapper records that interpreter's version, executable, import path, Biopython
and optional pysam versions; source commit/digest; exact command; scheduler job
identifiers; timeout; UTC start/end times; and monotonic elapsed time. It also
records the SHA256 of the wrapper script itself. Unrelated environment
variables and secrets are not copied into the execution record.

`--profile` runs the child under the standard-library cProfile profiler and saves
`scan-profile.pstats` when it exits normally (including audit exit 2). Profiling
adds overhead; use a separate unprofiled run for final runtime measurements. A
forcibly terminated process may not finish writing profiling statistics.

| Child result | Execution state | Wrapper exit | Audit verdict |
|---|---|---:|---|
| Complete outputs, valid final record and CLI summary, child exit 0 | `completed` | 0 | `pass` or `review` |
| Complete outputs, valid final record and CLI summary, child exit 2 | `completed` | 0 | `fail` |
| Child exit 0 or 2 but incomplete, inconsistent or invalid output | `incomplete` | 1 | null |
| Exception or other unexpected child exit | `failed` | 1 | null |
| Per-run timeout | `timeout` | 124 | null |
| Interrupt or scheduler termination received by the wrapper | `interrupted` | 130 | null |

Completion requires all nine full outputs with matching manifest sizes, a valid
compact schema, the expected project path, matching source identity before and
after execution, and agreement between the final CLI summary, compact verdict
and process exit code. It is an execution check, not independent validation of
the scientific findings. A killed wrapper can leave `execution_status=running`;
that state is never counted as completed.

The child runs in its own POSIX session/process group. Timeout and interrupt
cleanup targets that group only, including descendants. On Windows the wrapper
creates a separate process group and uses `taskkill /PID <its-child> /T /F`.
It does not issue name-based or system-wide kill commands.

In a Slurm script, make the wrapper the final process:

```bash
exec /path/to/environment/bin/python /path/to/AssemblyTrace/validation/scan_runner.py \
  "$PROJECT" --out "$RUN_DIRECTORY" --source-root /path/to/AssemblyTrace \
  --threads "${SLURM_CPUS_PER_TASK:-4}" --timeout-seconds 25200
```

Set the scheduler wall-time above the wrapper timeout, allowing startup and
cleanup time. Do not append a command that hides its exit status. A completed
audit with a negative verdict remains completed execution; `set -e` around the
raw scanner alone does not express that distinction.

## Census accounting

```bash
python validation/census_summary.py /results/deposit1/run001 /results/deposit2/run001 \
  --output /results/census.json
```

The result uses `assemblytrace.census-summary.v2` and retains a row for every
candidate. Included deposits have at least one assembly version and one file
from the protocol's version-bound categories. Missing scans, incomplete outputs,
timeouts, failed/interrupted/running executions and scientific exclusions have
separate reasons. Duplicate resolved input directories are rejected. Each row
records the result file, execution evidence, run UUID and source identity when
available.

The reader prefers `scan-summary.json`. An incomplete or invalid compact result
does not fall back to an older full report. If `run-status.json` is present, its execution must
be completed and its scan UUID must agree. Historical runs without a compact
record can use `scan.json` only when all nine legacy outputs exist and are
nonempty; these rows are labelled `legacy_outputs_present`, not freshly verified
execution. Reading a large legacy full JSON still needs enough memory for that
file; new compact outputs avoid this cost.

Counts describe the selected deposits and the stated file-level endpoint. An
audit flag is not automatically a confirmed error by a depositor; missing or
failed executions are not negative findings.
