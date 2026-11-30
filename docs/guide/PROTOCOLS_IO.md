# Auditing the assembly versions of a genome project and the files made from them with AssemblyTrace

This text is prepared for protocols.io. Each part below corresponds to a field of the protocols.io editor; each step
can be pasted as one protocols.io step, with its command block as a code component and its expected result and note as
step comments. The full user guide with screenshots is at
<https://maciejkochanowski.github.io/AssemblyTrace/guide/>.

## Title

Auditing the assembly versions of a genome project and the files made from them with AssemblyTrace

## Abstract

Genome projects accumulate several assembly versions (drafts, polishing rounds, curated copies, copies with renamed
contigs for submission) and many files made from one of them: annotations, predicted proteins, read alignments,
variant calls and QC reports. File names and notes do not always say which version a file belongs to. This protocol
uses AssemblyTrace, an open-source Python tool, to find the assembly versions of a project folder by their GA4GH
seqcol digests, list the exact differences between versions, and determine which version each file is consistent
with, using only evidence tied to the reference sequence. The result is a self-contained HTML report with an overall
result (PASS, REVIEW or FAIL), each finding with a suggested action, machine-readable tables, W3C PROV and RO-Crate
provenance records, and a lockfile to verify the files later. The protocol gives two routes: a browser route that needs
no installation and keeps the files on the user's computer, and a command-line route for large genomes, pipelines and
declaring the release. Following it before annotation, submission or archiving shows whether the files intended to
go together were made from the same assembly version.

## Guidelines

- Run the audit on a folder that holds every assembly version you used and every file made from them. Versions that
  are not in the folder cannot be recognised.
- Keep the scripts, job logs and workflow records that made the files in the folder. AssemblyTrace reads them to
  establish which version was made from which.
- Declare the release (the version to be used or submitted) with `--latest` on the command line whenever the records
  do not make it clear. The browser route cannot declare it.
- Read the result as follows. PASS: every file is intact and nothing contradicts the latest version or the workflow
  records. REVIEW: nothing is clearly broken, but some questions could not be settled from the files alone. FAIL: at
  least one file is damaged, out of date or contradicts the records.
- "Undecided" is a valid answer: the file's content fits two or more versions equally well. It is not an error of the
  tool.
- Raw reads (FASTQ) are listed but never attributed to a version: reads carry the sample's alleles whichever version
  they were aligned to.
- AssemblyTrace does not assemble, map, polish or call variants, and does not decide which version is biologically
  correct.

## Materials

**Software**

- AssemblyTrace 1.1.0, MIT licence. Browser app: <https://maciejkochanowski.github.io/AssemblyTrace/>. Python
  package: `assemblytrace` on PyPI. Source: <https://github.com/maciejkochanowski/AssemblyTrace>. Archive:
  <https://doi.org/10.5281/zenodo.24668118>. A Bioconda package is coming soon.
- For the command-line route: Python 3.10 or newer on Linux, macOS or Windows. Biopython and, except on Windows,
  pysam are installed with AssemblyTrace.
- For the browser route: a current desktop web browser with WebAssembly support and network access on the first visit
  (about 20 MB is downloaded once and cached).
- Optional: git, to obtain the example data; a spreadsheet program or any TSV reader for the tables.

**Hardware**

- Any desktop or laptop computer for the browser route with small and medium genomes (bacterial, fungal and similar
  projects). The browser tab can use a few gigabytes of memory at most.
- A workstation or server for large genomes (hundreds of megabases or more) and large BAM files, on the command-line
  route.

**Example data**

- `examples/` in the source code: two versions of a tiny assembly that differ in one base, a third FASTA file and six
  other files. The browser app runs the same files with "Try the example project" and "Compare the example pair".
- `validation/make_example_project.py` in the source code writes a richer project: a draft, a polished version, a
  copy with renamed contigs, an annotation made on the draft, proteins and an alignment made from the polished
  sequences, variant calls against the draft, QUAST and BUSCO reports and the polishing script.

## Before start

- Gather every assembly version of the project into one folder (subfolders are fine): the draft, each polishing round,
  scaffolded or curated versions and renamed copies. FASTA files may be gzipped.
- Put the files made from the assemblies in the same folder: GFF3 or GTF annotations, protein FASTA, SAM, BAM or CRAM
  alignments, VCF files, QUAST and BUSCO reports, and the scripts and logs that made them.
- Decide which FASTA file is the release and note its path relative to the project folder, for example
  `assembly/final_renamed.fa`.
- Choose an output folder outside the project folder for the command-line route.
- The scan does not change your files. On the command line it keeps a cache in `.assemblytrace/` inside the project
  folder when the folder is writable.

## Steps

### Section 1. Browser route (no installation)

**Step 1. Open the browser app.**

Go to <https://maciejkochanowski.github.io/AssemblyTrace/> and wait for the status line below the page header.

- Expected result: the status line below the page header reads "Ready: AssemblyTrace 1.1.0 is loaded".
- Note: the page downloads only the Python runtime (Pyodide, from the jsDelivr CDN) and AssemblyTrace itself. Your
  files are read inside the browser tab and are never uploaded.

**Step 2. Run the example project (optional, recommended the first time).**

Click "Try the example project".

- Expected result: "Verdict: REVIEW", "Assembly versions 3 (latest v3)", "Files examined 10" and 12 findings, followed
  by the report.

**Step 3. Choose your project.**

Under "Audit a project", choose the project folder, or select several files under "Or individual files".

- Expected result: the line under the file choosers gives the number of files chosen, the folder name and their
  total size.
- Note: the browser may ask whether to "upload" the folder. This only allows the page to read the files; nothing
  leaves the computer.

**Step 4. Run the audit.**

Click "Run the audit".

- Expected result: the verdict (PASS, REVIEW or FAIL), the key numbers (assembly versions, files examined, run ID,
  time) and the list of findings, followed by the report.
- Note: if the tab runs out of memory or is very slow, use the command-line route (Section 2).

**Step 5. Download the results.**

Click "Download all outputs (ZIP)", or "Download report.html" for the report alone.

- Expected result: a ZIP file named after the folder (`FOLDER-audit.zip`; `selected_files-audit.zip` for individual
  files) with `report.html`, `scan.json`, `attribution.tsv`,
  `events.tsv`, `inventory.tsv`, `claims.tsv`, `prov.json`, `assemblytrace-ro-crate-metadata.json`,
  `assemblytrace.lock.json`, `scan-summary.json` and, when versions differ, a `curation/` folder.

**Step 6. Compare two assembly versions (optional).**

Under "Compare two assembly versions", choose the earlier and the later FASTA file and click "Compare" (or click
"Compare the example pair").

- Expected result: the number of events and a table with each event's contig, type, position in both versions, REF
  and ALT. The example pair gives 1 event: a substitution A to G at position 5 of contig ctgA.

**Step 7. Continue with Section 3.**

Read the result and act on it as described in Section 3. To declare the release, run Section 2.

### Section 2. Command-line route

**Step 8. Install AssemblyTrace.**

```bash
python -m pip install assemblytrace
assemblytrace --version
```

- Expected result: `assemblytrace 1.1.0`.
- Note: a virtual environment (`python -m venv`) keeps the installation separate from other software.

**Step 9. Create the example project (optional).**

```bash
git clone https://github.com/maciejkochanowski/AssemblyTrace.git
python AssemblyTrace/validation/make_example_project.py project
```

- Expected result: `example project written to project`, and 11 files in `project/` (3 assemblies, annotation,
  proteins, alignment, variant calls, reads, QUAST and BUSCO reports, polishing script).

**Step 10. Scan the project and declare the release.**

```bash
assemblytrace scan PROJECT --out-dir AUDIT --latest PATH/IN/PROJECT/RELEASE.fa
```

For the example project:

```bash
assemblytrace scan project --out-dir audit-release --latest assembly/final_renamed.fa
```

- Expected result: progress lines starting `assemblytrace:`, then a one-line JSON summary. For the example project:
  `{"status": "fail", "versions": 3, "artefacts": 7, "out_dir": "audit-release"}`.
- Exit code: 0 for PASS and REVIEW, 2 for FAIL (or for an input error, reported with a message that starts with
  `assemblytrace:`). Add `--fail-on-review` to exit with 3 on REVIEW in pipelines.
- Note: the path given to `--latest` is relative to the project folder. Without `--latest`, the latest version is
  taken from the workflow records, or from file times (reported as ambiguous).
- Note: add `--full-hash` if reads and alignments above 512 MB should be pinned in the lockfile, and `--threads N` on
  machines with several cores.

**Step 11. Open the report.**

Open `AUDIT/report.html` in a web browser.

- Expected result: the result (PASS, REVIEW or FAIL) with its meaning and the next steps, key numbers, findings with
  suggested actions, the versions and their differences, and the version of every file.

**Step 12. Compare two versions (optional).**

```bash
assemblytrace diff EARLIER.fa LATER.fa --output diff.json
```

- Expected result: a JSON file with every event between the two versions. For the example project,
  `project/assembly/draft.fasta` against `project/assembly/polished.fa.gz` gives 20 events: 13 substitutions, 6
  insertions and 1 deletion.

**Step 13. Move an annotation to another version (optional).**

```bash
assemblytrace lift genes.gff3 --from EARLIER.fa --to LATER.fa --output genes.later.gff3 --unmapped genes.unmapped.gff3
```

- Expected result: a JSON line such as `{"lifted": {"exact": 27, "changed_inside": 27}, "unmapped": 0, "events": 20}`
  (example project) and the moved GFF3, in which each record has `at_lift=exact` or `at_lift=changed_inside`, and each
  changed CDS `at_orf=intact` or `at_orf=broken`.
- Note: lift does not re-predict gene models. Check the features marked `changed_inside`, especially those with
  `at_orf=broken`.

**Step 14. Verify the files before submission or archiving.**

```bash
assemblytrace verify PROJECT --lock AUDIT/assemblytrace.lock.json
```

- Expected result: `"status": "pass"` and exit code 0 when every pinned file is unchanged. A changed, missing or
  unreadable file, or a new assembly version, gives `"status": "fail"` and exit code 2, with the files listed under
  `changed`, `missing` or `new_versions`.

### Section 3. Interpret the result and act

**Step 15. Read the result.**

Read the result box at the top of the report.

- PASS: no action is needed. Continue with Step 18.
- REVIEW: some questions could not be settled from the files alone. Continue with Step 16.
- FAIL: at least one file is damaged, out of date or contradicts the records. Continue with Step 16 and fix every item
  under "Problems".

**Step 16. Work through the findings.**

Work through "Problems" first, then "Needs review". Each finding has a "What to do" line.

- Expected result: a list of actions, for example: re-create a file from the release, run a step (annotation, QC,
  variant calling) again on the release, declare the release with `--latest`, or correct a workflow record.
- Note: a file "made from another version" was made from an assembly other than the release. A file "undecided" fits
  two or more versions equally; keep the command or log that made it in the project, or re-create it from the release.

**Step 17. Fix and scan again.**

Re-create or remove the files named in the findings, then repeat Step 10 (or Step 4 in the browser).

- Expected result: the result changes to PASS, or to REVIEW with only points that you have checked and accept.

**Step 18. Keep the records with the data.**

Store `report.html`, `assemblytrace.lock.json`, `scan.json` and `assemblytrace-ro-crate-metadata.json` with the
project data, and run Step 14 again before submission or archiving.

- Expected result: anyone receiving the data can see which version every file belongs to and can check that the files
  are unchanged.

## Expected results

- A list of the distinct assembly versions in the project, each with its files, total length, number of sequences and
  seqcol digest, the latest version and how it was determined (declared, recorded, the only version, or ambiguous).
- For every pair of versions, the exact events between them (substitutions, insertions, deletions, replaced
  stretches), as `events.tsv` and, for each step of the lineage, as VCF and BED files in `curation/`.
- For every file made from an assembly, the version it fits best, the strength of the evidence (substantial, strong,
  very strong, decisive, or a tie), and its status relative to the latest version.
- An overall result: PASS, REVIEW or FAIL, with each finding and a suggested action.
- With the example project created in Step 9 and the release declared as in Step 10, the result is FAIL: the variant
  calls (`reads/calls.vcf`) were made against the draft and their REF alleles rule out the release; the annotation and
  the QUAST report also fit the draft and are listed for review.

## Troubleshooting

- **"--latest ...: no assembly version of the project has this file".** Give the path relative to the project folder
  (for example `assembly/final_renamed.fa`) or a unique file name.
- **"The latest version is ambiguous".** Nothing records which version is the newest; run the scan again with
  `--latest`.
- **Many files are "undecided".** The versions differ at few sites, or the files hold little evidence. Keep the commands
  or logs that made the files in the project, or re-create the files from the release.
- **The scan exits with code 2.** If the outputs were written and `scan-summary.json` contains `"complete": true`, the
  result is FAIL; read the report. Otherwise read the error message that starts with `assemblytrace:`.
- **"No assembly FASTA found in the project".** Check that the FASTA files (`.fa`, `.fasta`, `.fna`, `.fas`, gzipped
  or not) are inside the folder that was scanned.
- **verify fails after an intended change.** Scan again to write a new lockfile.
- **The browser page does not finish loading.** The first visit needs access to the jsDelivr CDN; check the network
  and browser extensions, then reload.
- **The browser tab runs out of memory.** Use the command-line route.
- **BAM files are attributed only from their headers on Windows.** pysam is not available on Windows, so MD tags are
  not read there; run the command-line route on Linux, macOS or WSL.

## Citation and links

- Software citation (concept DOI, all versions): Kochanowski, M., & Dąbrowska, J. AssemblyTrace [software]. Zenodo.
  <https://doi.org/10.5281/zenodo.24668118>. Cite the version DOI shown on the Zenodo page for the release you used.
- User guide: <https://maciejkochanowski.github.io/AssemblyTrace/guide/>
- Browser app: <https://maciejkochanowski.github.io/AssemblyTrace/>
- Source code and `CITATION.cff`: <https://github.com/maciejkochanowski/AssemblyTrace>
- Python package: <https://pypi.org/project/assemblytrace/>
- bio.tools: <https://bio.tools/assemblytrace>

## Acknowledgements

AssemblyTrace is in part an outcome of genome assembly work on Anisakidae carried out in the research action
MINIATURA 6 of the National Science Centre, Poland (2022/06/X/NZ6/00427), at the National Veterinary Research
Institute, Puławy, Poland.

## Keywords

genome assembly; assembly versions; polishing; genome annotation; data provenance; GA4GH refget; sequence collections;
reproducibility; RO-Crate; data submission
