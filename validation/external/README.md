# Optional third-party ONT fixtures

These fixtures are **not redistributed** with the AssemblyTrace MIT-licensed
source archive because the upstream Medaka repository uses the Oxford Nanopore
Technologies Public License 1.0. Before downloading, review the terms at
https://github.com/nanoporetech/medaka/blob/master/LICENSE.

Download and verify Git blob hashes:

```bash
python validation/fetch_public_medaka.py
python -m pytest -q tests/test_real_ont_read_v060.py tests/test_real_external_bam_v060.py
```

- Authentic ONT FASTQ: `bc_model_scrape_minknow.fastq.gz`, Git blob
  `95329ece8b5d6d0ec69d971801ee68eed74aced3`.
- Public Medaka consensus-to-reference BAM: Git blob
  `60b62057cf55d0ce7403d6241984c8143466cb74`.

**Scope:** ONT-read tests use an authentic read and original qualities, but
introduce a controlled reference change and artificial CIGAR placements.
This is *semi-synthetic* and not a biological ONT polishing-sensitivity
benchmark. The Medaka BAM contains consensus alignments, not raw ONT reads.
