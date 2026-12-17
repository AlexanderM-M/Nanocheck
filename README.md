# NanoCheck

[![Tests](https://github.com/AlexanderM-M/Nanocheck/actions/workflows/tests.yml/badge.svg)](https://github.com/AlexanderM-M/Nanocheck/actions/workflows/tests.yml)
[![GitHub release](https://img.shields.io/github/v/release/AlexanderM-M/Nanocheck)](https://github.com/AlexanderM-M/Nanocheck/releases/latest)
[![PyPI](https://img.shields.io/pypi/v/nanocheck)](https://pypi.org/project/nanocheck/)

NanoCheck checks Oxford Nanopore run directories for damaged files, mixed runs
and missing reads. It compares POD5, BAM, FASTQ and sample sheets without
modifying the sequencing data.

## Can I use these BAMs for an indexed analysis?

Four files pass. The fifth has no readable index. NanoCheck can still scan it
sequentially and include it in the HTML report.

![Terminal demo of NanoCheck finding a missing index and writing a report for five synthetic BAMs](https://raw.githubusercontent.com/AlexanderM-M/Nanocheck/v0.4.0/docs/demo.gif)

```text
$ nanocheck ready demo --require modbase
[PASS] demo/demo-01.bam
[PASS] demo/demo-02.bam
[PASS] demo/demo-03.bam
[PASS] demo/demo-04.bam
[FAIL] demo/demo-05.bam
  - No readable BAM index.

$ nanocheck report demo -o qc.html
Wrote qc.html (5 BAM files)
```

To reproduce this example, run the following commands in a checkout of this
repository with Python 3.10 or later. The generator creates a new directory and
deliberately leaves the fifth BAM unindexed.

```bash
python -m pip install .
python examples/demo.py demo
nanocheck ready demo --require modbase
nanocheck report demo -o qc.html
```

`ready` returns 1 for this example. Run `report` separately and open
`qc.html` in a browser. You can also [download the example report](https://raw.githubusercontent.com/AlexanderM-M/Nanocheck/v0.4.0/docs/example.html)
and open the saved file offline.

## Choosing a QC tool

| Tool | Typical input | When to use it |
| --- | --- | --- |
| **NanoCheck** | ONT run directory or BAMs | Check that files belong together, reconcile raw and basecalled reads, and verify a data transfer. |
| [NanoPlot](https://github.com/wdecoster/NanoPlot) | FASTQ, BAM or sequencing summary | Plot long-read length and quality distributions. |
| [Cramino](https://github.com/wdecoster/cramino) | BAM or CRAM | Summarize read lengths, aligned yield and alignment identity. |
| [pycoQC](https://github.com/a-slide/pycoQC) | Albacore or Guppy sequencing summary | Explore an ONT run in an interactive report. |
| [samtools quickcheck](https://www.htslib.org/doc/samtools-quickcheck.html) | SAM, BAM or CRAM | Check headers and, for BAM and CRAM, the end-of-file block without scanning the middle. |
| [MultiQC](https://github.com/MultiQC/MultiQC) | Logs and reports from supported tools | Combine results across samples and analysis steps. |

## Installation

NanoCheck requires Python 3.10 or later. Run `nanocheck --version` to check
your installation. The `ready` and `report` commands and portable manifests
require version 0.4.0 or later.

```bash
python -m pip install "nanocheck[pod5]"
```

POD5 support is optional. For BAM/FASTQ-only use:

```bash
python -m pip install nanocheck
```

## BAM readiness and HTML reports

```bash
nanocheck ready aligned/ --recursive --require st --require qs --json
nanocheck report aligned/ --recursive -o run.html
nanocheck report sample.bam --quick -o preview.html
```

`ready` checks for a reference dictionary, a coordinate-sorted header, records
in coordinate order, a readable index, mapped primary reads and incomplete
MM/ML pairs. It compares reference dictionaries across files. It does not
rebuild an index or prove that every index entry is current.

Use `--require` to check every primary read for a usable start time (`st`),
Q-score (`qs`) or paired MM and ML tags (`modbase`). You can repeat this option.
The modified-base check tests tag presence only.

`report` writes a self-contained HTML file. Expand a BAM to see the checks,
read lengths, Q-scores, barcode counts and estimated speed (sequence length
divided by `du` in seconds). The yield plot assigns bases to the minute each
read started. Reads without a usable `st` contribute to the total but have no
position on the plot. Reports can include sample names, file names and errors.
Check them before sharing.

![The fifth demo BAM with its missing index, yield curve and read distributions](https://raw.githubusercontent.com/AlexanderM-M/Nanocheck/v0.4.0/docs/report.png)

With at least five complete BAMs for a metric, NanoCheck flags values more
than 1.5 interquartile ranges below the first quartile or above the third.
It checks yield, N50, mean Q-score and mapped fraction. These flags describe
the selected cohort and do not affect the exit status.

## Check

```bash
nanocheck check /data/my_run
nanocheck check /data/my_run --json
nanocheck check /data/my_run --strict
```

`check` streams BAM, FASTQ, and POD5 files; detects malformed data, mixed run
IDs and flow cells, duplicate reads, invalid read-group references, incomplete
MM/ML pairs, and sample-sheet problems; and reconciles POD5 read IDs against BAM
or FASTQ source IDs. It understands the `pi`/`parent_read_id` relationship from
read splitting.

Read-ID storage defaults to `auto`: inputs below 10 GiB use memory and larger
inputs use a temporary SQLite database. The exact backend can be selected when
needed:

```bash
nanocheck check run/ --id-store memory
nanocheck check run/ --id-store disk
```

The disk database is deleted when the command finishes.

## Summary

```bash
nanocheck summary sample.bam
nanocheck summary sample.bam --quick
nanocheck summary sample.bam --json
nanocheck summary sample.bam --timeline --timeline-output timeline.tsv
```

`summary` reports read and alignment counts, yield, length N50, Q-score, MAPQ,
MM/ML presence, index and sort status, the exact reference-dictionary
fingerprint, and ONT run, flow-cell, sample, barcode, basecaller, basecalling
model, and modified-base model metadata. When `st` is available it also reports
the first and last reads, run duration, and per-minute yield.

Full mode is the default. Quick mode reads at most the first 100,000 records and
checks the BAM header and EOF marker. Sampled output is marked as incomplete.

Reference labels are conservative hints based on canonical chromosome lengths:
GRCh37, GRCh38, T2T-CHM13v2.0, or unknown/custom. Cohort comparisons use the
complete ordered `@SQ` name/length dictionary, not the hint or filename.

## Cohort

```bash
nanocheck cohort /data/brain_tumors/*.bam
nanocheck cohort /data/bams --recursive --output cohort.tsv
nanocheck cohort /data/bams --recursive --csv
nanocheck cohort /data/bams --recursive --jsonl > cohort.jsonl
```

TSV, CSV, JSON, and JSONL exports include paths, file sizes, ONT metadata,
reference, alignment counts, yield and length statistics, mapping metrics,
MM/ML fractions, index status, errors, and warnings. Terminal output highlights
mixed reference dictionaries and mixed basecalling configurations. Use
`--quick` to sample each BAM.

## Manifest and verification

```bash
nanocheck manifest /data/project > manifest.tsv
nanocheck manifest /data/project --checksum sha256 -o manifest.json
nanocheck verify manifest.json
```

Manifests recursively inventory all files. BAM, FASTQ, and POD5 entries also
include available read and ONT metadata. JSON or TSV is selected from the output
filename or explicitly with `--json`/`--tsv`. Verification always checks file
sizes and checks hashes when the manifest contains them.

To check a copy on another disk, select the destination explicitly.

```bash
nanocheck verify manifest.json --root /archive/project
```

Without `--root`, verification uses the recorded source. If a second copy
exists beside the manifest, specify which directory to check. For transfers,
you can omit the source directory from the manifest entirely.

```bash
nanocheck manifest project --portable --checksum sha256 -o project/files.json
nanocheck verify /archive/project/files.json
```

A portable manifest resolves paths relative to its own directory. Use
`-o` when saving it inside the project so NanoCheck can exclude the manifest
itself. File names and sequencing metadata are still included.

## Exit status

Commands return `1` for errors. `check --strict` also returns `1` for warnings.
`cohort` returns `1` for unreadable BAMs, an empty selection, or mixed reference
dictionaries.

`ready` returns `1` for unmet requirements. `report` returns `1` for unreadable
BAMs, mixed reference dictionaries or an empty selection. A missing index
alone does not prevent reporting. Empty or malformed manifests fail verification.

## Development

```bash
python -m pip install -e ".[test,pod5]"
pytest
```

To rebuild the terminal GIF, run `python examples/record_demo.py` with
`rsvg-convert` and ImageMagick's `convert` on your PATH.

The package and CLI read their version from `src/nanocheck/__init__.py`.
Use a matching GitHub release tag of the form `vX.Y.Z`. The publishing workflow
compares the tag with the installed package and CLI before uploading to PyPI.

NanoCheck is independent of Oxford Nanopore Technologies.
