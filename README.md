# nanocheck

nanocheck performs read-only consistency checks on Oxford Nanopore run
directories. It is intended to answer a simple question before downstream
analysis or archiving: **did this run produce the data and metadata we think it
did?**

```text
nanocheck check /data/my_run/
```

Example output:

```text
nanocheck: /data/my_run

Files inspected: 28
  bam                12, 1,281,904 unique reads
  pod5               14, 1,284,311 unique reads
  sample_sheet        1

Raw/basecall reconciliation:
  raw reads                    1,284,311
  basecalled source reads      1,281,904
  raw without basecall             2,407
  basecall without raw                    0

Findings:
  [!] 2,407 raw read IDs have no matching basecall

Result: 0 error(s), 1 warning(s)
```

## Checks in the first release

- Opens and streams BAM, FASTQ and POD5 files to detect malformed or truncated
  data.
- Detects mixed run IDs and flow cells.
- Reconciles POD5 read IDs with BAM or FASTQ source read IDs.
- Understands the `pi`/`parent_read_id` relationship created by read splitting.
- Reports duplicate primary BAM records and duplicate FASTQ IDs.
- Checks important BAM tags such as `RG`, `st`, `du`, `MM` and `ML`.
- Checks that BAM read-group references resolve to header entries.
- Extracts basecalling model, sample, barcode and flow-cell metadata.
- Validates common sample-sheet structural rules and compares its flow-cell IDs
  with the data.
- Produces human-readable or JSON output suitable for CI.

nanocheck never changes, deletes, indexes or rewrites sequencing data.

## Installation

Clone the repository and install it into a virtual environment:

```bash
python -m pip install ".[pod5]"
```

Here, `.` means "install the project in the current directory" and `[pod5]`
adds raw POD5 support. The installation step creates the `nanocheck` command
and installs its Python dependencies. The editable `-e` form is only needed
when developing nanocheck itself.

POD5 support is optional so that BAM/FASTQ-only checks remain lightweight:

```bash
python -m pip install -e .
```

Without the optional dependency, nanocheck discovers POD5 files but reports
that their contents were not inspected.

## Usage

Pass the filesystem path to one sequencing run. This is usually the directory
named for the sample or sequencing ID that contains folders such as `pod5/`,
`bam_pass/`, `bam_fail/`, `fastq_pass/`, or `fastq_fail/`:

```text
/data/experiment_01/sample_01/20260803_1200_MN12345_RUN123/
├── pod5/
├── bam_pass/
├── bam_fail/
└── sample_sheet_RUN123.csv
```

Run nanocheck on the directory above those outputs:

```bash
# Human-readable report
nanocheck check /data/experiment_01/sample_01/20260803_1200_MN12345_RUN123/

# Machine-readable report
nanocheck check /data/my_run/ --json > nanocheck.json

# Treat warnings as a failing status in automation
nanocheck check /data/my_run/ --strict

# Inspect one supported file
nanocheck check calls.bam
```

The argument must be a path, not only a run-ID or sequencing-ID string.
nanocheck searches recursively, so the files can be nested in MinKNOW's normal
output folders. If raw and basecalled data are stored in different locations,
place or link them below one common directory before running the check.

Exit status is `1` when errors are found. Warnings also produce status `1` when
`--strict` is used.

## Current scope

The MVP keeps unique read IDs in memory. This is simple and fast for modest
runs, but a disk-backed mode will be needed for very large PromethION runs.
Missing basecalls are warnings rather than errors because skipped and filtered
raw reads can be intentional.

## Development

```bash
python -m pip install -e ".[test,pod5]"
pytest
```

nanocheck is independent of Oxford Nanopore Technologies and is not an official
ONT product.
