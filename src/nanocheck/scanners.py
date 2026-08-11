"""Streaming scanners for common Oxford Nanopore output formats."""

from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path
from typing import TextIO

import pysam

from .idstore import SQLiteIdStore
from .models import FileScan, Finding

_HEADER_VALUE_RE = re.compile(r"(?:^|\s)([A-Za-z0-9_]+)=([^\s]*)")
_RUN_ID_RE = re.compile(r"(?:^|\s)runid=([^\s]+)")
_MODEL_RE = re.compile(r"(?:^|\s)basecall_model=([^\s]+)")
_MOD_MODEL_RE = re.compile(r"(?:^|\s)modbase_models=([^\s]+)")


class ScanError(RuntimeError):
    """A data file could not be parsed safely."""


def _finding(
    severity: str,
    code: str,
    message: str,
    path: Path,
    **details: object,
) -> Finding:
    return Finding(severity, code, message, str(path), dict(details))


def _scan_result(path: Path, kind: str, id_store: SQLiteIdStore | None) -> FileScan:
    if id_store is None:
        return FileScan(path=path, kind=kind)
    return FileScan(
        path=path,
        kind=kind,
        read_ids=id_store.new_set(path, "read"),
        source_read_ids=id_store.new_set(path, "source"),
    )


def scan_bam(path: Path, id_store: SQLiteIdStore | None = None) -> FileScan:
    """Scan a BAM without requiring an index or reference."""
    result = _scan_result(path, "bam", id_store)
    duplicate_primary_ids: set[str] = set()
    missing_tags = {tag: 0 for tag in ("RG", "st", "du")}
    partial_mod_tags = 0
    unknown_read_groups = 0

    try:
        bam = pysam.AlignmentFile(str(path), "rb", check_sq=False)
    except (OSError, ValueError) as exc:
        result.complete = False
        result.findings.append(
            _finding("error", "bam.unreadable", f"BAM cannot be opened: {exc}", path)
        )
        return result

    try:
        with bam:
            header = bam.header.to_dict()
            read_groups = {
                str(group.get("ID")): group
                for group in header.get("RG", [])
                if group.get("ID")
            }
            for group in read_groups.values():
                result.add_metadata("run_start", group.get("DT"))
                result.add_metadata("flow_cell_id", group.get("PU"))
                result.add_metadata("sample_id", group.get("LB"))
                result.add_metadata("barcode", group.get("SM"))
                description = str(group.get("DS", ""))
                for regex, key in (
                    (_RUN_ID_RE, "run_id"),
                    (_MODEL_RE, "basecall_model"),
                    (_MOD_MODEL_RE, "modbase_models"),
                ):
                    match = regex.search(description)
                    if match:
                        result.add_metadata(key, match.group(1))

            for program in header.get("PG", []):
                result.add_metadata("program", program.get("PN"))
                result.add_metadata("program_version", program.get("VN"))
                result.add_metadata("command", program.get("CL"))

            for record in bam.fetch(until_eof=True):
                result.records += 1
                if record.is_secondary:
                    result.metrics["secondary_alignments"] = (
                        result.metrics.get("secondary_alignments", 0) + 1
                    )
                    continue
                if record.is_supplementary:
                    result.metrics["supplementary_alignments"] = (
                        result.metrics.get("supplementary_alignments", 0) + 1
                    )
                    continue

                result.metrics["primary_alignments"] = (
                    result.metrics.get("primary_alignments", 0) + 1
                )
                if record.is_unmapped:
                    result.metrics["unmapped_primary"] = (
                        result.metrics.get("unmapped_primary", 0) + 1
                    )

                read_id = record.query_name
                if read_id in result.read_ids:
                    duplicate_primary_ids.add(read_id)
                result.read_ids.add(read_id)

                source_id = record.get_tag("pi") if record.has_tag("pi") else read_id
                result.source_read_ids.add(str(source_id))

                for tag in missing_tags:
                    if not record.has_tag(tag):
                        missing_tags[tag] += 1
                if record.has_tag("RG") and record.get_tag("RG") not in read_groups:
                    unknown_read_groups += 1
                has_mm = record.has_tag("MM") or record.has_tag("Mm")
                has_ml = record.has_tag("ML") or record.has_tag("Ml")
                if has_mm != has_ml:
                    partial_mod_tags += 1
    except (OSError, ValueError) as exc:
        result.complete = False
        result.findings.append(
            _finding("error", "bam.truncated", f"BAM scan failed: {exc}", path)
        )
        return result

    result.metrics.update(
        {f"missing_{tag}": count for tag, count in missing_tags.items()}
    )
    if duplicate_primary_ids:
        result.findings.append(
            _finding(
                "warning",
                "bam.duplicate_primary_ids",
                f"{len(duplicate_primary_ids):,} read IDs have multiple primary records",
                path,
                examples=sorted(duplicate_primary_ids)[:10],
            )
        )
    for tag, count in missing_tags.items():
        if count:
            result.findings.append(
                _finding(
                    "warning",
                    f"bam.missing_{tag.lower()}",
                    f"{count:,} primary reads are missing the {tag} tag",
                    path,
                )
            )
    if unknown_read_groups:
        result.findings.append(
            _finding(
                "error",
                "bam.unknown_read_group",
                f"{unknown_read_groups:,} primary reads reference an absent @RG entry",
                path,
            )
        )
    if partial_mod_tags:
        result.findings.append(
            _finding(
                "error",
                "bam.incomplete_mod_tags",
                f"{partial_mod_tags:,} primary reads contain MM or ML, but not both",
                path,
            )
        )
    return result


def _open_fastq(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("rt", encoding="utf-8", newline="")


def scan_fastq(path: Path, id_store: SQLiteIdStore | None = None) -> FileScan:
    """Scan single-line or wrapped FASTQ records."""
    result = _scan_result(path, "fastq", id_store)
    duplicate_ids: set[str] = set()

    try:
        handle = _open_fastq(path)
        with handle:
            line_number = 0
            while True:
                header = handle.readline()
                if not header:
                    break
                line_number += 1
                if not header.startswith("@"):
                    raise ScanError(f"line {line_number} does not start with '@'")

                sequence_parts: list[str] = []
                while True:
                    line = handle.readline()
                    if not line:
                        raise ScanError("unexpected end of file before '+' separator")
                    line_number += 1
                    if line.startswith("+"):
                        break
                    sequence_parts.append(line.rstrip("\r\n"))
                sequence_length = sum(len(part) for part in sequence_parts)

                quality_length = 0
                while quality_length < sequence_length:
                    line = handle.readline()
                    if not line:
                        raise ScanError("unexpected end of file in quality string")
                    line_number += 1
                    quality_length += len(line.rstrip("\r\n"))
                if quality_length != sequence_length:
                    raise ScanError(
                        f"quality length {quality_length} differs from sequence length "
                        f"{sequence_length} near line {line_number}"
                    )

                header_text = header[1:].strip()
                read_id = header_text.split(maxsplit=1)[0]
                if read_id in result.read_ids:
                    duplicate_ids.add(read_id)
                result.read_ids.add(read_id)
                values = dict(_HEADER_VALUE_RE.findall(header_text))
                source_id = values.get("parent_read_id") or read_id
                result.source_read_ids.add(source_id)
                for header_key, metadata_key in (
                    ("runid", "run_id"),
                    ("flow_cell_id", "flow_cell_id"),
                    ("sample_id", "sample_id"),
                    ("barcode", "barcode"),
                    ("basecall_model_version_id", "basecall_model"),
                ):
                    result.add_metadata(metadata_key, values.get(header_key))
                result.records += 1
    except (OSError, UnicodeError, ScanError) as exc:
        result.complete = False
        result.findings.append(
            _finding("error", "fastq.malformed", f"FASTQ scan failed: {exc}", path)
        )
        return result

    if duplicate_ids:
        result.findings.append(
            _finding(
                "warning",
                "fastq.duplicate_ids",
                f"{len(duplicate_ids):,} read IDs occur more than once",
                path,
                examples=sorted(duplicate_ids)[:10],
            )
        )
    return result


def scan_pod5(path: Path, id_store: SQLiteIdStore | None = None) -> FileScan:
    """Scan POD5 read IDs and run metadata when the optional dependency exists."""
    result = _scan_result(path, "pod5", id_store)
    try:
        import pod5  # type: ignore[import-not-found]
    except ImportError:
        result.complete = False
        result.findings.append(
            _finding(
                "warning",
                "pod5.dependency_missing",
                "POD5 was discovered but not inspected; install nanocheck[pod5]",
                path,
            )
        )
        return result

    try:
        with pod5.Reader(path) as reader:
            for read in reader.reads():
                read_id = str(read.read_id)
                result.read_ids.add(read_id)
                result.source_read_ids.add(read_id)
                result.records += 1
                run_info = getattr(read, "run_info", None)
                if run_info is not None:
                    result.add_metadata(
                        "run_id", getattr(run_info, "protocol_run_id", None)
                    )
                    result.add_metadata(
                        "acquisition_id", getattr(run_info, "acquisition_id", None)
                    )
                    result.add_metadata(
                        "flow_cell_id", getattr(run_info, "flow_cell_id", None)
                    )
                    result.add_metadata(
                        "sample_id", getattr(run_info, "sample_id", None)
                    )
    except Exception as exc:  # noqa: BLE001 - POD5 exposes Arrow exception types.
        result.complete = False
        result.findings.append(
            _finding("error", "pod5.unreadable", f"POD5 scan failed: {exc}", path)
        )
    return result


def scan_sample_sheet(path: Path, id_store: SQLiteIdStore | None = None) -> FileScan:
    """Validate structural rules that are safe to check without MinKNOW."""
    result = FileScan(path=path, kind="sample_sheet")
    required = {"experiment_id", "kit"}
    allowed = {
        "experiment_id",
        "kit",
        "flow_cell_id",
        "position_id",
        "protocol_run_id",
        "sample_id",
        "flow_cell_product_code",
        "alias",
        "type",
        "barcode",
    }
    rows: list[dict[str, str]] = []
    try:
        with path.open("rt", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            columns = set(reader.fieldnames or [])
            if not columns:
                raise ScanError("sample sheet has no header")
            missing = sorted(required - columns)
            if missing:
                result.findings.append(
                    _finding(
                        "error",
                        "samplesheet.missing_columns",
                        f"required columns are missing: {', '.join(missing)}",
                        path,
                    )
                )
            unexpected = sorted(columns - allowed)
            if unexpected:
                result.findings.append(
                    _finding(
                        "error",
                        "samplesheet.unexpected_columns",
                        f"unsupported columns are present: {', '.join(unexpected)}",
                        path,
                    )
                )
            for row in reader:
                rows.append({key: (value or "").strip() for key, value in row.items()})
    except (OSError, UnicodeError, csv.Error, ScanError) as exc:
        result.complete = False
        result.findings.append(
            _finding(
                "error",
                "samplesheet.unreadable",
                f"sample sheet scan failed: {exc}",
                path,
            )
        )
        return result

    result.records = len(rows)
    for row in rows:
        for column, metadata_key in (
            ("experiment_id", "experiment_id"),
            ("flow_cell_id", "flow_cell_id"),
            ("protocol_run_id", "run_id"),
            ("sample_id", "sample_id"),
            ("barcode", "barcode"),
        ):
            result.add_metadata(metadata_key, row.get(column))

    experiment_ids = {row.get("experiment_id", "") for row in rows} - {""}
    if len(experiment_ids) > 1:
        result.findings.append(
            _finding(
                "error",
                "samplesheet.mixed_experiments",
                "all rows must contain the same experiment_id",
                path,
                values=sorted(experiment_ids),
            )
        )
    if rows and not all(
        row.get("flow_cell_id") or row.get("position_id") for row in rows
    ):
        result.findings.append(
            _finding(
                "error",
                "samplesheet.missing_position",
                "every row needs flow_cell_id or position_id",
                path,
            )
        )
    barcodes = [row.get("barcode", "") for row in rows if row.get("barcode")]
    duplicate_barcodes = sorted(
        barcode for barcode in set(barcodes) if barcodes.count(barcode) > 1
    )
    if duplicate_barcodes:
        result.findings.append(
            _finding(
                "error",
                "samplesheet.duplicate_barcodes",
                "barcode values must be unique for Dorado demultiplexing",
                path,
                values=duplicate_barcodes,
            )
        )
    return result
