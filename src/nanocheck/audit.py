"""Run discovery and cross-file consistency checks."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Callable

from .models import AuditReport, FileScan, Finding
from .scanners import scan_bam, scan_fastq, scan_pod5, scan_sample_sheet


Scanner = Callable[[Path], FileScan]


def _file_kind(path: Path) -> tuple[str, Scanner] | None:
    name = path.name.lower()
    if name.endswith(".bam"):
        return "bam", scan_bam
    if name.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        return "fastq", scan_fastq
    if name.endswith(".pod5"):
        return "pod5", scan_pod5
    if name.endswith(".csv") and "sample" in name and "sheet" in name:
        return "sample_sheet", scan_sample_sheet
    return None


def discover_files(root: Path) -> list[tuple[Path, Scanner]]:
    """Find supported inputs below a file or directory."""
    if root.is_file():
        match = _file_kind(root)
        return [(root, match[1])] if match else []
    return [
        (path, match[1])
        for path in sorted(root.rglob("*"))
        if path.is_file() and (match := _file_kind(path)) is not None
    ]


def _metadata_union(scans: list[FileScan], key: str) -> set[str]:
    values: set[str] = set()
    for scan in scans:
        values.update(scan.metadata.get(key, set()))
    return values


def _cross_file_findings(scans: list[FileScan]) -> tuple[list[Finding], dict]:
    findings: list[Finding] = []
    complete_scans = [scan for scan in scans if scan.complete]

    for key, label in (("run_id", "run IDs"), ("flow_cell_id", "flow cells")):
        values = _metadata_union(complete_scans, key)
        if len(values) > 1:
            findings.append(
                Finding(
                    "error",
                    f"run.mixed_{key}",
                    f"multiple {label} were found: {', '.join(sorted(values))}",
                    details={"values": sorted(values)},
                )
            )

    data_scans = [scan for scan in complete_scans if scan.kind != "sample_sheet"]
    sheets = [scan for scan in complete_scans if scan.kind == "sample_sheet"]
    data_flow_cells = _metadata_union(data_scans, "flow_cell_id")
    sheet_flow_cells = _metadata_union(sheets, "flow_cell_id")
    if data_flow_cells and sheet_flow_cells and data_flow_cells != sheet_flow_cells:
        findings.append(
            Finding(
                "error",
                "samplesheet.flow_cell_mismatch",
                "sample-sheet flow_cell_id values do not match the sequencing data",
                details={
                    "data": sorted(data_flow_cells),
                    "sample_sheet": sorted(sheet_flow_cells),
                },
            )
        )

    pod5_scans = [scan for scan in complete_scans if scan.kind == "pod5"]
    bam_scans = [scan for scan in complete_scans if scan.kind == "bam"]
    fastq_scans = [scan for scan in complete_scans if scan.kind == "fastq"]
    raw_ids = set().union(*(scan.read_ids for scan in pod5_scans)) if pod5_scans else set()
    base_scans = bam_scans if bam_scans else fastq_scans
    called_source_ids = (
        set().union(*(scan.source_read_ids for scan in base_scans)) if base_scans else set()
    )
    reconciliation: dict[str, object] = {"performed": False}
    if raw_ids and called_source_ids:
        missing = raw_ids - called_source_ids
        unknown = called_source_ids - raw_ids
        reconciliation = {
            "performed": True,
            "raw_reads": len(raw_ids),
            "basecalled_source_reads": len(called_source_ids),
            "raw_without_basecall": len(missing),
            "basecalls_without_raw_source": len(unknown),
        }
        if missing:
            findings.append(
                Finding(
                    "warning",
                    "reads.raw_without_basecall",
                    f"{len(missing):,} raw read IDs have no matching basecall",
                    details={"examples": sorted(missing)[:20]},
                )
            )
        if unknown:
            findings.append(
                Finding(
                    "warning",
                    "reads.basecall_without_raw",
                    f"{len(unknown):,} basecalled source IDs are absent from the POD5 inputs",
                    details={"examples": sorted(unknown)[:20]},
                )
            )

    counts = Counter(scan.kind for scan in scans)
    summary = {
        "files": len(scans),
        "files_by_type": dict(sorted(counts.items())),
        "complete_files": sum(scan.complete for scan in scans),
        "reads_by_type": {
            kind: len(
                set().union(*(scan.read_ids for scan in scans if scan.kind == kind))
            )
            for kind in sorted(counts)
            if kind != "sample_sheet"
        },
        "run_ids": sorted(_metadata_union(complete_scans, "run_id")),
        "flow_cell_ids": sorted(_metadata_union(complete_scans, "flow_cell_id")),
        "reconciliation": reconciliation,
    }
    return findings, summary


def audit_path(path: Path) -> AuditReport:
    """Audit one run directory or supported file."""
    root = path.resolve()
    if not root.exists():
        finding = Finding("error", "input.missing", f"path does not exist: {root}")
        return AuditReport(root, [], [finding], {"files": 0, "files_by_type": {}})

    discovered = discover_files(root)
    scans = [scanner(file_path) for file_path, scanner in discovered]
    findings = [finding for scan in scans for finding in scan.findings]
    if not scans:
        findings.append(
            Finding(
                "error",
                "input.no_supported_files",
                "no BAM, FASTQ, POD5, or sample-sheet files were found",
            )
        )
        summary = {"files": 0, "files_by_type": {}}
    else:
        cross_findings, summary = _cross_file_findings(scans)
        findings.extend(cross_findings)
    return AuditReport(root, scans, findings, summary)

