"""Run discovery and cross-file consistency checks."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable
from pathlib import Path

from .idstore import SQLiteIdStore
from .models import AuditReport, FileScan, Finding
from .scanners import scan_bam, scan_fastq, scan_pod5, scan_sample_sheet

Scanner = Callable[..., FileScan]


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


def _union_count(
    scans: list[FileScan], attribute: str, store: SQLiteIdStore | None
) -> int:
    sets = [getattr(scan, attribute) for scan in scans]
    if store is not None:
        return store.union_count(sets)
    return len(set().union(*sets)) if sets else 0


def _difference(
    left: list[FileScan],
    right: list[FileScan],
    left_attribute: str,
    right_attribute: str,
    store: SQLiteIdStore | None,
) -> tuple[int, list[str]]:
    left_sets = [getattr(scan, left_attribute) for scan in left]
    right_sets = [getattr(scan, right_attribute) for scan in right]
    if store is not None:
        return store.difference(left_sets, right_sets)
    left_values = set().union(*left_sets) if left_sets else set()
    right_values = set().union(*right_sets) if right_sets else set()
    values = left_values - right_values
    return len(values), sorted(values)[:20]


def _cross_file_findings(
    scans: list[FileScan], store: SQLiteIdStore | None = None
) -> tuple[list[Finding], dict]:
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
    base_scans = bam_scans if bam_scans else fastq_scans
    raw_count = _union_count(pod5_scans, "read_ids", store)
    called_count = _union_count(base_scans, "source_read_ids", store)
    reconciliation: dict[str, object] = {"performed": False}
    if raw_count and called_count:
        missing, missing_examples = _difference(
            pod5_scans, base_scans, "read_ids", "source_read_ids", store
        )
        unknown, unknown_examples = _difference(
            base_scans, pod5_scans, "source_read_ids", "read_ids", store
        )
        reconciliation = {
            "performed": True,
            "raw_reads": raw_count,
            "basecalled_source_reads": called_count,
            "raw_without_basecall": missing,
            "basecalls_without_raw_source": unknown,
        }
        if missing:
            findings.append(
                Finding(
                    "warning",
                    "reads.raw_without_basecall",
                    f"{missing:,} raw read IDs have no matching basecall",
                    details={"examples": missing_examples},
                )
            )
        if unknown:
            findings.append(
                Finding(
                    "warning",
                    "reads.basecall_without_raw",
                    f"{unknown:,} basecalled source IDs are absent from the POD5 inputs",
                    details={"examples": unknown_examples},
                )
            )

    counts = Counter(scan.kind for scan in scans)
    summary = {
        "files": len(scans),
        "files_by_type": dict(sorted(counts.items())),
        "complete_files": sum(scan.complete for scan in scans),
        "reads_by_type": {
            kind: _union_count(
                [scan for scan in scans if scan.kind == kind], "read_ids", store
            )
            for kind in sorted(counts)
            if kind != "sample_sheet"
        },
        "run_ids": sorted(_metadata_union(complete_scans, "run_id")),
        "flow_cell_ids": sorted(_metadata_union(complete_scans, "flow_cell_id")),
        "reconciliation": reconciliation,
    }
    return findings, summary


def audit_path(path: Path, id_store: str = "memory") -> AuditReport:
    """Audit one run directory or supported file."""
    root = path.resolve()
    if not root.exists():
        finding = Finding("error", "input.missing", f"path does not exist: {root}")
        return AuditReport(root, [], [finding], {"files": 0, "files_by_type": {}})

    discovered = discover_files(root)
    if id_store not in {"auto", "memory", "disk"}:
        raise ValueError("id_store must be auto, memory, or disk")
    if id_store == "auto":
        total_bytes = sum(path.stat().st_size for path, _ in discovered)
        id_store = "disk" if total_bytes >= 10 * 1024**3 else "memory"
    store = SQLiteIdStore() if id_store == "disk" else None
    scans = [
        scanner(file_path, store) if store is not None else scanner(file_path)
        for file_path, scanner in discovered
    ]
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
        cross_findings, summary = _cross_file_findings(scans, store)
        findings.extend(cross_findings)
    summary["id_store"] = id_store
    return AuditReport(root, scans, findings, summary, store)
