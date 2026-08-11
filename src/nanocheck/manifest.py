"""Sequencing-data manifests and checksum verification."""

from __future__ import annotations

import csv
import hashlib
import io
import json
from collections.abc import Iterator, MutableSet
from pathlib import Path
from typing import Any

from .bam_summary import summarize_bam
from .scanners import scan_fastq, scan_pod5

MANIFEST_COLUMNS = [
    "root",
    "path",
    "filename",
    "type",
    "bytes",
    "reads",
    "sample",
    "run_id",
    "flow_cell",
    "basecalling_model",
    "checksum_algorithm",
    "checksum",
]


class _CountingSet(MutableSet[str]):
    def __init__(self) -> None:
        self.count = 0

    def __contains__(self, value: object) -> bool:
        return False

    def __iter__(self) -> Iterator[str]:
        return iter(())

    def __len__(self) -> int:
        return self.count

    def add(self, value: str) -> None:
        self.count += 1

    def discard(self, value: str) -> None:
        return None


class _CountingStore:
    def new_set(self, path: Path, role: str) -> _CountingSet:
        return _CountingSet()


def _kind(path: Path) -> str:
    name = path.name.lower()
    if name.endswith(".bam"):
        return "BAM"
    if name.endswith(".pod5"):
        return "POD5"
    if name.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        return "FASTQ"
    return path.suffix.lstrip(".").upper() or "FILE"


def _checksum(path: Path, algorithm: str) -> str:
    digest = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _light_metadata(path: Path, kind: str) -> dict[str, Any]:
    if kind == "BAM":
        summary = summarize_bam(path)
        return {
            "reads": summary.get("total_reads"),
            "sample": summary.get("sample"),
            "run_id": summary.get("run_id"),
            "flow_cell": summary.get("flow_cell"),
            "basecalling_model": summary.get("basecalling_model"),
        }
    store = _CountingStore()
    if kind == "FASTQ":
        scan = scan_fastq(path, store)  # type: ignore[arg-type]
    elif kind == "POD5":
        scan = scan_pod5(path, store)  # type: ignore[arg-type]
    else:
        return {}
    one = lambda key: ",".join(sorted(scan.metadata.get(key, set()))) or None
    return {
        "reads": scan.records,
        "sample": one("sample_id"),
        "run_id": one("run_id"),
        "flow_cell": one("flow_cell_id"),
        "basecalling_model": one("basecall_model"),
    }


def build_manifest(root: Path, checksum: str | None = None) -> dict[str, Any]:
    root = root.resolve()
    paths = (
        [root]
        if root.is_file()
        else sorted(path for path in root.rglob("*") if path.is_file())
    )
    entries = []
    for path in paths:
        kind = _kind(path)
        metadata = _light_metadata(path, kind)
        relative = path.name if root.is_file() else str(path.relative_to(root))
        entries.append(
            {
                "root": str(root.parent if root.is_file() else root),
                "path": relative,
                "filename": path.name,
                "type": kind,
                "bytes": path.stat().st_size,
                **metadata,
                "checksum_algorithm": checksum,
                "checksum": _checksum(path, checksum) if checksum else None,
            }
        )
    return {
        "schema_version": "nanocheck-manifest/v1",
        "root": str(root),
        "files": entries,
    }


def serialize_manifest(manifest: dict[str, Any], output_format: str) -> str:
    if output_format == "json":
        return json.dumps(manifest, indent=2) + "\n"
    handle = io.StringIO()
    writer = csv.DictWriter(
        handle, fieldnames=MANIFEST_COLUMNS, delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(
        {column: entry.get(column) for column in MANIFEST_COLUMNS}
        for entry in manifest["files"]
    )
    return handle.getvalue()


def load_manifest(path: Path) -> list[dict[str, Any]]:
    with path.open("rt", encoding="utf-8", newline="") as handle:
        if path.suffix.lower() == ".json":
            return json.load(handle)["files"]
        return list(csv.DictReader(handle, delimiter="\t"))


def verify_manifest(path: Path) -> tuple[int, list[str]]:
    entries = load_manifest(path)
    issues: list[str] = []
    for entry in entries:
        target = Path(str(entry.get("root") or path.parent)) / str(entry["path"])
        if not target.is_file():
            issues.append(f"missing: {target}")
            continue
        expected_size = int(entry["bytes"])
        if target.stat().st_size != expected_size:
            issues.append(f"size mismatch: {target}")
            continue
        algorithm = entry.get("checksum_algorithm")
        expected = entry.get("checksum")
        if algorithm and expected and _checksum(target, str(algorithm)) != expected:
            issues.append(f"checksum mismatch: {target}")
    return len(entries), issues
