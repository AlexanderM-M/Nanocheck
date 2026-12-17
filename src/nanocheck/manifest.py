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

    def one(key: str) -> str | None:
        return ",".join(sorted(scan.metadata.get(key, set()))) or None

    return {
        "reads": scan.records,
        "sample": one("sample_id"),
        "run_id": one("run_id"),
        "flow_cell": one("flow_cell_id"),
        "basecalling_model": one("basecall_model"),
    }


def build_manifest(
    root: Path,
    checksum: str | None = None,
    *,
    portable: bool = False,
    exclude: Path | None = None,
) -> dict[str, Any]:
    root = root.resolve()
    paths = (
        [root]
        if root.is_file()
        else sorted(path for path in root.rglob("*") if path.is_file())
    )
    entries = []
    excluded = exclude.resolve() if exclude else None
    for path in paths:
        if path == excluded:
            continue
        kind = _kind(path)
        metadata = _light_metadata(path, kind)
        relative = path.name if root.is_file() else str(path.relative_to(root))
        entries.append(
            {
                "root": None
                if portable
                else str(root.parent if root.is_file() else root),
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
        "root": None if portable else str(root),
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
    with path.open("rt", encoding="utf-8-sig", newline="") as handle:
        if path.suffix.lower() == ".json":
            document = json.load(handle)
            if (
                not isinstance(document, dict)
                or document.get("schema_version") != "nanocheck-manifest/v1"
            ):
                raise ValueError("expected a nanocheck-manifest/v1 document")
            entries = document.get("files")
        else:
            reader = csv.DictReader(handle, delimiter="\t", strict=True)
            fields = reader.fieldnames or []
            if not {"bytes", "path"} <= set(fields) or len(set(fields)) != len(fields):
                raise ValueError(
                    "invalid TSV header (expected unique path and bytes columns)"
                )
            entries = list(reader)
    if not isinstance(entries, list) or not entries:
        raise ValueError("manifest must contain at least one file")
    return entries


def verify_manifest(path: Path, root: Path | None = None) -> tuple[int, list[str]]:
    entries = load_manifest(path)
    issues: list[str] = []
    seen: set[Path] = set()
    if root is not None and not root.is_dir():
        raise ValueError(f"verification root is not a directory: {root}")
    for number, entry in enumerate(entries, 1):
        if not isinstance(entry, dict) or None in entry:
            raise ValueError(f"invalid manifest entry {number}")
        relative = entry.get("path")
        size = entry.get("bytes")
        saved = entry.get("root")
        if (
            not isinstance(relative, str)
            or not relative
            or Path(relative).is_absolute()
            or ".." in Path(relative).parts
            or (saved is not None and not isinstance(saved, str))
            or not isinstance(size, (str, int))
            or not str(size).isascii()
            or not str(size).isdigit()
        ):
            raise ValueError(f"invalid path, root or size in entry {number}")
        algorithm = entry.get("checksum_algorithm") or ""
        expected = entry.get("checksum") or ""
        if (algorithm or expected) and (
            algorithm not in ("sha256", "sha512")
            or not isinstance(expected, str)
            or len(expected) != hashlib.new(algorithm).digest_size * 2
            or any(c not in "0123456789abcdefABCDEF" for c in expected)
        ):
            raise ValueError(f"invalid or incomplete checksum in entry {number}")
        base = (root or (Path(saved) if saved else path.parent)).resolve()
        target = base / relative
        if not target.resolve().is_relative_to(base):
            raise ValueError(f"path outside verification root: {relative}")
        if target in seen:
            raise ValueError(f"duplicate manifest entry: {relative}")
        seen.add(target)
        if root is None and saved and path.parent.resolve() != base:
            local = path.parent / relative
            if local.exists() and local.resolve() != target.resolve():
                raise ValueError(
                    f"ambiguous location for {relative}: recorded root is {base}. "
                    "Use --root DIR to select the directory to verify."
                )
        if not target.is_file():
            issues.append(f"missing: {target}")
        elif target.stat().st_size != int(size):
            issues.append(f"size mismatch: {target}")
        elif algorithm and _checksum(target, algorithm) != expected.lower():
            issues.append(f"checksum mismatch: {target}")
    return len(entries), issues
