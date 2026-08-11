"""Data models shared by nanocheck scanners and reporters."""

from __future__ import annotations

from collections.abc import MutableSet
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

SEVERITY_ORDER = {"info": 0, "warning": 1, "error": 2}


@dataclass(frozen=True)
class Finding:
    """One actionable result from an audit."""

    severity: str
    code: str
    message: str
    path: str | None = None
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        result: dict[str, Any] = {
            "severity": self.severity,
            "code": self.code,
            "message": self.message,
        }
        if self.path is not None:
            result["path"] = self.path
        if self.details:
            result["details"] = self.details
        return result


@dataclass
class FileScan:
    """Information collected from one run file."""

    path: Path
    kind: str
    records: int = 0
    read_ids: MutableSet[str] = field(default_factory=set)
    source_read_ids: MutableSet[str] = field(default_factory=set)
    metadata: dict[str, set[str]] = field(default_factory=dict)
    metrics: dict[str, int] = field(default_factory=dict)
    findings: list[Finding] = field(default_factory=list)
    complete: bool = True

    @property
    def reads(self) -> int:
        return len(self.read_ids)

    def add_metadata(self, key: str, value: object) -> None:
        if value is None:
            return
        text = str(value).strip()
        if text:
            self.metadata.setdefault(key, set()).add(text)

    def to_dict(self, root: Path) -> dict[str, Any]:
        try:
            display_path = str(self.path.relative_to(root))
        except ValueError:
            display_path = str(self.path)
        return {
            "path": display_path,
            "kind": self.kind,
            "complete": self.complete,
            "records": self.records,
            "reads": self.reads,
            "source_reads": len(self.source_read_ids),
            "metadata": {
                key: sorted(values) for key, values in sorted(self.metadata.items())
            },
            "metrics": dict(sorted(self.metrics.items())),
            "findings": [finding.to_dict() for finding in self.findings],
        }


@dataclass
class AuditReport:
    """Complete result of scanning one path."""

    root: Path
    files: list[FileScan]
    findings: list[Finding]
    summary: dict[str, Any]
    id_store: Any = field(default=None, repr=False)

    def close(self) -> None:
        if self.id_store is not None:
            self.id_store.close()
            self.id_store = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": "nanocheck/v1",
            "root": str(self.root),
            "summary": self.summary,
            "findings": [finding.to_dict() for finding in self.findings],
            "files": [scan.to_dict(self.root) for scan in self.files],
        }
