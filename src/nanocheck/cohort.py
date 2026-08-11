"""Cohort discovery and reporting."""

from __future__ import annotations

import csv
import io
import json
from collections import Counter
from pathlib import Path
from typing import Any

from .bam_summary import model_class, summarize_bam

COHORT_COLUMNS = [
    "path",
    "filename",
    "file_size",
    "run_id",
    "flow_cell",
    "sample",
    "barcode",
    "basecaller",
    "basecalling_model",
    "modbase_model",
    "reference",
    "total_reads",
    "primary_reads",
    "secondary_reads",
    "supplementary_reads",
    "unmapped_reads",
    "mapped_fraction",
    "total_bases",
    "mean_read_length",
    "median_read_length",
    "n50",
    "mean_qscore",
    "median_mapq",
    "mapq30_fraction",
    "mm_fraction",
    "ml_fraction",
    "index_present",
    "errors",
    "warnings",
]


def discover_bams(paths: list[Path], recursive: bool = False) -> list[Path]:
    found: set[Path] = set()
    for path in paths:
        if path.is_file() and path.suffix.lower() == ".bam":
            found.add(path.resolve())
        elif path.is_dir():
            iterator = path.rglob("*") if recursive else path.iterdir()
            found.update(
                item.resolve()
                for item in iterator
                if item.is_file() and item.suffix.lower() == ".bam"
            )
    return sorted(found)


def summarize_cohort(
    paths: list[Path], recursive: bool = False, quick: bool = False
) -> list[dict[str, Any]]:
    rows = []
    for path in discover_bams(paths, recursive):
        summary = summarize_bam(path, quick=quick)
        row = {column: summary.get(column) for column in COHORT_COLUMNS}
        row["errors"] = len(summary["errors"])
        row["warnings"] = len(summary["warnings"])
        row["model"] = model_class(summary.get("basecalling_model"))
        row["reference_fingerprint"] = summary.get("reference_fingerprint")
        rows.append(row)
    return rows


def _configuration(row: dict[str, Any]) -> str | None:
    model = row.get("basecalling_model")
    if not model:
        return None
    modbase = row.get("modbase_model")
    return f"{model} + {modbase}" if modbase else str(model)


def cohort_issues(rows: list[dict[str, Any]]) -> list[str]:
    issues: list[str] = []
    references = {
        row["reference_fingerprint"] for row in rows if row.get("reference_fingerprint")
    }
    if len(references) > 1:
        counts = Counter(
            (
                row.get("reference") or "unknown/custom",
                str(row.get("reference_fingerprint") or "")[:12],
            )
            for row in rows
        )
        detail = ", ".join(
            f"{name} [{fingerprint}]: {count}"
            for (name, fingerprint), count in sorted(counts.items())
        )
        issues.append(f"mixed reference dictionaries detected ({detail})")
    configurations = Counter(
        configuration for row in rows if (configuration := _configuration(row))
    )
    if len(configurations) > 1:
        issues.append(
            f"cohort contains {len(configurations)} distinct basecalling configurations"
        )
    return issues


def serialize_cohort(rows: list[dict[str, Any]], output_format: str) -> str:
    export = [{column: row.get(column) for column in COHORT_COLUMNS} for row in rows]
    if output_format == "json":
        return json.dumps(export, indent=2) + "\n"
    if output_format == "jsonl":
        return "".join(json.dumps(row) + "\n" for row in export)
    delimiter = "\t" if output_format == "tsv" else ","
    handle = io.StringIO()
    writer = csv.DictWriter(
        handle, fieldnames=COHORT_COLUMNS, delimiter=delimiter, lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(export)
    return handle.getvalue()


def render_cohort(rows: list[dict[str, Any]]) -> str:
    if not rows:
        return "Nanocheck cohort\n\nNo BAM files found."
    headings = (
        "sample",
        "reads",
        "Gb",
        "N50",
        "Qscore",
        "mapped",
        "MM/ML",
        "model",
        "warnings",
    )
    lines = [
        "Nanocheck cohort",
        "",
        f"{headings[0]:<18}{headings[1]:>11}{headings[2]:>8}{headings[3]:>9}{headings[4]:>9}{headings[5]:>9}{headings[6]:>8}{headings[7]:>9}{headings[8]:>10}",
    ]
    for row in rows:
        sample = row.get("sample") or Path(row["filename"]).stem
        mapped = (
            "—"
            if row.get("mapped_fraction") is None
            else f"{100 * row['mapped_fraction']:.1f}%"
        )
        mod = "yes" if row.get("mm_fraction") and row.get("ml_fraction") else "no"
        lines.append(
            f"{sample[:17]:<18}{(row.get('total_reads') or 0):>11,}{(row.get('total_bases') or 0) / 1e9:>8.1f}"
            f"{(row.get('n50') or 0) / 1000:>8.1f}k{(row.get('mean_qscore') or 0):>9.1f}{mapped:>9}"
            f"{mod:>8}{str(row.get('model') or '—')[:8]:>9}{(row.get('warnings') or 0):>10}"
        )
    configurations = Counter(_configuration(row) or "unknown" for row in rows)
    if len(configurations) > 1:
        lines.extend(["", "Basecalling configurations", "─" * 45])
        lines.extend(
            f"{configuration:<36}{count:>9,}"
            for configuration, count in configurations.most_common()
        )
    issues = cohort_issues(rows)
    if issues:
        lines.extend(
            [
                "",
                *(
                    f"[ERROR] {issue}"
                    if issue.startswith("mixed reference")
                    else f"[!] {issue}"
                    for issue in issues
                ),
            ]
        )
    return "\n".join(lines)
