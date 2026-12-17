"""Read-only checks for indexed alignment workflows and cohort comparisons."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from statistics import quantiles
from typing import Any

from .bam_summary import summarize_bam
from .cohort import discover_bams


def inspect_bams(
    paths: list[Path], recursive: bool = False, quick: bool = False
) -> list[dict[str, Any]]:
    rows = []
    for path in paths:
        if not path.is_dir() and not (path.is_file() and path.suffix.lower() == ".bam"):
            raise ValueError(f"expected a BAM file or directory: {path}")
    for path in discover_bams(paths, recursive):
        row = summarize_bam(path, quick=quick, details=True)
        row.pop("reference_dictionary", None)
        rows.append(row)
    if not rows:
        raise ValueError("no BAM files found")
    return rows


def readiness(row: dict[str, Any], require=()) -> list[str]:
    if row["errors"]:
        return list(row["errors"])
    problems = []
    if not row["complete"]:
        problems.append("Sampled records only. Run a full scan to assess readiness.")
    if not row["contigs"]:
        problems.append("No reference dictionary.")
    if not row["coordinate_sorted"]:
        problems.append("Header does not declare coordinate sorting.")
    if not row["observed_order"]:
        problems.append("Records are out of coordinate order.")
    if not row["index_readable"]:
        problems.append("No readable BAM index.")
    reads = row["primary_reads"]
    if not reads or row["unmapped_reads"] == reads:
        problems.append("No mapped primary reads.")
    if row["partial_mod_tags"]:
        problems.append(
            f"{row['partial_mod_tags']:,} primary reads have incomplete MM/ML pairs."
        )
    for name, count in (
        ("qs", row["qscore_reads"]),
        ("st", row["timed_reads"]),
        ("modbase", row["mm_reads"] - row["mm_without_ml"]),
    ):
        if name in require and count != reads:
            problems.append(f"{reads - count:,} primary reads lack usable {name} tags.")
    return problems


def outliers(rows: list[dict[str, Any]]) -> dict[str, list[str]]:
    """Exploratory Tukey fences on complete BAMs, with interpolated quartiles."""

    flags = defaultdict(list)
    for key, label in (
        ("total_bases", "Yield"),
        ("mean_qscore", "Mean Q-score"),
        ("mapped_fraction", "Mapped fraction"),
        ("n50", "N50"),
    ):
        values = [
            (r["path"], r[key])
            for r in rows
            if r["complete"] and not r["errors"] and r.get(key) is not None
        ]
        if len(values) < 5:
            continue
        low, _, high = quantiles([v for _, v in values], n=4, method="inclusive")
        margin = 1.5 * (high - low)
        for path, value in values:
            if value < low - margin or value > high + margin:
                direction = "low" if value < low else "high"
                flags[path].append(f"{label} is {direction} relative to this cohort.")
    return dict(flags)
