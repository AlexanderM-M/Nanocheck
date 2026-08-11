"""Text and tabular rendering for BAM summaries."""

from __future__ import annotations

from typing import Any


def _number(value: Any, digits: int = 1) -> str:
    if value is None:
        return "—"
    if isinstance(value, float):
        return f"{value:,.{digits}f}"
    return f"{value:,}"


def _bytes(value: int | None) -> str:
    if value is None:
        return "—"
    units = ("B", "KB", "MB", "GB", "TB")
    amount = float(value)
    for unit in units:
        if amount < 1000 or unit == units[-1]:
            return f"{amount:.1f} {unit}"
        amount /= 1000
    return str(value)


def _bases(value: int | None) -> str:
    if value is None:
        return "—"
    if value >= 1_000_000_000:
        return f"{value / 1_000_000_000:.2f} Gb"
    if value >= 1_000_000:
        return f"{value / 1_000_000:.2f} Mb"
    return f"{value:,} bp"


def _percent(value: float | None) -> str:
    return "—" if value is None else f"{100 * value:.2f} %"


def _duration(seconds: float | None) -> str:
    if seconds is None:
        return "—"
    seconds = int(seconds)
    hours, remainder = divmod(seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    return f"{hours} h {minutes:02d} min {seconds:02d} s"


def render_summary(summary: dict[str, Any], include_timeline: bool = False) -> str:
    if summary["errors"]:
        return "Nanocheck BAM summary\n\n[ERROR] " + "\n[ERROR] ".join(
            summary["errors"]
        )

    rule = "─" * 45
    lines = ["Nanocheck BAM summary", rule]

    def section(title: str, rows: list[tuple[str, str]]) -> None:
        if title:
            lines.extend(["", title, rule])
        lines.extend(f"{label:<22}{value}" for label, value in rows)

    section(
        "",
        [
            ("File", summary["filename"]),
            ("Size", _bytes(summary["file_size"])),
            ("Mode", summary["mode"].upper()),
            ("Reference", summary["reference"]),
            ("Reference fingerprint", summary["reference_fingerprint"][:12]),
            ("Contigs", _number(summary["contigs"])),
            ("Coordinate sorted", "yes" if summary["coordinate_sorted"] else "no"),
            ("Index", summary["index"] or "not found"),
        ],
    )
    section(
        "Reads",
        [
            ("Total primary", _number(summary["total_reads"], 0)),
            (
                "Mapped primary",
                _number(summary["primary_reads"] - summary["unmapped_reads"], 0),
            ),
            ("Supplementary", _number(summary["supplementary_reads"], 0)),
            ("Secondary", _number(summary["secondary_reads"], 0)),
            ("Unmapped", _number(summary["unmapped_reads"], 0)),
            ("Mapped", _percent(summary["mapped_fraction"])),
        ],
    )
    section(
        "Yield",
        [
            ("Total bases", _bases(summary["total_bases"])),
            ("Mean read length", f"{_number(summary['mean_read_length'], 0)} bp"),
            ("Median read length", f"{_number(summary['median_read_length'], 0)} bp"),
            ("Read N50", f"{_number(summary['n50'], 0)} bp"),
            ("Mean Q-score", _number(summary["mean_qscore"])),
            ("MAPQ ≥30", _percent(summary["mapq30_fraction"])),
        ],
    )
    section(
        "ONT metadata",
        [
            ("Run ID", summary["run_id"] or "—"),
            ("Flow cell", summary["flow_cell"] or "—"),
            ("Basecaller", summary["basecaller"] or "—"),
            ("Basecalling model", summary["basecalling_model"] or "—"),
            ("Modified-base model", summary["modbase_model"] or "—"),
            ("Barcode", summary["barcode"] or "—"),
            ("Sample", summary["sample"] or "—"),
        ],
    )
    section(
        "Modified bases",
        [
            ("MM present", _percent(summary["mm_fraction"])),
            ("ML present", _percent(summary["ml_fraction"])),
            (
                "Modified reads",
                f"{summary['mm_reads']:,} / {summary['primary_reads']:,}",
            ),
            ("MM without ML", _number(summary["mm_without_ml"], 0)),
            ("ML without MM", _number(summary["ml_without_mm"], 0)),
        ],
    )
    if summary["first_read"]:
        section(
            "Sequencing",
            [
                ("First read", summary["first_read"]),
                ("Last read", summary["last_read"]),
                ("Duration", _duration(summary["duration_seconds"])),
            ],
        )
    if include_timeline and summary["timeline"]:
        section(
            "Timeline",
            [
                (
                    f"minute {row['minute']}",
                    f"{row['reads']:,} reads  {_bases(row['bases'])}",
                )
                for row in summary["timeline"]
            ],
        )
    for warning in summary["warnings"]:
        lines.extend(["", f"[!] {warning}"])
    return "\n".join(lines)
