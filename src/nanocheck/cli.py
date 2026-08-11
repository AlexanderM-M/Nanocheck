"""nanocheck command-line interface."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from . import __version__
from .audit import audit_path
from .bam_summary import summarize_bam
from .cohort import cohort_issues, render_cohort, serialize_cohort, summarize_cohort
from .manifest import build_manifest, serialize_manifest, verify_manifest
from .report import render_text
from .summary_report import render_summary


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="nanocheck",
        description="Inspect and inventory Oxford Nanopore sequencing outputs.",
    )
    parser.add_argument(
        "--version", action="version", version=f"%(prog)s {__version__}"
    )
    commands = parser.add_subparsers(dest="command", required=True)

    check = commands.add_parser(
        "check", help="check integrity and cross-file consistency"
    )
    check.add_argument("path", type=Path)
    check.add_argument("--json", action="store_true", help="write JSON to stdout")
    check.add_argument("--strict", action="store_true", help="fail on warnings")
    check.add_argument(
        "--id-store",
        choices=("auto", "memory", "disk"),
        default="auto",
        help="read-ID storage backend (default: auto; disk at 10 GiB)",
    )

    summary = commands.add_parser("summary", help="describe one BAM file")
    summary.add_argument("path", type=Path)
    mode = summary.add_mutually_exclusive_group()
    mode.add_argument(
        "--quick", action="store_true", help="inspect at most 100,000 records"
    )
    mode.add_argument(
        "--full", action="store_true", help="traverse the complete BAM (default)"
    )
    summary.add_argument("--json", action="store_true", help="write JSON to stdout")
    summary.add_argument(
        "--timeline", action="store_true", help="include per-minute sequencing yield"
    )
    summary.add_argument(
        "--timeline-output", type=Path, metavar="FILE", help="write timeline TSV"
    )

    cohort = commands.add_parser("cohort", help="summarize many BAM files")
    cohort.add_argument("paths", type=Path, nargs="+")
    cohort.add_argument("--recursive", action="store_true")
    cohort.add_argument(
        "--quick", action="store_true", help="sample at most 100,000 records per BAM"
    )
    cohort.add_argument("--output", "-o", type=Path)
    formats = cohort.add_mutually_exclusive_group()
    for name in ("tsv", "csv", "json", "jsonl"):
        formats.add_argument(
            f"--{name}", action="store_const", const=name, dest="format"
        )

    manifest = commands.add_parser("manifest", help="inventory sequencing files")
    manifest.add_argument("path", type=Path)
    manifest.add_argument("--checksum", choices=("sha256", "sha512"))
    manifest.add_argument("--output", "-o", type=Path)
    manifest_format = manifest.add_mutually_exclusive_group()
    manifest_format.add_argument(
        "--json", action="store_const", const="json", dest="format"
    )
    manifest_format.add_argument(
        "--tsv", action="store_const", const="tsv", dest="format"
    )

    verify = commands.add_parser("verify", help="verify a nanocheck manifest")
    verify.add_argument("manifest", type=Path)
    return parser


def _write(text: str, output: Path | None = None) -> None:
    if output:
        output.write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
        if text and not text.endswith("\n"):
            sys.stdout.write("\n")


def _output_format(output: Path | None, explicit: str | None, default: str) -> str:
    if explicit:
        return explicit
    if output and output.suffix.lower().lstrip(".") in {"tsv", "csv", "json", "jsonl"}:
        return output.suffix.lower().lstrip(".")
    return default


def _run_check(args: argparse.Namespace) -> int:
    report = audit_path(args.path, id_store=args.id_store)
    try:
        text = (
            json.dumps(report.to_dict(), indent=2) + "\n"
            if args.json
            else render_text(report)
        )
        _write(text)
        errors = any(item.severity == "error" for item in report.findings)
        warnings = any(item.severity == "warning" for item in report.findings)
        return 1 if errors or (args.strict and warnings) else 0
    finally:
        report.close()


def _run_summary(args: argparse.Namespace) -> int:
    summary = summarize_bam(args.path, quick=args.quick)
    text = (
        json.dumps(summary, indent=2) + "\n"
        if args.json
        else render_summary(summary, args.timeline)
    )
    _write(text)
    if args.timeline_output:
        with args.timeline_output.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=("minute", "reads", "bases"),
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(summary.get("timeline", []))
    return 1 if summary["errors"] else 0


def _run_cohort(args: argparse.Namespace) -> int:
    rows = summarize_cohort(args.paths, recursive=args.recursive, quick=args.quick)
    output_format = _output_format(
        args.output, args.format, "table" if not args.output else "tsv"
    )
    text = (
        render_cohort(rows)
        if output_format == "table"
        else serialize_cohort(rows, output_format)
    )
    _write(text, args.output)
    return (
        1
        if not rows
        or any(row["errors"] for row in rows)
        or any(issue.startswith("mixed reference") for issue in cohort_issues(rows))
        else 0
    )


def _run_manifest(args: argparse.Namespace) -> int:
    if not args.path.exists():
        print(f"nanocheck: path does not exist: {args.path}", file=sys.stderr)
        return 1
    manifest = build_manifest(args.path, checksum=args.checksum)
    output_format = _output_format(args.output, args.format, "tsv")
    _write(serialize_manifest(manifest, output_format), args.output)
    return 0


def _run_verify(path: Path) -> int:
    try:
        count, issues = verify_manifest(path)
    except (OSError, ValueError, KeyError) as exc:
        print(f"nanocheck: cannot read manifest: {exc}", file=sys.stderr)
        return 1
    if issues:
        print("\n".join(f"[ERROR] {issue}" for issue in issues))
        print(f"Verification failed: {len(issues)} problem(s) across {count} files")
        return 1
    print(f"Verified {count} file(s)")
    return 0


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "check":
        return _run_check(args)
    if args.command == "summary":
        return _run_summary(args)
    if args.command == "cohort":
        return _run_cohort(args)
    if args.command == "manifest":
        return _run_manifest(args)
    return _run_verify(args.manifest)
