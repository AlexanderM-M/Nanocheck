"""nanocheck command-line interface."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .audit import audit_path
from .report import render_text


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="nanocheck",
        description="Read-only consistency checks for Oxford Nanopore run outputs.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)
    check = subparsers.add_parser("check", help="inspect a run directory or data file")
    check.add_argument("path", type=Path, help="run directory or supported input file")
    check.add_argument(
        "--json",
        action="store_true",
        help="write a machine-readable JSON report to stdout",
    )
    check.add_argument(
        "--strict",
        action="store_true",
        help="return a failing exit status for warnings as well as errors",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    report = audit_path(args.path)
    if args.json:
        json.dump(report.to_dict(), sys.stdout, indent=2)
        sys.stdout.write("\n")
    else:
        print(render_text(report))

    has_errors = any(finding.severity == "error" for finding in report.findings)
    has_warnings = any(finding.severity == "warning" for finding in report.findings)
    return 1 if has_errors or (args.strict and has_warnings) else 0
