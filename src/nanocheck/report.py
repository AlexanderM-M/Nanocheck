"""Human-readable reporting."""

from __future__ import annotations

from .models import AuditReport, SEVERITY_ORDER


_SYMBOLS = {"info": "i", "warning": "!", "error": "x"}


def render_text(report: AuditReport) -> str:
    """Render a compact terminal report without optional dependencies."""
    lines = [f"nanocheck: {report.root}", ""]
    summary = report.summary
    lines.append(f"Files inspected: {summary.get('files', 0):,}")
    if summary.get("id_store"):
        lines.append(f"ID store:        {summary['id_store']}")
    for kind, count in summary.get("files_by_type", {}).items():
        reads = summary.get("reads_by_type", {}).get(kind)
        suffix = f", {reads:,} unique reads" if reads is not None else ""
        lines.append(f"  {kind:<13} {count:>6,}{suffix}")

    run_ids = summary.get("run_ids", [])
    flow_cells = summary.get("flow_cell_ids", [])
    if run_ids:
        lines.append(f"Run ID:          {', '.join(run_ids)}")
    if flow_cells:
        lines.append(f"Flow cell:       {', '.join(flow_cells)}")

    reconciliation = summary.get("reconciliation", {})
    if reconciliation.get("performed"):
        lines.extend(
            [
                "",
                "Raw/basecall reconciliation:",
                f"  raw reads                 {reconciliation['raw_reads']:>12,}",
                f"  basecalled source reads   {reconciliation['basecalled_source_reads']:>12,}",
                f"  raw without basecall      {reconciliation['raw_without_basecall']:>12,}",
                f"  basecall without raw      {reconciliation['basecalls_without_raw_source']:>12,}",
            ]
        )

    lines.extend(["", "Findings:"])
    if not report.findings:
        lines.append("  [ok] No consistency problems detected")
    else:
        findings = sorted(
            report.findings,
            key=lambda item: (-SEVERITY_ORDER[item.severity], item.code, item.path or ""),
        )
        for finding in findings:
            symbol = _SYMBOLS[finding.severity]
            lines.append(f"  [{symbol}] {finding.message}")
            if finding.path:
                lines.append(f"      {finding.path}")

    errors = sum(finding.severity == "error" for finding in report.findings)
    warnings = sum(finding.severity == "warning" for finding in report.findings)
    lines.extend(["", f"Result: {errors} error(s), {warnings} warning(s)"])
    return "\n".join(lines)
