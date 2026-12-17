"""Offline, script-free BAM quality reports."""

from __future__ import annotations

from html import escape
from typing import Any

from . import __version__
from .readiness import outliers, readiness
from .summary_report import _bases, _number, _percent

_STYLE = """
*{box-sizing:border-box}
body{margin:0;color:#153542;background:#f2f6f7;font:15px/1.5 system-ui,sans-serif}
main{width:min(1100px,94%);margin:22px auto}
header{background:#123444;color:white;border-radius:16px;padding:24px 30px}
header small{letter-spacing:.14em;color:#93e5d7;font-weight:700}
h1,h2,h3,p{margin:0 0 10px}h1{font-size:clamp(24px,4vw,36px);letter-spacing:-.04em}
h2{font-size:21px;margin-top:24px}h3{font-size:16px}
.stats,.plots{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,190px),1fr));gap:16px}
.stats strong{display:block;font-size:23px}
details,article,.notice{padding:12px 18px;border-radius:12px;border:1px solid #d5e0e4;background:white;margin:8px 0}
summary{cursor:pointer;display:grid;grid-template-columns:2fr repeat(5,1fr);gap:12px;align-items:center}
summary:hover b,summary:focus b{color:#057569;text-decoration:underline}
summary b:before{content:"+ ";color:#087d72}
details[open]>summary b:before{content:"− "}
summary span,summary b,li,p{overflow-wrap:anywhere}
summary small,summary em{display:block;font-size:12px;color:#516676;font-style:normal}
summary em{color:#9e4b10}
summary span,.stats,.bar{font-variant-numeric:tabular-nums}
summary span{text-align:right}
.plots{grid-template-columns:repeat(auto-fit,minmax(min(100%,350px),1fr))}
article{background:#f7fafb;margin:0;padding:16px}
.bar{display:grid;align-items:center;grid-template-columns:minmax(80px,1fr) 2fr auto;gap:10px;font-size:13px;margin:6px 0}
.bar i{display:block;background:#0b8d7f;height:12px;border-radius:2px}
.bar span{overflow-wrap:anywhere}
.notice{padding-left:34px;background:#fff5e3;border-color:#ecd2a2;color:#854509}
.good{color:#096858}footer,article p,.hint{color:#516676;font-size:13px}
footer{margin:22px 0}svg{width:100%;height:auto;display:block}
@media(max-width:720px){summary{grid-template-columns:repeat(3,1fr)}summary b{grid-column:1/-1}
summary span{text-align:left}header{padding:18px}.stats{grid-template-columns:repeat(2,1fr)}}
@media print{body{background:white}article,summary{break-inside:avoid}header{color:#123444;background:white}}
"""


def _bars(title: str, values: list[tuple[str, int]], note: str) -> str:
    peak = max((value for _, value in values), default=0)
    bars = "".join(
        f'<div class="bar"><span>{escape(label)}</span>'
        f'<i style="width:{100 * value / peak:.2f}%"></i>{value:,}</div>'
        for label, value in values
        if value
    )
    return (
        f"<article><h3>{title}</h3><p>{note}</p>"
        f"{bars or 'No usable observations'}</article>"
    )


def _timeline(rows: list[dict[str, int]]) -> str:
    if not rows:
        return "<p>No usable read start times (st).</p>"
    last = max(1, rows[-1]["minute"] + 1)
    total = sum(row["bases"] for row in rows)
    # Keep one cumulative endpoint per horizontal pixel on long runs.
    points = {}
    bases = 0
    for row in rows:
        bases += row["bases"]
        x = round(880 * (row["minute"] + 1) / last)
        points[x] = 155 - 135 * bases / max(total, 1)
    line = " ".join(f"H{x + 20} V{y:.2f}" for x, y in points.items())
    label = f"{_bases(total)} over {last:,} minute bins"
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 195" role="img"
    aria-label="Cumulative yield, {label}" font-family="sans-serif" font-size="15" fill="#405867">
    <title>Cumulative yield · {label}</title>
    <path d="M20 20H900 M20 87.5H900 M20 155H900" stroke="#cfdddf"/>
    <path d="M20 155 {line} V155 Z" fill="#c6eee7"/>
    <path d="M20 155 {line}" stroke="#087e73" stroke-width="3" fill="none"/>
    <text x="20" y="185">0 min</text><text x="900" y="185" text-anchor="end">{last:,} min</text>
    <text x="20" y="16">{_bases(total)}</text></svg>"""


def _charts(row: dict[str, Any]) -> str:
    lengths = [
        (f"{2 ** (k - 1):,}–{2**k - 1:,}" if k else "0", n)
        for k, n in row["length_bins"].items()
    ]
    quality = [(f"Q{k}", n) for k, n in row["quality_bins"].items()]
    speeds = [
        (f"{50 * k}–<{50 * (k + 1)}" if k < 20 else "≥1,000", n)
        for k, n in row["speed_bins"].items()
    ]
    barcodes = list(row["barcode_counts"].items())
    if len(barcodes) > 20:
        barcodes = barcodes[:20] + [("Other labels", sum(n for _, n in barcodes[20:]))]
    return (
        "<article><h3>Cumulative yield</h3>"
        f"<p>Read starts grouped by minute · {row['timed_reads']:,} reads with st</p>"
        + _timeline(row["timeline"])
        + '</article><br><div class="plots">'
        + _bars("Read length", lengths, "Primary reads by length in bp")
        + _bars("Read quality", quality, "Reads by Q-score (qs rounded down)")
        + _bars(
            "Estimated speed", speeds, "Reads by sequence length / duration (du), bp/s"
        )
        + _bars(
            "Barcode composition",
            barcodes,
            "Primary reads by BC or barcode-labelled read group",
        )
        + "</div>"
    )


def _notices(messages: list[str]) -> str:
    if not messages:
        return ""
    return (
        '<ul class="notice">'
        + "".join(f"<li>{escape(m)}</li>" for m in messages)
        + "</ul>"
    )


def _sample(row: dict[str, Any], flags: list[str], opened: bool) -> str:
    problems = readiness(row)
    notes = problems + flags
    metrics = [
        ("Reads", _number(row.get("total_reads"))),
        ("Yield", _bases(row.get("total_bases"))),
        ("N50 (bp)", _number(row.get("n50"))),
        ("Mean Q", _number(row.get("mean_qscore"))),
        ("Mapped", _percent(row.get("mapped_fraction"))),
    ]
    status = (
        f"<em>{len(notes)} to review</em>"
        if notes
        else '<small class="good">Ready</small>'
    )
    cells = "".join(
        f"<span><small>{key}</small>{value}</span>" for key, value in metrics
    )
    filename = escape(row["filename"])
    sample = escape(row.get("sample") or "")
    body = _notices(notes)
    if not row["errors"]:
        reference = escape(row["reference"])
        model = escape(row["basecalling_model"] or "unknown")
        mod = escape(row["modbase_model"] or "unknown")
        body += (
            f'<p class="hint">Reference · {reference} ({row["reference_fingerprint"][:12]})'
            f" · Basecalling · {model} · Modified bases · {mod}"
            f" · MM {_percent(row['mm_fraction'])} · ML {_percent(row['ml_fraction'])}</p>"
            + _charts(row)
        )
    return (
        f"<details{' open' if opened else ''}><summary>"
        f"<b>{filename}<small>{sample}</small>{status}</b>{cells}</summary>"
        f"<hr>{body}</details>"
    )


def render_html(rows: list[dict[str, Any]], issues: list[str]) -> str:
    flags = outliers(rows)
    valid = [r for r in rows if not r["errors"]]
    reads = sum(r["total_reads"] for r in valid)
    bases = sum(r["total_bases"] for r in valid)
    mode = (
        "Quick scan · first 100,000 records per file at most"
        if rows[0]["mode"] == "quick"
        else "Full scan"
    )
    files = "".join(_sample(r, flags.get(r["path"], []), len(rows) == 1) for r in rows)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>NanoCheck · BAM quality report</title><style>{_STYLE}</style></head>
<body><main><header><small>NANOCHECK / {__version__} &nbsp; · &nbsp; {mode}</small>
<h1>BAM quality report</h1>
<div class="stats"><div>Readable files<strong>{len(valid)} / {len(rows)}</strong></div>
<div>Primary reads<strong>{reads:,}</strong></div><div>Observed yield<strong>{_bases(bases)}</strong></div>
<div>Files with outliers<strong>{len(flags)}</strong></div></div></header>
{_notices(issues)}<h2>File comparison</h2>
<p class="hint">Expand a file for charts and indexed alignment checks. Totals exclude unreadable files.
Readiness is per file. Review cohort warnings separately.</p>
{files}<footer>Outliers use 1.5 × IQR fences for yield, N50, mean Q-score and mapped fraction
when at least five complete files have the metric. Flags are descriptive. Missing values appear as —.
The yield chart credits each timed read to its start minute.</footer></main></body></html>"""
