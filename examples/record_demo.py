"""Rebuild the README animation from the installed CLI (librsvg and ImageMagick)."""

from __future__ import annotations

import subprocess
import sys
from html import escape
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
COMMANDS = [
    ("nanocheck ready demo --require modbase", 1),
    ("nanocheck report demo -o qc.html", 0),
]


def render(lines: list[str], typing: bool) -> str:
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="500">',
        '<rect width="1000" height="500" rx="18" fill="#102535"/>',
        '<path d="M0 66H1000" stroke="#315064"/>',
        '<g font-family="DejaVu Sans Mono,monospace" font-size="24" fill="#e1edf4">',
        '<text x="34" y="42" fill="#74e0ce" font-weight="bold">›_  NanoCheck</text>',
        '<text x="966" y="42" text-anchor="end" font-size="19" fill="#a5bbcc">5 synthetic BAMs  /  pipeline readiness</text>',
    ]
    for n, line in enumerate(lines):
        color = "#e1edf4"
        if line.startswith("[PASS]"):
            color = "#7bddbc"
        elif line.startswith(("[FAIL]", "  -")):
            color = "#ffb774"
        elif line.startswith("$"):
            color = "#ffffff"
        text = escape(line).replace(" ", "&#160;")
        if typing and n == len(lines) - 1:
            text += '<tspan fill="#74e0ce">▌</tspan>'
        svg.append(f'<text x="36" y="{112 + n * 38}" fill="{color}">{text}</text>')
    return "".join(svg) + "</g></svg>"


def record(folder: Path) -> None:
    subprocess.run(
        [sys.executable, str(ROOT / "examples/demo.py"), "demo"], cwd=folder, check=True
    )
    lines = []
    animation = ["convert", "-loop", "0"]

    def frame(content, delay, typing=False):
        name = folder / f"{len(animation)}.png"
        subprocess.run(
            ["rsvg-convert", "-o", str(name)],
            input=render(content, typing).encode(),
            check=True,
        )
        animation.extend(["-delay", str(delay), str(name)])

    for command, expected in COMMANDS:
        result = subprocess.run(
            command.split(), check=False, cwd=folder, text=True, capture_output=True
        )
        if result.returncode != expected:
            raise RuntimeError(result.stderr or result.stdout)
        for end in range(0, len(command), 2):
            frame([*lines, "$ " + command[:end]], 8, True)
        lines.append("$ " + command)
        frame(lines, 50)
        for line in result.stdout.splitlines():
            lines.append(line)
            frame(lines, 22)
        frame(lines, 280 if expected else 370)
        lines.append("")
    subprocess.run(
        [*animation, "-layers", "Optimize", str(ROOT / "docs/demo.gif")], check=True
    )


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        record(Path(directory))
