"""Generate small deterministic BAMs for exercising NanoCheck locally."""

from __future__ import annotations

import argparse
import random
from array import array
from datetime import datetime, timedelta, timezone
from pathlib import Path

import pysam


def make_bam(folder: Path, sample: int, reads: int) -> None:
    rng = random.Random(sample)
    path = folder / f"demo-{sample:02d}.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "demo", "LN": reads * 10 + 50_000}],
        "RG": [
            {
                "ID": "demo",
                "LB": f"Synthetic {sample:02d}",
                "DS": "basecall_model=demo_sup",
            }
        ],
    }
    start = datetime(2026, 1, 1, tzinfo=timezone.utc)
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for i in range(reads if sample != 5 else reads // 5):
            record = pysam.AlignedSegment(bam.header)
            record.query_name = f"synthetic-{sample}-{i}"
            length = min(40_000, int(rng.lognormvariate(7.7, 0.75)) + 1)
            record.query_sequence = ("ACGT" * (1 + length // 4))[:length]
            record.reference_id = 0
            record.reference_start = 10 * i
            record.mapping_quality = 60
            record.cigar = ((0, length),)
            record.set_tag("RG", "demo")
            record.set_tag("BC", f"barcode{rng.randint(1, 4):02d}")
            record.set_tag("qs", max(1.0, rng.gauss(17, 2.5)))
            record.set_tag(
                "st", (start + timedelta(seconds=rng.randrange(7200))).isoformat()
            )
            record.set_tag("du", length / max(100.0, rng.gauss(400, 40)))
            record.set_tag("MM", "A+a,0;")
            record.set_tag("ML", array("B", [210]))
            bam.write(record)
    # Leave one file unindexed to demonstrate a failed readiness check.
    if sample != 5:
        pysam.index(str(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="new directory to create")
    parser.add_argument("--reads", type=int, default=1000)
    args = parser.parse_args()
    args.folder.mkdir()
    for sample in range(1, 6):
        make_bam(args.folder, sample, args.reads)
