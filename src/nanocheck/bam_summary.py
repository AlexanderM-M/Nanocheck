"""Streaming descriptive statistics for Oxford Nanopore BAM files."""

from __future__ import annotations

import hashlib
import math
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pysam

_DS_FIELDS = {
    "run_id": re.compile(r"(?:^|\s)runid=([^\s]+)"),
    "basecalling_model": re.compile(r"(?:^|\s)basecall_model=([^\s]+)"),
    "modbase_model": re.compile(r"(?:^|\s)modbase_models?=([^\s]+)"),
}


def _one(values: set[str]) -> str | None:
    return ",".join(sorted(values)) if values else None


def _timestamp(value: object) -> datetime | None:
    try:
        text = str(value).replace("Z", "+00:00")
        parsed = datetime.fromisoformat(text)
        if parsed.tzinfo is None:
            parsed = parsed.replace(tzinfo=timezone.utc)
        return parsed
    except ValueError:
        return None


def _reference_name(contigs: list[tuple[str, int]]) -> str:
    lengths = dict(contigs)
    if lengths.get("chr1") == 248_956_422 or lengths.get("1") == 248_956_422:
        return "likely GRCh38"
    if lengths.get("chr1") == 249_250_621 or lengths.get("1") == 249_250_621:
        return "likely GRCh37"
    if lengths.get("chr1") == 248_387_328 or lengths.get("1") == 248_387_328:
        return "likely T2T-CHM13v2.0"
    return "unknown/custom"


def _index_path(path: Path) -> str | None:
    candidates = [
        Path(f"{path}.bai"),
        path.with_suffix(".bai"),
        Path(f"{path}.csi"),
        path.with_suffix(".csi"),
    ]
    return str(next((item for item in candidates if item.is_file()), "")) or None


def _quantile(histogram: Counter[int], count: int, fraction: float) -> float | None:
    if not count:
        return None
    target = (count - 1) * fraction
    lower = math.floor(target)
    upper = math.ceil(target)
    found: list[int] = []
    seen = 0
    for value, frequency in sorted(histogram.items()):
        previous = seen
        seen += frequency
        if previous <= lower < seen:
            found.append(value)
        if previous <= upper < seen:
            found.append(value)
            break
    return sum(found[-2:]) / min(2, len(found))


def _n50(histogram: Counter[int], bases: int) -> int | None:
    target = bases / 2
    seen = 0
    for length, frequency in sorted(histogram.items(), reverse=True):
        seen += length * frequency
        if seen >= target:
            return length
    return None


def _number_tag(record: pysam.AlignedSegment, tag: str) -> float | None:
    try:
        value = float(record.get_tag(tag))
    except (TypeError, ValueError, OverflowError):
        return None
    return value if math.isfinite(value) else None


def summarize_bam(
    path: Path, quick: bool = False, limit: int = 100_000, *, details: bool = False
) -> dict[str, Any]:
    path = path.resolve()
    result: dict[str, Any] = {
        "path": str(path),
        "filename": path.name,
        "file_size": path.stat().st_size if path.exists() else None,
        "mode": "quick" if quick else "full",
        "sampled_records": 0,
        "complete": False,
        "errors": [],
        "warnings": [],
    }
    if not path.is_file():
        result["errors"].append("file does not exist")
        return result

    try:
        bam = pysam.AlignmentFile(str(path), "rb", check_sq=False)
    except (OSError, ValueError) as exc:
        result["errors"].append(f"BAM cannot be opened: {exc}")
        return result

    lengths: Counter[int] = Counter()
    timeline: dict[int, list[int]] = {}
    mapqs: Counter[int] = Counter()
    metadata: dict[str, set[str]] = {key: set() for key in _DS_FIELDS}
    flow_cells: set[str] = set()
    samples: set[str] = set()
    barcodes: set[str] = set()
    basecallers: set[str] = set()
    quality_bins: Counter[int] = Counter()
    speed_bins: Counter[int] = Counter()
    length_bins: Counter[int] = Counter()
    barcode_counts: Counter[str] = Counter()
    group_barcodes: dict[str, str] = {}
    previous_position = (-1, -1)
    ordered = True
    qscore_sum = 0.0
    qscore_count = 0
    mapq_sum = 0
    mapped_primary = 0
    mapq30 = 0
    total_bases = 0
    primary = secondary = supplementary = unmapped = 0
    mm = ml = mm_without_ml = ml_without_mm = 0
    limited = False
    first_time: datetime | None = None
    last_time: datetime | None = None

    try:
        with bam:
            header = bam.header.to_dict()
            contigs = [
                (str(item.get("SN")), int(item.get("LN", 0)))
                for item in header.get("SQ", [])
                if item.get("SN")
            ]
            index_readable = bam.has_index() if details else False
            for group in header.get("RG", []):
                if group.get("PU"):
                    flow_cells.add(str(group["PU"]))
                if group.get("LB"):
                    samples.add(str(group["LB"]))
                if group.get("SM"):
                    barcodes.add(str(group["SM"]))
                label = str(group.get("SM", ""))
                if re.fullmatch(r"barcode[0-9]+|unclassified", label, re.IGNORECASE):
                    group_barcodes[str(group.get("ID"))] = label
                description = str(group.get("DS", ""))
                for key, regex in _DS_FIELDS.items():
                    if match := regex.search(description):
                        metadata[key].add(match.group(1))
            for program in header.get("PG", []):
                name = str(program.get("PN", ""))
                if name.lower() in {"dorado", "guppy", "guppy_basecaller", "minknow"}:
                    version = str(program.get("VN", "")).strip()
                    basecallers.add(f"{name} {version}".strip())

            for record in bam.fetch(until_eof=True):
                result["sampled_records"] += 1
                if details:
                    # Unplaced records belong at the end, including unmapped reads
                    # with no reference. Placed unmapped reads keep their position.
                    position = (
                        record.reference_id
                        if record.reference_id >= 0
                        else len(contigs),
                        record.reference_start,
                    )
                    if position < previous_position:
                        ordered = False
                    previous_position = position
                if record.is_secondary:
                    secondary += 1
                elif record.is_supplementary:
                    supplementary += 1
                else:
                    primary += 1
                    if record.is_unmapped:
                        unmapped += 1
                    else:
                        mapped_primary += 1
                        mapq_sum += record.mapping_quality
                        mapqs[record.mapping_quality] += 1
                        mapq30 += record.mapping_quality >= 30
                    length = record.query_length or 0
                    lengths[length] += 1
                    total_bases += length
                    if record.has_tag("qs"):
                        score = _number_tag(record, "qs")
                        if score is not None and 0 <= score <= 255:
                            qscore_sum += score
                            qscore_count += 1
                            if details:
                                quality_bins[int(score)] += 1
                    if details:
                        length_bins[length.bit_length()] += 1
                        if record.has_tag("du"):
                            duration = _number_tag(record, "du")
                            if duration and duration > 0 and length:
                                speed = length / duration
                                if math.isfinite(speed):
                                    speed_bins[min(20, int(speed / 50))] += 1
                        barcode = None
                        if record.has_tag("BC"):
                            barcode = str(record.get_tag("BC")).strip()
                        if not barcode and record.has_tag("RG"):
                            barcode = group_barcodes.get(str(record.get_tag("RG")))
                        barcode_counts[barcode or "Unassigned"] += 1
                    has_mm = record.has_tag("MM") or record.has_tag("Mm")
                    has_ml = record.has_tag("ML") or record.has_tag("Ml")
                    mm += has_mm
                    ml += has_ml
                    mm_without_ml += has_mm and not has_ml
                    ml_without_mm += has_ml and not has_mm
                    if record.has_tag("st") and (
                        stamp := _timestamp(record.get_tag("st"))
                    ):
                        first_time = (
                            stamp if first_time is None else min(first_time, stamp)
                        )
                        last_time = (
                            stamp if last_time is None else max(last_time, stamp)
                        )
                        second = int(stamp.timestamp())
                        bucket = timeline.setdefault(second, [0, 0])
                        bucket[0] += 1
                        bucket[1] += length
                if quick and result["sampled_records"] >= limit:
                    limited = True
                    break
    except (OSError, ValueError) as exc:
        result["errors"].append(f"BAM scan failed: {exc}")
        return result

    digest = hashlib.sha256()
    for name, length in contigs:
        digest.update(f"{name}\t{length}\n".encode())
    index = _index_path(path)
    timeline_rows: dict[int, list[int]] = {}
    if first_time:
        start_second = int(first_time.timestamp())
        for second, (reads, bases) in timeline.items():
            minute = (second - start_second) // 60
            bucket = timeline_rows.setdefault(minute, [0, 0])
            bucket[0] += reads
            bucket[1] += bases
    result.update(
        {
            "complete": not limited,
            "coordinate_sorted": header.get("HD", {}).get("SO") == "coordinate",
            "index": index,
            "index_present": index is not None,
            "reference": _reference_name(contigs),
            "reference_fingerprint": digest.hexdigest(),
            "contigs": len(contigs),
            "reference_dictionary": [
                {"name": name, "length": length} for name, length in contigs
            ],
            "run_id": _one(metadata["run_id"]),
            "flow_cell": _one(flow_cells),
            "sample": _one(samples),
            "barcode": _one(barcodes),
            "basecaller": _one(basecallers),
            "basecalling_model": _one(metadata["basecalling_model"]),
            "modbase_model": _one(metadata["modbase_model"]),
            "total_records": primary + secondary + supplementary,
            "total_reads": primary,
            "primary_reads": primary,
            "secondary_reads": secondary,
            "supplementary_reads": supplementary,
            "unmapped_reads": unmapped,
            "mapped_fraction": mapped_primary / primary if primary else None,
            "total_bases": total_bases,
            "mean_read_length": total_bases / primary if primary else None,
            "median_read_length": _quantile(lengths, primary, 0.5),
            "n50": _n50(lengths, total_bases),
            "mean_qscore": qscore_sum / qscore_count if qscore_count else None,
            "median_mapq": _quantile(mapqs, mapped_primary, 0.5),
            "mean_mapq": mapq_sum / mapped_primary if mapped_primary else None,
            "mapq30_fraction": mapq30 / mapped_primary if mapped_primary else None,
            "mm_fraction": mm / primary if primary else None,
            "ml_fraction": ml / primary if primary else None,
            "mm_reads": mm,
            "ml_reads": ml,
            "mm_without_ml": mm_without_ml,
            "ml_without_mm": ml_without_mm,
            "partial_mod_tags": mm_without_ml + ml_without_mm,
            "first_read": first_time.isoformat() if first_time else None,
            "last_read": last_time.isoformat() if last_time else None,
            "duration_seconds": (last_time - first_time).total_seconds()
            if first_time and last_time
            else None,
            "timeline": [
                {
                    "minute": minute,
                    "reads": timeline_rows[minute][0],
                    "bases": timeline_rows[minute][1],
                }
                for minute in sorted(timeline_rows)
            ]
            if timeline_rows
            else [],
        }
    )
    if details:
        result.update(
            index_readable=index_readable,
            observed_order=ordered,
            quality_bins=dict(sorted(quality_bins.items())),
            speed_bins=dict(sorted(speed_bins.items())),
            length_bins=dict(sorted(length_bins.items())),
            barcode_counts=dict(barcode_counts.most_common()),
            qscore_reads=qscore_count,
            timed_reads=sum(bucket[0] for bucket in timeline.values()),
        )
    if quick:
        try:
            pysam.quickcheck(str(path))
        except pysam.SamtoolsError as exc:
            result["errors"].append(f"BAM EOF/header check failed: {exc}")
    if limited:
        result["warnings"].append(
            f"statistics are based on the first {result['sampled_records']:,} records; full traversal checks were not performed"
        )
    if not index:
        result["warnings"].append("BAM index was not found")
    if header.get("HD", {}).get("SO") != "coordinate":
        result["warnings"].append("BAM header is not coordinate sorted")
    if mm_without_ml or ml_without_mm:
        result["warnings"].append(
            f"{mm_without_ml + ml_without_mm:,} primary reads contain only one of MM/ML"
        )
    return result


def model_class(model: str | None) -> str | None:
    if not model:
        return None
    lowered = model.lower()
    for name in ("sup", "hac", "fast"):
        if re.search(rf"(?:^|[_@.-]){name}(?:$|[_@.-])", lowered):
            return name.upper()
    return model
