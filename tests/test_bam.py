from pathlib import Path

import pysam

from nanocheck.scanners import scan_bam


def _write_bam(path: Path, *, include_du: bool = True) -> None:
    header = {
        "HD": {"VN": "1.6"},
        "SQ": [{"SN": "chr1", "LN": 1000}],
        "RG": [
            {
                "ID": "rg1",
                "DT": "2026-01-01T00:00:00Z",
                "DS": "runid=run-1 basecall_model=model@v1",
                "PU": "FLOW1",
                "LB": "sample1",
            }
        ],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        record = pysam.AlignedSegment(bam.header)
        record.query_name = "read-1"
        record.query_sequence = "ACGT"
        record.flag = 4
        record.reference_id = -1
        record.reference_start = -1
        record.mapping_quality = 0
        record.cigar = None
        record.query_qualities = pysam.qualitystring_to_array("!!!!")
        record.set_tag("RG", "rg1")
        record.set_tag("st", "2026-01-01T00:00:01Z")
        if include_du:
            record.set_tag("du", 1.25)
        bam.write(record)


def test_bam_extracts_run_metadata(tmp_path: Path) -> None:
    path = tmp_path / "calls.bam"
    _write_bam(path)

    result = scan_bam(path)

    assert result.complete
    assert result.read_ids == {"read-1"}
    assert result.metadata["run_id"] == {"run-1"}
    assert result.metadata["flow_cell_id"] == {"FLOW1"}
    assert not result.findings


def test_bam_reports_missing_duration(tmp_path: Path) -> None:
    path = tmp_path / "calls.bam"
    _write_bam(path, include_du=False)

    result = scan_bam(path)

    assert any(finding.code == "bam.missing_du" for finding in result.findings)
