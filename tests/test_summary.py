from array import array
from pathlib import Path

import pysam

from nanocheck.bam_summary import summarize_bam


def write_summary_bam(path: Path, chr1_length: int = 248_956_422) -> None:
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": chr1_length}],
        "RG": [
            {
                "ID": "rg1",
                "PU": "FLOW1",
                "LB": "sample1",
                "SM": "barcode01",
                "DS": "runid=run-1 basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5 modbase_models=5mC@v1",
            }
        ],
        "PG": [{"ID": "dorado", "PN": "dorado", "VN": "1.2.3"}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        mapped = pysam.AlignedSegment(bam.header)
        mapped.query_name = "read-1"
        mapped.query_sequence = "ACGTACGT"
        mapped.query_qualities = pysam.qualitystring_to_array("IIIIIIII")
        mapped.reference_id = 0
        mapped.reference_start = 10
        mapped.mapping_quality = 60
        mapped.cigar = ((0, 8),)
        mapped.set_tag("RG", "rg1")
        mapped.set_tag("qs", 20.0)
        mapped.set_tag("st", "2026-01-01T00:00:00Z")
        mapped.set_tag("MM", "C+m,0;")
        mapped.set_tag("ML", array("B", [200]))
        bam.write(mapped)

        unmapped = pysam.AlignedSegment(bam.header)
        unmapped.query_name = "read-2"
        unmapped.query_sequence = "ACGT"
        unmapped.query_qualities = pysam.qualitystring_to_array("IIII")
        unmapped.flag = 4
        unmapped.set_tag("RG", "rg1")
        unmapped.set_tag("qs", 18.0)
        unmapped.set_tag("st", "2026-01-01T00:01:00Z")
        bam.write(unmapped)
    pysam.index(str(path))


def test_bam_summary_collects_qc_and_ont_metadata(tmp_path: Path) -> None:
    path = tmp_path / "sample.bam"
    write_summary_bam(path)

    result = summarize_bam(path)

    assert result["reference"] == "likely GRCh38"
    assert result["coordinate_sorted"]
    assert result["index_present"]
    assert result["total_reads"] == 2
    assert result["mapped_fraction"] == 0.5
    assert result["total_bases"] == 12
    assert result["n50"] == 8
    assert result["mean_qscore"] == 19.0
    assert result["mm_fraction"] == 0.5
    assert result["basecalling_model"].endswith("sup@v5")
    assert result["timeline"] == [
        {"minute": 0, "reads": 1, "bases": 8},
        {"minute": 1, "reads": 1, "bases": 4},
    ]


def test_quick_summary_is_explicitly_incomplete(tmp_path: Path) -> None:
    path = tmp_path / "sample.bam"
    write_summary_bam(path)

    result = summarize_bam(path, quick=True, limit=1)

    assert result["mode"] == "quick"
    assert not result["complete"]
    assert result["sampled_records"] == 1
    assert result["warnings"]
