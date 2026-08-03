from pathlib import Path

from nanocheck.scanners import scan_fastq


def test_fastq_metadata_and_parent_ids(tmp_path: Path) -> None:
    path = tmp_path / "reads.fastq"
    path.write_text(
        "@child runid=run-1 flow_cell_id=FLOW1 barcode=barcode01 "
        "parent_read_id=parent\nACGT\n+\n!!!!\n",
        encoding="utf-8",
    )

    result = scan_fastq(path)

    assert result.complete
    assert result.read_ids == {"child"}
    assert result.source_read_ids == {"parent"}
    assert result.metadata["run_id"] == {"run-1"}
    assert result.metadata["flow_cell_id"] == {"FLOW1"}


def test_wrapped_fastq_is_supported(tmp_path: Path) -> None:
    path = tmp_path / "wrapped.fq"
    path.write_text("@read-1\nAC\nGT\n+\n!!\n!!\n", encoding="utf-8")

    result = scan_fastq(path)

    assert result.complete
    assert result.records == 1


def test_malformed_fastq_is_an_error(tmp_path: Path) -> None:
    path = tmp_path / "bad.fastq"
    path.write_text("@read-1\nACGT\n+\n!!!\n", encoding="utf-8")

    result = scan_fastq(path)

    assert not result.complete
    assert result.findings[0].code == "fastq.malformed"
