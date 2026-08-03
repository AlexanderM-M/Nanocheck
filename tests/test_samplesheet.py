from pathlib import Path

from nanocheck.scanners import scan_sample_sheet


def test_duplicate_barcodes_are_reported(tmp_path: Path) -> None:
    path = tmp_path / "sample_sheet.csv"
    path.write_text(
        "experiment_id,kit,flow_cell_id,barcode,sample_id\n"
        "experiment1,KIT1,FLOW1,barcode01,sample1\n"
        "experiment1,KIT1,FLOW1,barcode01,sample2\n",
        encoding="utf-8",
    )

    result = scan_sample_sheet(path)

    assert any(
        finding.code == "samplesheet.duplicate_barcodes"
        for finding in result.findings
    )
