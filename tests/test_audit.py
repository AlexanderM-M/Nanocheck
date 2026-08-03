from pathlib import Path

from nanocheck.audit import audit_path
from nanocheck.models import FileScan
import nanocheck.audit as audit_module


def test_no_supported_files_is_an_error(tmp_path: Path) -> None:
    report = audit_path(tmp_path)

    assert report.findings[0].code == "input.no_supported_files"


def test_cross_format_reconciliation(monkeypatch, tmp_path: Path) -> None:
    pod5_path = tmp_path / "reads.pod5"
    bam_path = tmp_path / "calls.bam"
    pod5_path.touch()
    bam_path.touch()

    def fake_discovery(root: Path):
        def raw_scan(path: Path) -> FileScan:
            return FileScan(
                path=path,
                kind="pod5",
                records=2,
                read_ids={"raw-1", "raw-2"},
                source_read_ids={"raw-1", "raw-2"},
            )

        def called_scan(path: Path) -> FileScan:
            return FileScan(
                path=path,
                kind="bam",
                records=1,
                read_ids={"child-1"},
                source_read_ids={"raw-1"},
            )

        return [(pod5_path, raw_scan), (bam_path, called_scan)]

    monkeypatch.setattr(audit_module, "discover_files", fake_discovery)

    report = audit_path(tmp_path)

    assert report.summary["reconciliation"]["raw_without_basecall"] == 1
    assert any(
        finding.code == "reads.raw_without_basecall" for finding in report.findings
    )
