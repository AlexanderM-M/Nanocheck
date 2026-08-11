from pathlib import Path

from nanocheck.audit import _cross_file_findings
from nanocheck.idstore import SQLiteIdStore
from nanocheck.models import FileScan


def test_disk_store_reconciles_ids_exactly(tmp_path: Path) -> None:
    store = SQLiteIdStore()
    try:
        raw = FileScan(
            tmp_path / "reads.pod5",
            "pod5",
            read_ids=store.new_set(tmp_path / "reads.pod5", "read"),
            source_read_ids=store.new_set(tmp_path / "reads.pod5", "source"),
        )
        called = FileScan(
            tmp_path / "calls.bam",
            "bam",
            read_ids=store.new_set(tmp_path / "calls.bam", "read"),
            source_read_ids=store.new_set(tmp_path / "calls.bam", "source"),
        )
        raw.read_ids.update(("raw-1", "raw-2"))
        called.read_ids.add("child-1")
        called.source_read_ids.add("raw-1")

        _, summary = _cross_file_findings([raw, called], store)

        assert summary["reconciliation"]["raw_without_basecall"] == 1
        assert summary["reads_by_type"] == {"bam": 1, "pod5": 2}
    finally:
        store.close()
