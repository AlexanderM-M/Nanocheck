from pathlib import Path

from nanocheck.manifest import build_manifest, serialize_manifest, verify_manifest


def test_manifest_checksum_round_trip(tmp_path: Path) -> None:
    data = tmp_path / "notes.txt"
    data.write_text("nanocheck\n", encoding="utf-8")
    manifest = build_manifest(tmp_path, checksum="sha256")
    path = tmp_path / "manifest.json"
    path.write_text(serialize_manifest(manifest, "json"), encoding="utf-8")

    count, issues = verify_manifest(path)

    assert count == 1
    assert not issues

    data.write_text("changed!!\n", encoding="utf-8")
    _, issues = verify_manifest(path)
    assert "checksum mismatch" in issues[0]
