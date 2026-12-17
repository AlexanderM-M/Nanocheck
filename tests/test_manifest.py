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


def test_verify_destination_and_reject_ambiguous_source(tmp_path, capsys):
    from nanocheck.cli import main

    source = tmp_path / "source"
    dest = tmp_path / "destination"
    source.mkdir()
    dest.mkdir()
    (source / "notes").write_text("AAAA")
    for ext in ("json", "tsv"):
        manifest = str(dest / f"files.{ext}")
        (dest / "notes").write_text("BBBB")
        assert (
            main(["manifest", str(source), "--checksum", "sha256", "-o", manifest]) == 0
        )
        assert main(["verify", manifest]) == 1
        assert "--root" in capsys.readouterr().err
        assert main(["verify", manifest, "--root", str(dest)]) == 1
        assert "checksum mismatch" in capsys.readouterr().out
        assert main(["verify", manifest, "--root", str(source)]) == 0
        (dest / "notes").write_text("AAAA")
        assert main(["verify", manifest, "--root", str(dest)]) == 0
        (dest / "notes").unlink()
        assert main(["verify", manifest, "--root", str(dest)]) == 1


def test_portable_manifest_relocation_and_regeneration(tmp_path):
    from nanocheck.cli import main

    src = tmp_path / "original"
    src.mkdir()
    (src / "data").write_text("test")
    output = src / "files.json"
    for _ in range(2):
        assert main(["manifest", str(src), "--portable", "-o", str(output)]) == 0
    assert str(src) not in output.read_text()
    dest = src.rename(tmp_path / "copy")
    assert verify_manifest(dest / "files.json") == (1, [])


def test_invalid_manifests_do_not_succeed(tmp_path):
    from nanocheck.cli import main

    (tmp_path / "file").write_text("A")
    tsv = tmp_path / "manifest.tsv"
    for invalid in (
        "",
        "path\tbytes\n",
        "bad\tcolumns\nfile\t1\n",
        "path\tbytes\nfile\t1\nfile\t1\n",
        "path\tbytes\nfile\t-1\n",
        "path\tbytes\tchecksum_algorithm\nfile\t1\tsha256\n",
        "path\tbytes\tchecksum\nfile\t1\tabc\n",
    ):
        tsv.write_text(invalid)
        assert main(["verify", str(tsv)]) == 1
    document = tmp_path / "manifest.json"
    for invalid in (
        "[]",
        "{}",
        '{"schema_version":"nanocheck-manifest/v1","files":[null]}',
    ):
        document.write_text(invalid)
        assert main(["verify", str(document)]) == 1


def test_verify_rejects_paths_outside_root(tmp_path):
    from nanocheck.cli import main

    folder = tmp_path / "folder"
    folder.mkdir()
    outside = tmp_path / "outside"
    outside.write_text("A")
    (folder / "link").symlink_to(outside)
    manifest = tmp_path / "files.tsv"
    for name in ("../outside", str(outside), "link"):
        manifest.write_text(f"path\tbytes\n{name}\t1\n")
        assert main(["verify", str(manifest), "--root", str(folder)]) == 1
