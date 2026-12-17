import json
from pathlib import Path

import pysam
from test_summary import write_summary_bam

from nanocheck.bam_summary import summarize_bam
from nanocheck.cli import main
from nanocheck.readiness import outliers


def test_report_is_standalone_escaped_and_read_only(tmp_path: Path):
    bam = tmp_path / "<demo>&.bam"
    write_summary_bam(bam)
    output = tmp_path / "report.html"
    assert main(["report", str(bam), "-o", str(output)]) == 0
    html = output.read_text()
    assert "&lt;demo&gt;&amp;.bam" in html
    assert "<demo>" not in html and "<script" not in html
    assert "Cumulative yield" in html and "12 bp" in html
    assert "barcode01" in html and "Q18" in html and "No usable observations" in html
    assert main(["report", str(bam), "-o", str(output)]) == 1
    assert output.read_text() == html
    assert main(["report", str(bam), "-o", str(bam)]) == 1


def test_ready_requires_mapped_sorted_indexed_bam_and_optional_tags(tmp_path, capsys):
    bam = tmp_path / "example.bam"
    write_summary_bam(bam)
    assert (
        main(["ready", str(bam), "--require", "qs", "--require", "st", "--json"]) == 0
    )
    assert json.loads(capsys.readouterr().out)["ready"]
    assert main(["ready", str(bam), "--require", "modbase", "--json"]) == 1
    result = json.loads(capsys.readouterr().out)
    assert "modbase" in result["files"][0]["problems"][0]
    Path(f"{bam}.bai").write_bytes(b"invalid index")
    assert main(["ready", str(bam)]) == 1
    Path(f"{bam}.bai").unlink()
    assert main(["ready", str(bam)]) == 1
    assert not Path(f"{bam}.bai").exists()


def test_order_and_histogram_counts(tmp_path):
    source = tmp_path / "source.bam"
    write_summary_bam(source)
    target = tmp_path / "disordered.bam"
    with pysam.AlignmentFile(source, "rb") as bam:
        records = list(bam)
        with pysam.AlignmentFile(target, "wb", template=bam) as out:
            for record in reversed(records):
                record.set_tag("du", 0.02)
                record.set_tag("BC", "barcode02")
                out.write(record)
            secondary = records[0]
            secondary.flag = 256
            out.write(secondary)
    row = summarize_bam(target, details=True)
    assert not row["observed_order"] and row["coordinate_sorted"]
    assert sum(row["speed_bins"].values()) == 2
    assert row["barcode_counts"] == {"barcode02": 2}
    assert row["length_bins"] == {3: 1, 4: 1}
    assert row["quality_bins"] == {18: 1, 20: 1}


def test_mixed_cohort_and_broken_inputs(tmp_path):
    write_summary_bam(tmp_path / "a.bam")
    write_summary_bam(tmp_path / "b.bam", chr1_length=249_250_621)
    report = tmp_path / "qc.html"
    assert main(["ready", str(tmp_path)]) == 1
    assert main(["report", str(tmp_path), "-o", str(report)]) == 1
    assert "mixed reference" in report.read_text()
    invalid = tmp_path / "broken.bam"
    invalid.write_bytes(b"broken")
    assert main(["report", str(invalid), "-o", str(tmp_path / "error.html")]) == 1
    assert main(["ready", str(invalid)]) == 1
    assert main(["ready", str(tmp_path / "a.bam"), str(tmp_path / "missing.bam")]) == 1


def test_outlier_minimum_and_sampling():
    rows = [
        {"path": str(i), "total_bases": value, "errors": [], "complete": True}
        for i, value in enumerate([99, 100, 101, 102, 5])
    ]
    assert list(outliers(rows)) == ["4"]
    rows[0]["complete"] = False
    assert not outliers(rows)


def test_readme_demo_matches_cli(tmp_path, monkeypatch, capsys):
    import runpy

    root = Path(__file__).resolve().parents[1]
    make_bam = runpy.run_path(str(root / "examples" / "demo.py"))["make_bam"]
    monkeypatch.chdir(tmp_path)
    folder = Path("demo")
    folder.mkdir()
    for sample in range(1, 6):
        make_bam(folder, sample, 20)
    assert main(["ready", "demo", "--require", "modbase"]) == 1
    ready = capsys.readouterr().out
    assert ready.count("[PASS]") == 4 and "[FAIL] demo/demo-05.bam" in ready
    assert main(["report", "demo", "-o", "qc.html"]) == 0
    readme = (root / "README.md").read_text(encoding="utf-8")
    assert ready in readme and capsys.readouterr().out in readme
    assert (root / "docs/demo.gif").read_bytes().startswith(b"GIF89a")
