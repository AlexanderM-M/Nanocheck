from pathlib import Path

from test_summary import write_summary_bam

from nanocheck.cohort import cohort_issues, serialize_cohort, summarize_cohort


def test_cohort_detects_mixed_reference_dictionaries(tmp_path: Path) -> None:
    write_summary_bam(tmp_path / "grch38.bam")
    write_summary_bam(tmp_path / "grch37.bam", chr1_length=249_250_621)

    rows = summarize_cohort([tmp_path])

    assert len(rows) == 2
    assert any(issue.startswith("mixed reference") for issue in cohort_issues(rows))
    assert serialize_cohort(rows, "tsv").startswith("path\tfilename\t")
