import pytest

from scripts.regenerate_sp_benchmark import select_members, verify_table


def test_frozen_population_ignores_new_candidates_and_reports_missing_members():
    rows = [{"accession": "original"}, {"accession": "new"}]
    assert select_members(rows, {"original"}, "labelled") == rows[:1]
    with pytest.raises(ValueError, match="labelled lost 1 frozen members: original"):
        select_members(rows[1:], {"original"}, "labelled")


@pytest.mark.parametrize("contents", ["id,other\nx,1\n", "id,value\nx,2\n", "id,value\n", "id,value\nx,1\ny,2\n"])
def test_verification_detects_schema_values_and_row_count(tmp_path, contents):
    expected = tmp_path / "expected.csv"
    expected.write_text("id,value\nx,1\n")
    actual = tmp_path / "actual.csv"
    actual.write_text(contents)
    with pytest.raises(ValueError, match="differs at CSV row"):
        verify_table(expected, actual)
