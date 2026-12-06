import math

import pytest

from clinical_research_toolkit import check_ranges, find_duplicates, missing_report, parse_decimal, validate

RECORDS = [
    {"id": "P01", "albumin": 3.8, "weight": 70.2},
    {"id": "P02", "albumin": "3,1", "weight": 65.0},
    {"id": "P03", "albumin": 38, "weight": None},
    {"id": "P02", "albumin": "n/a", "weight": 80.5},
    {"id": "P05", "albumin": float("nan"), "weight": 0.4},
]
LIMITS = {"albumin": (1.0, 6.0), "weight": (25, 250)}


@pytest.mark.parametrize("text,expected", [("40,6", 40.6), ("40.6", 40.6), (" 7 ", 7.0), (3, 3.0)])
def test_parse_decimal(text, expected):
    assert parse_decimal(text) == pytest.approx(expected)


def test_parse_decimal_missing_and_invalid():
    assert parse_decimal(None) is None
    assert parse_decimal("") is None
    with pytest.raises(ValueError):
        parse_decimal("3,1 g/dL")


def test_missing_report():
    report = {r["field"]: r for r in missing_report(RECORDS)}
    assert report["weight"]["missing"] == 1
    assert report["albumin"]["missing"] == 1
    assert report["albumin"]["percent"] == pytest.approx(20.0)


def test_check_ranges_finds_each_problem():
    issues = check_ranges(RECORDS, LIMITS, id_field="id")
    found = {(i["row"], i["field"]): i["problem"] for i in issues}
    assert found[(1, "albumin")] == "number stored as text"
    assert found[(2, "albumin")] == "above maximum (6.0)"
    assert found[(3, "albumin")] == "not a number"
    assert found[(4, "weight")] == "below minimum (25)"
    assert (0, "albumin") not in found
    assert len(issues) == 4


def test_find_duplicates():
    assert find_duplicates(RECORDS, "id") == {"P02": [1, 3]}


def test_validate_combines_checks():
    report = validate(RECORDS, LIMITS, id_field="id")
    assert report["n_records"] == 5
    assert len(report["out_of_range"]) == 4
    assert "P02" in report["duplicates"]
