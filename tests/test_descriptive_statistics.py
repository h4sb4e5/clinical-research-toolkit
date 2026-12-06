import math

import numpy as np
import pytest

from clinical_research_toolkit import format_summary, frequency_table, summarize, summarize_by_group


def test_summarize_known_values():
    s = summarize([1, 2, 3, 4, 5])
    assert s["n"] == 5 and s["missing"] == 0
    assert s["mean"] == pytest.approx(3.0)
    assert s["sd"] == pytest.approx(math.sqrt(2.5))
    assert s["median"] == pytest.approx(3.0)
    assert (s["q1"], s["q3"], s["iqr"]) == pytest.approx((2.0, 4.0, 2.0))
    assert (s["min"], s["max"]) == (1.0, 5.0)


def test_summarize_counts_and_ignores_missing():
    s = summarize([10, None, float("nan"), 20, 30])
    assert s["n"] == 3
    assert s["missing"] == 2
    assert s["mean"] == pytest.approx(20.0)


def test_summarize_empty_and_single_value():
    assert summarize([None, None])["n"] == 0
    single = summarize([7])
    assert single["mean"] == 7 and single["sd"] is None


def test_summarize_rejects_text():
    with pytest.raises(TypeError):
        summarize([1, "two", 3])


def test_suggested_format_follows_normality():
    rng = np.random.default_rng(1)
    normal = summarize(rng.normal(50, 5, 200))
    skewed = summarize(rng.exponential(1, 200))
    assert normal["suggested_format"] == "mean_sd"
    assert skewed["suggested_format"] == "median_iqr"


def test_format_summary():
    s = summarize([1, 2, 3, 4, 5])
    assert format_summary(s, "mean_sd") == "3.0 ± 1.6"
    assert format_summary(s, "median_iqr") == "3.0 [2.0–4.0]"
    with pytest.raises(ValueError):
        format_summary(s, "other")


def test_frequency_table():
    rows = frequency_table(["F", "M", "F", None, "F"])
    assert rows[0] == {"category": "F", "n": 3, "percent": pytest.approx(75.0)}
    assert rows[1]["category"] == "M" and rows[1]["percent"] == pytest.approx(25.0)
    assert rows[-1] == {"category": "Missing", "n": 1, "percent": None}


def test_summarize_by_group():
    result = summarize_by_group([1, 2, 3, 10, 20], ["a", "a", "a", "b", "b"])
    assert result["a"]["mean"] == pytest.approx(2.0)
    assert result["b"]["mean"] == pytest.approx(15.0)
    with pytest.raises(ValueError):
        summarize_by_group([1, 2], ["a"])
