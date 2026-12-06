"""Descriptive statistics for clinical research.

Functions return plain Python dictionaries or lists so the results are easy to
inspect, test and export. Missing values (``None`` and ``NaN``) are counted and
excluded from the calculations instead of raising errors, because incomplete
records are normal in clinical datasets.
"""

from __future__ import annotations

import math
from collections import Counter
from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np
from scipy import stats


def _clean(values: Iterable) -> tuple:
    """Return (array of valid floats, number of missing values)."""
    valid: List[float] = []
    missing = 0
    for v in values:
        if v is None:
            missing += 1
            continue
        try:
            f = float(v)
        except (TypeError, ValueError):
            raise TypeError(f"Non-numeric value found: {v!r}") from None
        if math.isnan(f):
            missing += 1
        else:
            valid.append(f)
    return np.asarray(valid, dtype=float), missing


def summarize(values: Iterable, normality_alpha: float = 0.05) -> Dict[str, Optional[float]]:
    """Summarize a numeric variable.

    Returns n, missing, mean, SD, median, quartiles (Q1, Q3), IQR, minimum,
    maximum and the Shapiro-Wilk p-value (only computed when 3 <= n <= 5000).
    ``suggested_format`` is "mean_sd" when the Shapiro-Wilk test does not
    reject normality at ``normality_alpha`` and "median_iqr" otherwise. This is
    a convenience, not a substitute for looking at the data.
    """
    x, missing = _clean(values)
    n = int(x.size)
    result: Dict[str, Optional[float]] = {
        "n": n,
        "missing": missing,
        "mean": None,
        "sd": None,
        "median": None,
        "q1": None,
        "q3": None,
        "iqr": None,
        "min": None,
        "max": None,
        "shapiro_p": None,
        "suggested_format": None,
    }
    if n == 0:
        return result
    q1, median, q3 = np.percentile(x, [25, 50, 75])
    result.update(
        mean=float(np.mean(x)),
        sd=float(np.std(x, ddof=1)) if n > 1 else None,
        median=float(median),
        q1=float(q1),
        q3=float(q3),
        iqr=float(q3 - q1),
        min=float(np.min(x)),
        max=float(np.max(x)),
    )
    if 3 <= n <= 5000 and np.ptp(x) > 0:
        p = float(stats.shapiro(x).pvalue)
        result["shapiro_p"] = p
        result["suggested_format"] = "mean_sd" if p >= normality_alpha else "median_iqr"
    else:
        result["suggested_format"] = "median_iqr"
    return result


def format_summary(summary: Dict[str, Optional[float]], style: Optional[str] = None, decimals: int = 1) -> str:
    """Format a summary as "mean ± SD" or "median [Q1–Q3]".

    ``style`` can be "mean_sd", "median_iqr" or ``None`` (use the suggested
    format stored in the summary).
    """
    style = style or summary.get("suggested_format") or "median_iqr"
    if summary.get("n", 0) == 0:
        return "—"
    if style == "mean_sd":
        if summary["sd"] is None:
            return f"{summary['mean']:.{decimals}f}"
        return f"{summary['mean']:.{decimals}f} ± {summary['sd']:.{decimals}f}"
    if style == "median_iqr":
        return f"{summary['median']:.{decimals}f} [{summary['q1']:.{decimals}f}–{summary['q3']:.{decimals}f}]"
    raise ValueError("style must be 'mean_sd', 'median_iqr' or None")


def frequency_table(values: Iterable, include_missing: bool = True) -> List[Dict[str, object]]:
    """Counts and percentages of a categorical variable.

    Percentages use the non-missing values as denominator. When
    ``include_missing`` is true a final row reports the missing values.
    Categories are sorted by decreasing frequency.
    """
    items = list(values)
    missing = sum(1 for v in items if v is None or (isinstance(v, float) and math.isnan(v)))
    valid = [v for v in items if not (v is None or (isinstance(v, float) and math.isnan(v)))]
    total = len(valid)
    rows: List[Dict[str, object]] = []
    for category, count in Counter(valid).most_common():
        rows.append({"category": category, "n": count, "percent": 100.0 * count / total if total else 0.0})
    if include_missing and missing:
        rows.append({"category": "Missing", "n": missing, "percent": None})
    return rows


def summarize_by_group(values: Sequence, groups: Sequence) -> Dict[object, Dict[str, Optional[float]]]:
    """Apply :func:`summarize` to each group. ``values`` and ``groups`` must have the same length."""
    if len(values) != len(groups):
        raise ValueError("values and groups must have the same length")
    buckets: Dict[object, list] = {}
    for v, g in zip(values, groups):
        buckets.setdefault(g, []).append(v)
    return {g: summarize(vs) for g, vs in buckets.items()}
