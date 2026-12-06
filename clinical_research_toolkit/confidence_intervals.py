"""Confidence intervals commonly reported in clinical research.

Every function returns a dictionary with the point estimate, the lower and
upper limits and the confidence level, so results can be tabulated directly.
"""

from __future__ import annotations

import math
from typing import Dict, Iterable

import numpy as np
from scipy import stats


def _z(confidence: float) -> float:
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between 0 and 1")
    return float(stats.norm.ppf(1 - (1 - confidence) / 2))


def _valid(values: Iterable) -> np.ndarray:
    x = np.asarray([v for v in values if v is not None], dtype=float)
    return x[~np.isnan(x)]


def mean_ci(values: Iterable, confidence: float = 0.95) -> Dict[str, float]:
    """Confidence interval for a mean using the t distribution."""
    x = _valid(values)
    n = x.size
    if n < 2:
        raise ValueError("at least two non-missing values are needed")
    mean = float(np.mean(x))
    se = float(np.std(x, ddof=1) / math.sqrt(n))
    t = float(stats.t.ppf(1 - (1 - confidence) / 2, df=n - 1))
    return {"estimate": mean, "lower": mean - t * se, "upper": mean + t * se, "confidence": confidence, "n": n}


def proportion_ci(successes: int, n: int, confidence: float = 0.95, method: str = "wilson") -> Dict[str, float]:
    """Confidence interval for a proportion.

    Methods: ``"wilson"`` (recommended default), ``"exact"`` (Clopper-Pearson)
    and ``"wald"`` (shown for teaching; it performs poorly with small n or
    proportions near 0 or 1).
    """
    if n <= 0:
        raise ValueError("n must be positive")
    if not 0 <= successes <= n:
        raise ValueError("successes must be between 0 and n")
    p = successes / n
    alpha = 1 - confidence
    if method == "wilson":
        z = _z(confidence)
        denom = 1 + z**2 / n
        centre = (p + z**2 / (2 * n)) / denom
        half = z * math.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
        lower, upper = centre - half, centre + half
    elif method == "exact":
        lower = 0.0 if successes == 0 else float(stats.beta.ppf(alpha / 2, successes, n - successes + 1))
        upper = 1.0 if successes == n else float(stats.beta.ppf(1 - alpha / 2, successes + 1, n - successes))
    elif method == "wald":
        z = _z(confidence)
        half = z * math.sqrt(p * (1 - p) / n)
        lower, upper = p - half, p + half
    else:
        raise ValueError("method must be 'wilson', 'exact' or 'wald'")
    return {"estimate": p, "lower": max(0.0, lower), "upper": min(1.0, upper), "confidence": confidence, "method": method}


def mean_difference_ci(group_a: Iterable, group_b: Iterable, confidence: float = 0.95) -> Dict[str, float]:
    """Difference of means (A − B) with Welch's interval (unequal variances)."""
    a, b = _valid(group_a), _valid(group_b)
    if a.size < 2 or b.size < 2:
        raise ValueError("each group needs at least two non-missing values")
    va, vb = np.var(a, ddof=1) / a.size, np.var(b, ddof=1) / b.size
    diff = float(np.mean(a) - np.mean(b))
    se = math.sqrt(va + vb)
    df = (va + vb) ** 2 / (va**2 / (a.size - 1) + vb**2 / (b.size - 1))
    t = float(stats.t.ppf(1 - (1 - confidence) / 2, df=df))
    return {"estimate": diff, "lower": diff - t * se, "upper": diff + t * se, "confidence": confidence, "df": float(df)}


def _two_by_two(a: int, b: int, c: int, d: int) -> None:
    if min(a, b, c, d) < 0:
        raise ValueError("cell counts cannot be negative")


def odds_ratio_ci(a: int, b: int, c: int, d: int, confidence: float = 0.95) -> Dict[str, float]:
    """Odds ratio from a 2x2 table with Woolf's (log) interval.

    Table layout::

                    outcome+  outcome-
        exposed        a         b
        unexposed      c         d

    If any cell is zero, 0.5 is added to every cell (Haldane-Anscombe
    correction) and ``corrected`` is set to True.
    """
    _two_by_two(a, b, c, d)
    corrected = 0 in (a, b, c, d)
    if corrected:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    or_ = (a * d) / (b * c)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    z = _z(confidence)
    return {
        "estimate": or_,
        "lower": math.exp(math.log(or_) - z * se),
        "upper": math.exp(math.log(or_) + z * se),
        "confidence": confidence,
        "corrected": corrected,
    }


def risk_ratio_ci(a: int, b: int, c: int, d: int, confidence: float = 0.95) -> Dict[str, float]:
    """Risk ratio (relative risk) from a 2x2 table with a log interval.

    Uses the same table layout as :func:`odds_ratio_ci`.
    """
    _two_by_two(a, b, c, d)
    if a + b == 0 or c + d == 0:
        raise ValueError("each row of the table needs at least one subject")
    corrected = a == 0 or c == 0
    if corrected:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    r1, r0 = a / (a + b), c / (c + d)
    rr = r1 / r0
    se = math.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
    z = _z(confidence)
    return {
        "estimate": rr,
        "lower": math.exp(math.log(rr) - z * se),
        "upper": math.exp(math.log(rr) + z * se),
        "confidence": confidence,
        "corrected": corrected,
    }
