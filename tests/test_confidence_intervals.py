import math

import numpy as np
import pytest
from scipy import stats

from clinical_research_toolkit import mean_ci, mean_difference_ci, odds_ratio_ci, proportion_ci, risk_ratio_ci

Z95 = stats.norm.ppf(0.975)


def test_mean_ci_matches_scipy():
    data = [4.1, 5.3, 6.0, 5.5, 4.8, 5.9, 6.2]
    ci = mean_ci(data)
    lo, hi = stats.t.interval(0.95, df=len(data) - 1, loc=np.mean(data), scale=stats.sem(data))
    assert (ci["lower"], ci["upper"]) == pytest.approx((lo, hi))


def test_mean_ci_needs_two_values():
    with pytest.raises(ValueError):
        mean_ci([5.0])


@pytest.mark.parametrize("x,n", [(0, 10), (3, 10), (81, 263), (50, 50)])
def test_wilson_bounds_invert_the_score_test(x, n):
    # At each Wilson limit p0, the score statistic (p - p0) / sqrt(p0(1-p0)/n) equals ±z.
    ci = proportion_ci(x, n, method="wilson")
    p = x / n
    for p0 in (ci["lower"], ci["upper"]):
        if 0 < p0 < 1:
            z = abs(p - p0) / math.sqrt(p0 * (1 - p0) / n)
            assert z == pytest.approx(Z95, rel=1e-6)


@pytest.mark.parametrize("x,n", [(0, 10), (3, 10), (81, 263), (10, 10)])
def test_exact_bounds_satisfy_binomial_equations(x, n):
    ci = proportion_ci(x, n, method="exact")
    if x > 0:
        assert stats.binom.sf(x - 1, n, ci["lower"]) == pytest.approx(0.025, rel=1e-6)
    else:
        assert ci["lower"] == 0
    if x < n:
        assert stats.binom.cdf(x, n, ci["upper"]) == pytest.approx(0.025, rel=1e-6)
    else:
        assert ci["upper"] == 1


def test_exact_zero_events_closed_form():
    # With 0 events the exact upper limit is 1 - (alpha/2)^(1/n).
    assert proportion_ci(0, 10, method="exact")["upper"] == pytest.approx(1 - 0.025 ** (1 / 10))


def test_wald_is_clipped_to_valid_range():
    ci = proportion_ci(1, 20, method="wald")
    assert ci["lower"] == 0.0


def test_proportion_ci_input_checks():
    with pytest.raises(ValueError):
        proportion_ci(5, 3)
    with pytest.raises(ValueError):
        proportion_ci(1, 10, method="other")


def test_mean_difference_agrees_with_welch_t_test():
    rng = np.random.default_rng(7)
    a, b = rng.normal(10, 2, 30), rng.normal(9, 3, 25)
    ci = mean_difference_ci(a, b)
    t_crit = stats.t.ppf(0.975, ci["df"])
    se = (ci["upper"] - ci["lower"]) / (2 * t_crit)
    welch = stats.ttest_ind(a, b, equal_var=False)
    assert ci["estimate"] / se == pytest.approx(welch.statistic)


def test_odds_ratio_woolf():
    ci = odds_ratio_ci(10, 20, 5, 40)
    se = math.sqrt(1 / 10 + 1 / 20 + 1 / 5 + 1 / 40)
    assert ci["estimate"] == pytest.approx(4.0)
    assert ci["lower"] == pytest.approx(4.0 * math.exp(-Z95 * se))
    assert ci["upper"] == pytest.approx(4.0 * math.exp(Z95 * se))
    assert ci["corrected"] is False


def test_odds_ratio_zero_cell_is_corrected():
    ci = odds_ratio_ci(0, 10, 5, 10)
    assert ci["corrected"] is True
    assert ci["estimate"] == pytest.approx((0.5 * 10.5) / (10.5 * 5.5))


def test_risk_ratio():
    ci = risk_ratio_ci(10, 20, 5, 40)
    se = math.sqrt(1 / 10 - 1 / 30 + 1 / 5 - 1 / 45)
    assert ci["estimate"] == pytest.approx(3.0)
    assert ci["lower"] == pytest.approx(3.0 * math.exp(-Z95 * se))
    assert ci["upper"] == pytest.approx(3.0 * math.exp(Z95 * se))
