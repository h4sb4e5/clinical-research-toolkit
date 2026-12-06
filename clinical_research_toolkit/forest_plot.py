"""Forest plots for estimates with confidence intervals.

Works for ratios (odds ratio, risk ratio, hazard ratio; use ``log_scale=True``
and ``reference=1``) and for differences (``log_scale=False``,
``reference=0``).
"""

from __future__ import annotations

from typing import Optional, Sequence

import matplotlib

matplotlib.use("Agg")  # no screen needed; works on servers and in tests
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402


def forest_plot(
    labels: Sequence[str],
    estimates: Sequence[float],
    lower: Sequence[float],
    upper: Sequence[float],
    reference: float = 1.0,
    log_scale: bool = True,
    xlabel: str = "Odds ratio (95% CI)",
    title: Optional[str] = None,
    show_values: bool = True,
    decimals: int = 2,
):
    """Draw a forest plot and return ``(figure, axes)``.

    The first label is drawn at the top. Each interval must contain its
    estimate; on a log scale all values must be positive.
    """
    n = len(labels)
    if not (len(estimates) == len(lower) == len(upper) == n):
        raise ValueError("labels, estimates, lower and upper must have the same length")
    if n == 0:
        raise ValueError("nothing to plot")
    for lab, e, lo, hi in zip(labels, estimates, lower, upper):
        if not lo <= e <= hi:
            raise ValueError(f"the interval for {lab!r} does not contain its estimate")
        if log_scale and lo <= 0:
            raise ValueError(f"log scale needs positive values ({lab!r})")

    fig, ax = plt.subplots(figsize=(7, 0.55 * n + 1.4))
    y = list(range(n, 0, -1))
    ax.errorbar(
        estimates,
        y,
        xerr=[[e - lo for e, lo in zip(estimates, lower)], [hi - e for e, hi in zip(estimates, upper)]],
        fmt="s",
        color="black",
        ecolor="black",
        capsize=3,
        markersize=6,
    )
    ax.axvline(reference, color="grey", linestyle="--", linewidth=1)
    if log_scale:
        ax.set_xscale("log")
        low, high = min(lower), max(upper)
        candidates = [0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1, 2, 4, 10, 20, 50, 100]
        ticks = [t for t in candidates if low / 1.5 <= t <= high * 1.5] or [reference]
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_ylim(0.3, n + 0.7)
    ax.set_xlabel(xlabel)
    if title:
        ax.set_title(title)
    if show_values:
        for yi, e, lo, hi in zip(y, estimates, lower, upper):
            ax.annotate(
                f"{e:.{decimals}f} ({lo:.{decimals}f}–{hi:.{decimals}f})",
                xy=(1.02, yi),
                xycoords=("axes fraction", "data"),
                va="center",
                fontsize=9,
            )
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    return fig, ax
