"""Clinical Research Toolkit: biostatistics tools for reproducible clinical research."""

from .confidence_intervals import (
    mean_ci,
    mean_difference_ci,
    odds_ratio_ci,
    proportion_ci,
    risk_ratio_ci,
)
from .data_validation import check_ranges, find_duplicates, missing_report, parse_decimal, validate
from .descriptive_statistics import format_summary, frequency_table, summarize, summarize_by_group
from .forest_plot import forest_plot

__version__ = "0.1.0"

__all__ = [
    "summarize",
    "format_summary",
    "frequency_table",
    "summarize_by_group",
    "mean_ci",
    "proportion_ci",
    "mean_difference_ci",
    "odds_ratio_ci",
    "risk_ratio_ci",
    "parse_decimal",
    "missing_report",
    "check_ranges",
    "find_duplicates",
    "validate",
    "forest_plot",
]
