"""Data validation for clinical datasets.

The functions here look for the problems that most often break an analysis:
missing values, values outside plausible ranges, duplicated identifiers and
numbers stored as text (for example "40,6" written with a decimal comma).
They report problems; they never change the data.
"""

from __future__ import annotations

import math
import re
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

Record = Mapping[str, object]

_NUMBER = re.compile(r"^\s*[-+]?\d+([.,]\d+)?\s*$")


def _is_missing(value: object) -> bool:
    if value is None:
        return True
    if isinstance(value, float) and math.isnan(value):
        return True
    return isinstance(value, str) and value.strip() == ""


def parse_decimal(value: object) -> Optional[float]:
    """Convert numbers written as text, accepting a decimal comma.

    ``"40,6"`` and ``"40.6"`` both return 40.6. Returns ``None`` for missing
    values and raises ``ValueError`` for text that is not a single number.
    Thousand separators are not supported on purpose: "1.234" is read as 1.234.
    """
    if _is_missing(value):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    text = str(value)
    if not _NUMBER.match(text):
        raise ValueError(f"not a number: {value!r}")
    return float(text.strip().replace(",", "."))


def missing_report(records: Sequence[Record], fields: Optional[Iterable[str]] = None) -> List[Dict[str, object]]:
    """Count missing values per field (None, NaN or empty text)."""
    fields = list(fields) if fields is not None else sorted({k for r in records for k in r})
    total = len(records)
    report = []
    for field in fields:
        missing = sum(1 for r in records if _is_missing(r.get(field)))
        report.append({"field": field, "missing": missing, "percent": 100.0 * missing / total if total else 0.0})
    return report


def check_ranges(
    records: Sequence[Record],
    limits: Mapping[str, Tuple[Optional[float], Optional[float]]],
    id_field: Optional[str] = None,
) -> List[Dict[str, object]]:
    """Report values outside plausible limits or that are not numbers.

    ``limits`` maps a field to ``(minimum, maximum)``; use ``None`` for an open
    limit. Each issue has the row number (starting at 0), the identifier when
    ``id_field`` is given, the field, the value and the problem.
    """
    issues: List[Dict[str, object]] = []
    for i, record in enumerate(records):
        for field, (low, high) in limits.items():
            raw = record.get(field)
            if _is_missing(raw):
                continue
            issue = None
            try:
                value = parse_decimal(raw)
            except ValueError:
                issue = "not a number"
                value = None
            if value is not None:
                if isinstance(raw, str):
                    issue = "number stored as text"
                if low is not None and value < low:
                    issue = f"below minimum ({low})"
                elif high is not None and value > high:
                    issue = f"above maximum ({high})"
            if issue:
                issues.append({
                    "row": i,
                    "id": record.get(id_field) if id_field else None,
                    "field": field,
                    "value": raw,
                    "problem": issue,
                })
    return issues


def find_duplicates(records: Sequence[Record], id_field: str) -> Dict[object, List[int]]:
    """Return identifiers that appear more than once, with their row numbers."""
    seen: Dict[object, List[int]] = {}
    for i, record in enumerate(records):
        key = record.get(id_field)
        if _is_missing(key):
            continue
        seen.setdefault(key, []).append(i)
    return {k: rows for k, rows in seen.items() if len(rows) > 1}


def validate(
    records: Sequence[Record],
    limits: Mapping[str, Tuple[Optional[float], Optional[float]]],
    id_field: Optional[str] = None,
) -> Dict[str, object]:
    """Run all checks and return a single report."""
    return {
        "n_records": len(records),
        "missing": missing_report(records),
        "out_of_range": check_ranges(records, limits, id_field),
        "duplicates": find_duplicates(records, id_field) if id_field else {},
    }
