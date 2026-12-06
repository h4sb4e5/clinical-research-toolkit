# Clinical Research Toolkit

An open-source toolkit for medical research, biostatistics, and reproducible scientific workflows.

[![tests](https://github.com/h4sb4e5/clinical-research-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/h4sb4e5/clinical-research-toolkit/actions/workflows/tests.yml)

## Objectives

- Improve access to statistical research tools.
- Facilitate descriptive and inferential statistical analysis.
- Promote reproducibility in clinical research.
- Support open science in Latin America.

## What it does today (v0.1.0)

| Module | Functions | Use |
|---|---|---|
| `descriptive_statistics` | `summarize`, `format_summary`, `frequency_table`, `summarize_by_group` | n, missing values, mean ± SD, median [IQR], Shapiro-Wilk check, frequency tables |
| `confidence_intervals` | `mean_ci`, `proportion_ci` (Wilson, exact, Wald), `mean_difference_ci` (Welch), `odds_ratio_ci`, `risk_ratio_ci` | Intervals reported in clinical papers |
| `data_validation` | `validate`, `check_ranges`, `missing_report`, `find_duplicates`, `parse_decimal` | Finds missing data, implausible values, duplicated IDs and numbers stored as text (including decimal commas such as `"40,6"`) |
| `forest_plot` | `forest_plot` | Forest plots for ratios (log scale) or differences |

Every function is covered by tests that check the results against independent
calculations (SciPy or the defining equations of each method).

## Installation

Requires Python 3.9 or newer.

```bash
git clone https://github.com/h4sb4e5/clinical-research-toolkit.git
cd clinical-research-toolkit
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
pip install -e .
```

## Quick start

```python
from clinical_research_toolkit import summarize, format_summary, proportion_ci, odds_ratio_ci

s = summarize([3.8, 4.1, 3.5, None, 3.9, 4.4])
print(format_summary(s))                # 3.9 ± 0.3  (missing values are counted and skipped)

print(proportion_ci(12, 80))            # Wilson 95% CI for 12/80
print(odds_ratio_ci(10, 20, 5, 40))     # OR = 4.0 with Woolf 95% CI
```

A complete example with a synthetic cohort (validation, descriptive table,
confidence intervals and a forest plot):

```bash
python examples/synthetic_example.py
```

## Running the tests

```bash
pip install pytest
pytest
```

## Data protection

This project only uses **synthetic data**. Never commit real patient data,
identifiers or any information that could identify a person.

## Planned modules

- Inter-rater agreement (ICC, Cohen's kappa, Bland-Altman plots)
- Sample size calculation
- Table 1 export to Word and Excel
- Survival analysis basics (Kaplan-Meier)

## Project status

Early-stage development. Feedback and contributions are welcome: see
[CONTRIBUTING.md](CONTRIBUTING.md).

## Resumen en español

Herramientas de código abierto para bioestadística e investigación clínica:
estadística descriptiva, intervalos de confianza, validación de datos (incluye
números escritos con coma decimal) y gráficos de bosque. Todo está probado y
solo usa datos sintéticos.

## License

MIT License. See [LICENSE](LICENSE).
