"""End-to-end example with SYNTHETIC data (no real patients).

Run from the repository root:

    python examples/synthetic_example.py

It creates a fictitious cohort of 120 adults, checks the data, prints a
descriptive table and confidence intervals, and saves a forest plot to
``examples/output/forest_plot.png``.
"""

from pathlib import Path

import numpy as np

from clinical_research_toolkit import (
    format_summary,
    forest_plot,
    frequency_table,
    mean_ci,
    odds_ratio_ci,
    proportion_ci,
    summarize,
    validate,
)

rng = np.random.default_rng(2026)
N = 120

# --- 1. A fictitious cohort --------------------------------------------------
age = rng.normal(58, 14, N).round()
sex = rng.choice(["Female", "Male"], N, p=[0.42, 0.58])
diabetes = rng.random(N) < 0.40
albumin = rng.normal(3.8, 0.45, N).round(1)  # g/dL
# Muscle thickness (cm, ultrasound) is simulated to decrease with age, low
# albumin and diabetes, so the example shows associations of plausible size.
muscle_thickness = (
    2.2 - 0.015 * (age - 58) + 0.35 * (albumin - 3.8) - 0.20 * diabetes + rng.normal(0, 0.35, N)
).round(2)
low_muscle = muscle_thickness < 1.8

records = [
    {"id": f"S{i:03d}", "age": a, "albumin": alb, "muscle_cm": m}
    for i, (a, alb, m) in enumerate(zip(age, albumin, muscle_thickness), start=1)
]
# Introduce the kind of errors real spreadsheets have
records[4]["albumin"] = "3,6"  # decimal comma stored as text
records[9]["albumin"] = 36  # misplaced decimal point
records[15]["age"] = None  # missing value
records[20]["id"] = "S003"  # duplicated identifier

# --- 2. Validate before analysing --------------------------------------------
report = validate(records, {"age": (18, 110), "albumin": (1.0, 6.0), "muscle_cm": (0.2, 6.0)}, id_field="id")
print(f"Records: {report['n_records']}")
for issue in report["out_of_range"]:
    print(f"  row {issue['row']:>3} {issue['id']}: {issue['field']} = {issue['value']!r} -> {issue['problem']}")
print(f"  duplicated identifiers: {report['duplicates']}")
for row in report["missing"]:
    if row["missing"]:
        print(f"  missing {row['field']}: {row['missing']} ({row['percent']:.1f}%)")

# --- 3. Descriptive table -----------------------------------------------------
print("\nDescriptive statistics")
for name, values in [("Age, years", age), ("Albumin, g/dL", albumin), ("Muscle thickness, cm", muscle_thickness)]:
    s = summarize(values)
    print(f"  {name:<22} {format_summary(s):<18} (n={s['n']}, reported as {s['suggested_format']})")
for row in frequency_table(sex):
    print(f"  Sex: {row['category']:<8} {row['n']:>3} ({row['percent']:.1f}%)")

# --- 4. Confidence intervals ---------------------------------------------------
m = mean_ci(muscle_thickness)
p = proportion_ci(int(low_muscle.sum()), N)
print(f"\nMean muscle thickness: {m['estimate']:.2f} cm (95% CI {m['lower']:.2f} to {m['upper']:.2f})")
print(f"Low muscle thickness: {100 * p['estimate']:.1f}% (95% CI {100 * p['lower']:.1f} to {100 * p['upper']:.1f}, Wilson)")

# --- 5. Odds ratios and forest plot -------------------------------------------
def two_by_two(exposure, outcome):
    a = int(np.sum(exposure & outcome))
    b = int(np.sum(exposure & ~outcome))
    c = int(np.sum(~exposure & outcome))
    d = int(np.sum(~exposure & ~outcome))
    return a, b, c, d


exposures = {
    "Diabetes": diabetes,
    "Age ≥ 65": age >= 65,
    "Albumin < 3.5 g/dL": albumin < 3.5,
    "Male sex": sex == "Male",
}
labels, estimates, lowers, uppers = [], [], [], []
for label, exposure in exposures.items():
    ci = odds_ratio_ci(*two_by_two(exposure, low_muscle))
    labels.append(label)
    estimates.append(ci["estimate"])
    lowers.append(ci["lower"])
    uppers.append(ci["upper"])

out_dir = Path(__file__).parent / "output"
out_dir.mkdir(exist_ok=True)
fig, _ = forest_plot(labels, estimates, lowers, uppers, title="Low muscle thickness (synthetic data)")
fig.savefig(out_dir / "forest_plot.png", dpi=150, bbox_inches="tight")
print(f"\nForest plot saved to {out_dir / 'forest_plot.png'}")
