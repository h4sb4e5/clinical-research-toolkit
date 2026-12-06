import pytest

from clinical_research_toolkit import forest_plot


def test_forest_plot_draws_and_saves(tmp_path):
    fig, ax = forest_plot(["A", "B", "C"], [1.5, 0.8, 2.0], [1.1, 0.5, 0.9], [2.1, 1.3, 4.4])
    assert [t.get_text() for t in ax.get_yticklabels()] == ["A", "B", "C"]
    assert ax.get_xscale() == "log"
    out = tmp_path / "forest.png"
    fig.savefig(out)
    assert out.stat().st_size > 0


def test_forest_plot_linear_scale_for_differences():
    _, ax = forest_plot(["x"], [-0.5], [-1.2], [0.2], reference=0, log_scale=False, xlabel="Mean difference")
    assert ax.get_xscale() == "linear"


def test_forest_plot_input_checks():
    with pytest.raises(ValueError):
        forest_plot(["A"], [1.0], [1.2], [2.0])  # estimate outside its interval
    with pytest.raises(ValueError):
        forest_plot(["A"], [1.0], [-0.5], [2.0])  # negative value on a log scale
    with pytest.raises(ValueError):
        forest_plot(["A", "B"], [1.0], [0.5], [2.0])  # lengths differ
