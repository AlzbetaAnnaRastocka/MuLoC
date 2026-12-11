"""Bootstrap chart contents, files, validation, and figure cleanup."""

import numpy as np
import pandas as pd
import pytest

from muloc.plotting import bootstrap_support as plotting


@pytest.fixture
def selected():
    # Unsorted steps check that selection order, rather than support, is used.
    return pd.DataFrame({
        "step": [3, 1, 2], "position_key": ["marker_C", "marker_A", "marker_B"],
        "bootstrap_selection_count": [0, 84, 100], "bootstrap_total_runs": [100] * 3,
    })


def test_chart_files_and_contents(selected, tmp_path, monkeypatch):
    original = selected.copy(deep=True)
    captured = []
    subplots = plotting.plt.subplots

    def capture(*args, **kwargs):
        fig, ax = subplots(*args, **kwargs)
        captured.append((fig, ax))
        return fig, ax

    monkeypatch.setattr(plotting.plt, "subplots", capture)
    png = tmp_path / "images" / "support.png"
    pdf = tmp_path / "pdf" / "support.pdf"
    returned = plotting.make_bootstrap_support_chart(selected, str(png), str(pdf))

    assert returned == png
    assert png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert pdf.read_bytes().startswith(b"%PDF-")
    fig, ax = captured[0]
    assert [t.get_text() for t in ax.get_yticklabels()] == ["marker_A", "marker_B", "marker_C"]
    assert [bar.get_width() for bar in ax.patches] == [84, 100, 0]
    assert [t.get_text() for t in ax.texts] == ["84/100", "100/100", "0/100"]
    assert ax.yaxis_inverted()
    assert ax.get_xlim()[1] > 100
    assert not plotting.plt.fignum_exists(fig.number)
    pd.testing.assert_frame_equal(selected, original)


def test_png_only(selected, tmp_path):
    png = tmp_path / "support.png"
    plotting.make_bootstrap_support_chart(selected, png)
    assert png.is_file()
    assert not list(tmp_path.glob("*.pdf"))


def test_empty_selection_is_skipped(tmp_path):
    folder = tmp_path / "absent"
    assert plotting.make_bootstrap_support_chart(pd.DataFrame(), folder / "chart.png") is None
    assert not folder.exists()


@pytest.mark.parametrize("column", ["step", "position_key", "bootstrap_selection_count", "bootstrap_total_runs"])
def test_missing_column_rejected(selected, tmp_path, column):
    with pytest.raises(ValueError, match="Missing bootstrap support columns"):
        plotting.make_bootstrap_support_chart(selected.drop(columns=column), tmp_path / "chart.png")


@pytest.mark.parametrize("column,value", [
    ("bootstrap_selection_count", -1), ("bootstrap_selection_count", 101),
    ("bootstrap_selection_count", np.nan), ("bootstrap_selection_count", np.inf),
    ("bootstrap_selection_count", 1.5), ("bootstrap_selection_count", "invalid"),
    ("bootstrap_total_runs", 0), ("bootstrap_total_runs", -1),
    ("bootstrap_total_runs", np.nan), ("bootstrap_total_runs", np.inf),
    ("bootstrap_total_runs", 100.5),
])
def test_invalid_support_rejected(selected, tmp_path, column, value):
    selected[column] = selected[column].astype(object)
    selected.loc[0, column] = value
    with pytest.raises(ValueError, match="Invalid bootstrap support"):
        plotting.make_bootstrap_support_chart(selected, tmp_path / "chart.png")
    assert not (tmp_path / "chart.png").exists()


def test_inconsistent_totals_rejected(selected, tmp_path):
    selected.loc[0, "bootstrap_total_runs"] = 101
    with pytest.raises(ValueError, match="same number"):
        plotting.make_bootstrap_support_chart(selected, tmp_path / "chart.png")


def test_figure_closed_if_saving_fails(selected, tmp_path, monkeypatch):
    from matplotlib.figure import Figure
    existing = plotting.plt.get_fignums()
    def fail(*args, **kwargs):
        raise OSError("Test save failure")
    monkeypatch.setattr(Figure, "savefig", fail)
    with pytest.raises(OSError, match="Test save failure"):
        plotting.make_bootstrap_support_chart(selected, tmp_path / "chart.png")
    assert plotting.plt.get_fignums() == existing
