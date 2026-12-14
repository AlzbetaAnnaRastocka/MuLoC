"""Check genome plot coordinates, frequencies, files, and input validation."""

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_rgba

from muloc.plotting import bootstrap_genome as plotting


@pytest.fixture
def summary():
    return pd.DataFrame({
        "#CHROM": [12, 6, 16, 6, 12],
        "POS": [100_500, 10_000_100, 900, 10_000_000, 100_000],
        "selection_frequency": [0.25, 1, 0.5, 0, 0.75],
    })


def test_coordinates_labels_colors_and_single_save_per_format(summary, tmp_path, monkeypatch):
    from matplotlib.figure import Figure
    original = summary.copy(deep=True)
    captured, saved = [], []
    subplots, savefig = plotting.plt.subplots, Figure.savefig

    def capture(*args, **kwargs):
        fig, ax = subplots(*args, **kwargs)
        captured.append((fig, ax))
        return fig, ax

    def record_save(self, *args, **kwargs):
        saved.append(len(self.axes[0].collections))
        return savefig(self, *args, **kwargs)

    monkeypatch.setattr(plotting.plt, "subplots", capture)
    monkeypatch.setattr(Figure, "savefig", record_save)
    png, pdf = tmp_path / "images" / "genome.png", tmp_path / "pdf" / "genome.pdf"
    assert plotting.make_bootstrap_genome_plot(summary, str(png), str(pdf)) == png
    assert png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert pdf.read_bytes().startswith(b"%PDF-")
    fig, ax = captured[0]
    assert saved == [3, 3]  # Both saves occur once, after all chromosomes exist.
    points = [np.asarray(collection.get_offsets()) for collection in ax.collections]
    np.testing.assert_array_equal(points[0], [[0, 0], [100, 1]])
    np.testing.assert_array_equal(points[1], [[1_000_100, 0.75], [1_000_600, 0.25]])
    np.testing.assert_array_equal(points[2], [[2_000_600, 0.5]])
    for left, right in zip(points, points[1:]):
        assert right[0, 0] - left[-1, 0] == 1_000_000
    assert [t.get_text() for t in ax.get_xticklabels()] == ["Chr06", "Chr12", "Chr16"]
    np.testing.assert_array_equal(ax.get_xticks(), [50, 1_000_350, 2_000_600])
    for collection, color in zip(ax.collections, ["#377EB8", "#777777", "#377EB8"]):
        np.testing.assert_allclose(collection.get_facecolors()[0], to_rgba(color))
        assert collection.get_rasterized()
    assert sum(len(p) for p in points) == len(summary)
    assert not plotting.plt.fignum_exists(fig.number)
    pd.testing.assert_frame_equal(summary, original)


def test_png_only_and_single_marker_chromosome(tmp_path):
    table = pd.DataFrame({"#CHROM": [6], "POS": [1234], "selection_frequency": [0]})
    plotting.make_bootstrap_genome_plot(table, tmp_path / "genome.png")
    assert (tmp_path / "genome.png").is_file()
    assert not list(tmp_path.glob("*.pdf"))


def test_empty_summary_skips_plot(tmp_path):
    table = pd.DataFrame(columns=["#CHROM", "POS", "selection_frequency"])
    assert plotting.make_bootstrap_genome_plot(table, tmp_path / "absent" / "plot.png") is None
    assert not (tmp_path / "absent").exists()


@pytest.mark.parametrize("column", ["#CHROM", "POS", "selection_frequency"])
def test_missing_columns(summary, tmp_path, column):
    with pytest.raises(ValueError, match="Missing columns"):
        plotting.make_bootstrap_genome_plot(summary.drop(columns=column), tmp_path / "plot.png")


@pytest.mark.parametrize("column,value", [
    ("#CHROM", np.nan), ("#CHROM", 0), ("#CHROM", 1.5), ("#CHROM", "invalid"),
    ("POS", np.inf), ("POS", -1), ("POS", 0), ("POS", 1.5),
    ("selection_frequency", np.nan), ("selection_frequency", np.inf),
    ("selection_frequency", -0.1), ("selection_frequency", 1.1),
])
def test_invalid_values(summary, tmp_path, column, value):
    summary[column] = summary[column].astype(object)
    summary.loc[0, column] = value
    with pytest.raises(ValueError):
        plotting.make_bootstrap_genome_plot(summary, tmp_path / "plot.png")
    assert not (tmp_path / "plot.png").exists()


def test_closes_figure_after_save_failure(summary, tmp_path, monkeypatch):
    from matplotlib.figure import Figure
    existing = plotting.plt.get_fignums()
    def fail(*args, **kwargs):
        raise OSError("Test save failure")
    monkeypatch.setattr(Figure, "savefig", fail)
    with pytest.raises(OSError, match="Test save failure"):
        plotting.make_bootstrap_genome_plot(summary, tmp_path / "plot.png")
    assert plotting.plt.get_fignums() == existing


@pytest.mark.parametrize("maximum", [0, 0.01, 0.2, 1.0])
def test_y_axis_scales_to_observed_maximum(tmp_path, monkeypatch, maximum):
    captured = []
    subplots = plotting.plt.subplots
    def capture(*args, **kwargs):
        fig, ax = subplots(*args, **kwargs)
        captured.append(ax)
        return fig, ax
    monkeypatch.setattr(plotting.plt, "subplots", capture)
    table = pd.DataFrame({"#CHROM": [6], "POS": [1234], "selection_frequency": [maximum]})
    plotting.make_bootstrap_genome_plot(table, tmp_path / "genome.png")
    expected_upper = maximum * 1.1 if maximum else 0.05
    assert captured[0].get_ylim()[1] == pytest.approx(expected_upper)
    assert captured[0].get_ylim()[0] < 0
