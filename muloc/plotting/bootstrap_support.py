"""Plot bootstrap support for positions selected by ordinary MuLoC."""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def make_bootstrap_support_chart(
    selected_positions,
    output_png,
    output_pdf=None,
):
    """Show how many bootstrap replicates selected each chosen position."""
    if selected_positions.empty:
        return None

    required_columns = {
        "step",
        "position_key",
        "bootstrap_selection_count",
        "bootstrap_total_runs",
    }

    missing = required_columns - set(selected_positions.columns)

    if missing:
        raise ValueError(
            f"Missing bootstrap support columns: {sorted(missing)}"
        )

    # Preserve the order in which ordinary MuLoC selected the positions.
    table = selected_positions.sort_values("step").copy()

    positions = table["position_key"].tolist()
    try:
        counts = table["bootstrap_selection_count"].to_numpy(dtype=float)
        totals = table["bootstrap_total_runs"].to_numpy(dtype=float)
    except (ValueError, TypeError) as error:
        raise ValueError("Invalid bootstrap support counts or totals.") from error

    if (
        table[
            ["bootstrap_selection_count", "bootstrap_total_runs"]
        ].isna().any().any()
        or not np.isfinite(counts).all()
        or not np.isfinite(totals).all()
        or (counts != np.floor(counts)).any()
        or (totals != np.floor(totals)).any()
        or (totals <= 0).any()
        or (counts < 0).any()
        or (counts > totals).any()
    ):
        raise ValueError("Invalid bootstrap support counts or totals.")

    if len(set(totals)) != 1:
        raise ValueError(
            "All positions must have the same number of bootstrap runs."
        )

    total_runs = int(totals[0])

    # Increase the figure height when there are more selected positions.
    figure_height = max(3, len(table) * 0.45 + 1)

    fig, ax = plt.subplots(figsize=(10, figure_height))

    try:
        bars = ax.barh(
            positions,
            counts,
            color="#377EB8",
        )

        # Put the first MuLoC selection at the top.
        ax.invert_yaxis()

        # Leave space to display labels beside the bars.
        ax.set_xlim(0, total_runs * 1.18)

        for bar, count in zip(bars, counts):
            ax.text(
                count + total_runs * 0.02,
                bar.get_y() + bar.get_height() / 2,
                f"{int(count)}/{total_runs}",
                va="center",
            )

        ax.set_xlabel("Bootstrap runs selecting the position")
        ax.set_ylabel("MuLoC selected position")
        ax.set_title("Bootstrap support for MuLoC selected positions")

        ax.set_axisbelow(True)
        ax.grid(axis="x", alpha=0.25)

        fig.tight_layout()

        output_png = Path(output_png)
        output_png.parent.mkdir(parents=True, exist_ok=True)

        fig.savefig(output_png, dpi=300, bbox_inches="tight")

        if output_pdf is not None:
            output_pdf = Path(output_pdf)
            output_pdf.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(output_pdf, bbox_inches="tight")

    finally:
        plt.close(fig)

    return output_png
