"""Plot bootstrap support across candidate genomic positions."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

def make_bootstrap_genome_plot(frequency_summary, output_png, output_pdf=None,):
    required = {"#CHROM", "POS", "selection_frequency"}
    missing = required - set(frequency_summary.columns)

    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")

    if frequency_summary.empty:
        return None

    table = frequency_summary.sort_values(["#CHROM", "POS"]).copy()

    for column in ("#CHROM", "POS", "selection_frequency"):
        try:
            values = table[column].to_numpy(dtype=float)
        except (ValueError, TypeError) as error:
            raise ValueError(f"{column} must contain numeric values.") from error
        if not np.isfinite(values).all():
            raise ValueError(f"{column} must contain finite values.")
        if column == "selection_frequency":
            if ((values < 0) | (values > 1)).any():
                raise ValueError("selection_frequency must be between 0 and 1.")
        elif ((values <= 0) | (values != np.floor(values))).any():
            raise ValueError(f"{column} must contain positive integers.")
        table[column] = values
    table = table.sort_values(["#CHROM", "POS"])

    fig, ax = plt.subplots(figsize=(12, 5))
    try:
        offset = 0
        gap = 1_000_000
        tick_positions = []
        tick_labels = []
        colors = ["#377EB8", "#777777"]

        for number, (chromosome, group) in enumerate(table.groupby("#CHROM", sort=True)):
            genomic_positions = group["POS"].to_numpy()
            frequencies = group["selection_frequency"].to_numpy()
            plot_x = genomic_positions - genomic_positions.min() + offset
            ax.scatter(
                plot_x, frequencies, s=5,
                color=colors[number % len(colors)], rasterized=True,
            )
            tick_positions.append((plot_x.min() + plot_x.max()) / 2)
            tick_labels.append(f"Chr{int(chromosome):02d}")
            offset = plot_x.max() + gap

        ax.set_xticks(tick_positions)
        ax.set_xticklabels(tick_labels)
        ax.set_xlabel("Genomic position, grouped by chromosome")
        ax.set_ylabel("Bootstrap selection frequency")
        ax.set_title("Bootstrap selection frequency across candidate positions")
        maximum_frequency = float(table["selection_frequency"].max())
        upper_limit = maximum_frequency * 1.10 if maximum_frequency > 0 else 0.05
        ax.set_ylim(-0.02 * upper_limit, upper_limit)
        ax.grid(axis="y", alpha=0.25)
        ax.set_axisbelow(True)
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
