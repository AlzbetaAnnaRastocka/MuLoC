"""Manhattan plotting utilities."""

from pathlib import Path
import math
import os
import tempfile


mpl_config_dir = Path(tempfile.gettempdir()) / "muloc_matplotlib"
mpl_config_dir.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_config_dir))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def normalize_chromosome(value):
    """Convert chromosome values like 6 or Chr06 into integer 6."""
    text = str(value).strip()
    digits = "".join(character for character in text if character.isdigit())

    if not digits:
        raise ValueError(f"Cannot read chromosome value: {value}")

    return int(digits)


def read_gwas_results(gwas_file):
    """Read GAPIT GWAS results and add -log10 p-values."""
    gwas_file = Path(gwas_file)
    table = pd.read_csv(gwas_file)

    required_columns = {"Chr", "Pos", "P.value"}
    missing_columns = required_columns - set(table.columns)
    if missing_columns:
        missing_text = ", ".join(sorted(missing_columns))
        raise ValueError(f"GWAS results are missing columns: {missing_text}")

    table = table.copy()
    table["Chr"] = table["Chr"].map(normalize_chromosome)
    table["Pos"] = pd.to_numeric(table["Pos"], errors="coerce")
    table["P.value"] = pd.to_numeric(table["P.value"], errors="coerce")
    table = table.dropna(subset=["Chr", "Pos", "P.value"])
    table = table[table["P.value"] > 0].copy()
    table["Pos"] = table["Pos"].astype(int)
    table["minus_log10_p"] = table["P.value"].map(lambda value: -math.log10(value))

    return table


def find_highlight_rows(gwas_table, highlight_positions):
    """Return GWAS rows matching requested highlight positions."""
    highlighted = []

    for highlight in highlight_positions:
        wanted_chr = normalize_chromosome(highlight["chr"])
        wanted_pos = int(highlight["pos"])
        label = highlight.get("label", str(wanted_pos))

        matches = gwas_table[
            (gwas_table["Chr"] == wanted_chr)
            & (gwas_table["Pos"] == wanted_pos)
        ].copy()

        if len(matches) == 0:
            print(f"Highlight position not found in GWAS results: Chr{wanted_chr}:{wanted_pos}")
            continue

        matches["highlight_label"] = label
        highlighted.append(matches)

    if not highlighted:
        return pd.DataFrame(columns=list(gwas_table.columns) + ["highlight_label"])

    return pd.concat(highlighted, ignore_index=True)


def make_manhattan_plot(gwas_table, highlighted_rows, output_png, output_pdf=None, title=None):
    """Create a regional Manhattan plot with optional highlighted points."""
    output_png = Path(output_png)
    output_png.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(10, 5))

    ax.scatter(
        gwas_table["Pos"],
        gwas_table["minus_log10_p"],
        s=14,
        color="#355C7D",
        alpha=0.75,
        linewidths=0,
    )

    if len(highlighted_rows) > 0:
        ax.scatter(
            highlighted_rows["Pos"],
            highlighted_rows["minus_log10_p"],
            s=70,
            color="#F26B38",
            edgecolors="black",
            linewidths=0.7,
            zorder=3,
        )

        for _, row in highlighted_rows.iterrows():
            ax.annotate(
                str(row["highlight_label"]),
                xy=(row["Pos"], row["minus_log10_p"]),
                xytext=(6, 6),
                textcoords="offset points",
                fontsize=8,
                color="#222222",
            )

    if title:
        ax.set_title(title)

    ax.set_xlabel("Position")
    ax.set_ylabel("-log10(P.value)")
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()

    fig.savefig(output_png, dpi=300)

    if output_pdf is not None:
        fig.savefig(output_pdf)

    plt.close(fig)

