"""Pie charts for MuLoC selected-position resolution."""

from pathlib import Path
import os
import tempfile


mpl_config_dir = Path(tempfile.gettempdir()) / "muloc_matplotlib"
mpl_config_dir.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_config_dir))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def make_resolution_pie_chart(selected_positions, output_png, output_pdf=None, title=None):
    """Plot how many class-1 samples each selected position resolves."""
    if selected_positions is None or len(selected_positions) == 0:
        return None

    required_columns = {"position_key", "new_class1_resolved"}
    missing_columns = required_columns - set(selected_positions.columns)
    if missing_columns:
        missing_text = ", ".join(sorted(missing_columns))
        raise ValueError(f"Selected positions table is missing columns: {missing_text}")

    table = selected_positions.copy()
    table = table[table["new_class1_resolved"] > 0].copy()

    if len(table) == 0:
        return None

    values = table["new_class1_resolved"].tolist()
    labels = table["position_key"].tolist()

    total_class1 = None
    if "total_class1_count" in table.columns:
        total_class1 = int(table["total_class1_count"].dropna().iloc[0])
    elif "resolved_class1" in table.columns and "unresolved_class1" in table.columns:
        last_row = table.iloc[-1]
        total_class1 = int(last_row["resolved_class1"] + last_row["unresolved_class1"])

    unresolved = 0
    if "unresolved_class1" in table.columns:
        unresolved = int(table.iloc[-1]["unresolved_class1"])
    elif total_class1 is not None:
        unresolved = max(0, total_class1 - sum(values))

    if unresolved > 0:
        values.append(unresolved)
        labels.append("unresolved")

    denominator = total_class1 if total_class1 else sum(values)
    pie_labels = [
        f"{label}\n{value} samples ({value / denominator * 100:.1f}%)"
        for label, value in zip(labels, values)
    ]

    colors = plt.get_cmap("tab20").colors[: len(values)]
    if labels[-1] == "unresolved":
        colors = list(colors)
        colors[-1] = "#bdbdbd"

    fig, ax = plt.subplots(figsize=(8, 6))
    wedges, _texts = ax.pie(
        values,
        labels=None,
        startangle=90,
        counterclock=False,
        colors=colors,
        wedgeprops={"edgecolor": "white", "linewidth": 1},
    )

    ax.legend(
        wedges,
        pie_labels,
        title="Positions",
        loc="center left",
        bbox_to_anchor=(1.0, 0.5),
        frameon=False,
    )
    ax.set_title(title or "MuLoC class-1 samples resolved by position")
    ax.axis("equal")

    output_png = Path(output_png)
    output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_png, dpi=300, bbox_inches="tight")

    if output_pdf is not None:
        output_pdf = Path(output_pdf)
        output_pdf.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_pdf, bbox_inches="tight")

    plt.close(fig)
    return output_png
