"""Pipeline step: create Manhattan plots and highlight selected positions."""

from muloc.plotting.manhattan import (
    find_highlight_rows,
    make_manhattan_plot,
    read_gwas_results,
)
from muloc.steps.run_accucalc import find_gapit_gwas_file
from muloc.selection import phenotype_applies_to_region


def plot_manhattan(config, paths):
    """Create highlighted Manhattan plots for every GAPIT result."""
    manhattan_config = config.get("plots", {}).get("manhattan", {})

    if manhattan_config.get("enabled") is False:
        return []

    highlight_positions = manhattan_config.get("highlight_positions", [])
    results = []

    for region_name in config["input"]["vcf"]:
        for phenotype in config["phenotypes"]:
            if not phenotype_applies_to_region(phenotype, region_name):
                continue

            phenotype_name = phenotype["name"]

            for model in config["gapit"]["models"]:
                gapit_dir = paths["regions"][region_name]["gapit_dir"] / phenotype_name / model
                gwas_file = find_gapit_gwas_file(gapit_dir, model)

                plot_dir = gapit_dir / "plots"
                plot_dir.mkdir(parents=True, exist_ok=True)

                output_png = plot_dir / "manhattan_highlighted.png"
                output_pdf = plot_dir / "manhattan_highlighted.pdf"

                gwas_table = read_gwas_results(gwas_file)
                highlighted_rows = find_highlight_rows(gwas_table, highlight_positions)

                make_manhattan_plot(
                    gwas_table,
                    highlighted_rows,
                    output_png,
                    output_pdf=output_pdf,
                    title=f"{region_name} {phenotype_name} {model}",
                )

                results.append({
                    "region": region_name,
                    "phenotype": phenotype_name,
                    "model": model,
                    "gwas_file": gwas_file,
                    "output_png": output_png,
                    "output_pdf": output_pdf,
                })

    return results
