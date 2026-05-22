"""Pipeline step: run multilocus phenotype explanation."""

from pathlib import Path

from muloc.selection import phenotype_applies_to_region
from muloc.io.accucalc import read_accucalc_results
from muloc.io.hapmap import read_candidate_hapmaps
from muloc.io.phenotype import read_phenotype
from muloc.muloc_core.candidates import (
    add_associated_alleles,
    build_position_info_table,
    filter_candidates,
    prepare_candidate_markers,
)

from muloc.muloc_core.sample_position_matrix import (
    build_class1_matrix_directly,
)

from muloc.muloc_core.greedy import run_greedy_muloc
from muloc.muloc_core.samples_status import initialize_samples_status
from muloc.plotting.resolution_pie import make_resolution_pie_chart


def run_muloc_from_config(config, output_file=None, output_dir=None):
    """Load MuLoC candidate data from AccuCalc files listed in the config."""
    muloc_config = config.get("muloc", {})
    accucalc_files = muloc_config.get("accucalc_results", [])
    phenotype_file = muloc_config.get("phenotype_file")
    hapmap_files = muloc_config.get("hapmap_files", {})
    min_avr_acc = muloc_config.get("min_avr_acc")
    max_loci = muloc_config.get("max_loci", 4)
    misclassification_penalty = muloc_config.get(
        "misclassification_penalty",
        muloc_config.get("wt_penalty", 1),
    )
    min_new_class1_resolved = muloc_config.get("min_new_class1_resolved", 1)

    if not accucalc_files:
        raise ValueError("muloc.accucalc_results must contain at least one AccuCalc CSV file.")

    if output_dir is not None:
        output_dir = Path(output_dir).expanduser()
        output_dir.mkdir(parents=True, exist_ok=True)

    candidates = read_accucalc_results(accucalc_files)
    print(f"Loaded AccuCalc files: {len(accucalc_files)}")
    print(f"Loaded candidate rows: {len(candidates)}")

    if min_avr_acc is not None:
        filtered_candidates = filter_candidates(candidates, min_avr_acc)
    else:
        filtered_candidates = candidates.copy()
    print(f"Number of candidate positions after filtering using minimal average accuracy {min_avr_acc}% : {len(filtered_candidates)}")

    # add information whether REF and ALT are phenotype class 0 associated or phenotype class 1 associated
    filtered_candidates = prepare_candidate_markers(add_associated_alleles(filtered_candidates))
    print(filtered_candidates.head())



    hapmap_filtered_on_positions = read_candidate_hapmaps(hapmap_files, filtered_candidates)
    print(f"Loaded HapMap candidate rows: {len(hapmap_filtered_on_positions)}")

    
    
    phenotype = read_phenotype(phenotype_file)
    print(f"Loaded phenotype samples: {len(phenotype)}")
    print(f"Phenotype columns: {list(phenotype.columns)}")
    

    if output_file is None and output_dir is not None:
        output_file = output_dir / "combined_candidates.csv"

    if output_file is not None:
        output_file = Path(output_file).expanduser()
        output_file.parent.mkdir(parents=True, exist_ok=True)
        filtered_candidates.to_csv(output_file, index=False)
        print(f"Wrote combined candidates: {output_file}")

    position_info = build_position_info_table(filtered_candidates)
    class1_matrix = build_class1_matrix_directly(hapmap_filtered_on_positions, position_info)

    if output_dir is None:
        class1_matrix_file = Path("class1_matrix.csv")
        position_info_file = Path("position_info.csv")
        samples_status_initial_file = Path("samples_status_initial.csv")
        selected_positions_file = Path("muloc_selected_positions.csv")
        final_samples_status_file = Path("muloc_final_samples_status.csv")
        resolution_pie_png = Path("muloc_resolution_pie.png")
        resolution_pie_pdf = Path("muloc_resolution_pie.pdf")
    else:
        class1_matrix_file = output_dir / "class1_matrix.csv"
        position_info_file = output_dir / "position_info.csv"
        samples_status_initial_file = output_dir / "samples_status_initial.csv"
        selected_positions_file = output_dir / "muloc_selected_positions.csv"
        final_samples_status_file = output_dir / "muloc_final_samples_status.csv"
        resolution_pie_png = output_dir / "muloc_resolution_pie.png"
        resolution_pie_pdf = output_dir / "muloc_resolution_pie.pdf"

    class1_matrix.to_csv(class1_matrix_file)
    position_info.to_csv(position_info_file, index=False)

    samples_status_table = initialize_samples_status(phenotype, class1_matrix)
    samples_status_table.to_csv(samples_status_initial_file, index=True)
    print(samples_status_table.head())

    selected_positions, final_samples_status = run_greedy_muloc(
        class1_matrix,
        samples_status_table,
        position_info,
        max_loci=max_loci,
        misclassification_penalty=misclassification_penalty,
        min_new_class1_resolved=min_new_class1_resolved,
    )

    selected_positions.to_csv(selected_positions_file, index=False)
    final_samples_status.to_csv(final_samples_status_file, index=True)
    make_resolution_pie_chart(
        selected_positions,
        resolution_pie_png,
        output_pdf=resolution_pie_pdf,
        title="MuLoC class-1 samples resolved by selected positions",
    )

    print("Selected MuLoC positions:")
    print(selected_positions)

    return selected_positions


def build_muloc_config_for_phenotype(config, paths, phenotype):
    """Build MuLoC input paths from pipeline outputs for one phenotype."""
    phenotype_name = phenotype["name"]
    muloc_config = dict(config.get("muloc", {}))
    accucalc_results = []
    hapmap_files = {}

    for region_name in config["input"]["vcf"]:
        if not phenotype_applies_to_region(phenotype, region_name):
            continue

        hapmap_files[region_name] = paths["regions"][region_name]["hapmap_file"]

        for model in config["gapit"]["models"]:
            accucalc_file = (
                paths["regions"][region_name]["accucalc_dir"]
                / phenotype_name
                / model
                / "Acc_results_all.csv"
            )
            accucalc_results.append(accucalc_file)

    muloc_config["phenotype_file"] = phenotype["file"]
    muloc_config["hapmap_files"] = hapmap_files
    muloc_config["accucalc_results"] = accucalc_results

    return {"project": config["project"], "muloc": muloc_config}


def run_muloc(config, paths):
    """Run MuLoC from AccuCalc outputs produced by the pipeline."""
    results = []

    for phenotype in config["phenotypes"]:
        phenotype_name = phenotype["name"]
        print(f"Running MuLoC for phenotype: {phenotype_name}")

        muloc_config = build_muloc_config_for_phenotype(config, paths, phenotype)
        output_dir = paths["muloc_dir"] / phenotype_name

        selected_positions = run_muloc_from_config(
            muloc_config,
            output_dir=output_dir,
        )

        results.append({
            "phenotype": phenotype_name,
            "output_dir": output_dir,
            "selected_positions": selected_positions,
        })

    return results
