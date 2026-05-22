"""Pipeline step: run GAPIT GLAS analyses."""

from pathlib import Path
import subprocess

from muloc.selection import phenotype_applies_to_region


def get_default_wrapper_script():
    """Return the bundled GAPIT R wrapper path."""
    return Path(__file__).parents[1] / "wrappers" / "gapit_runner.R"


def build_gapit_command(
    rscript,
    wrapper_script,
    hapmap_file,
    phenotype_file,
    output_dir,
    model,
    pca_total=None,
    snp_maf=None,
):
    """Build the command that runs one GAPIT job."""
    command = [
        str(rscript),
        str(wrapper_script),
        "--hapmap", str(hapmap_file),
        "--phenotype", str(phenotype_file),
        "--output", str(output_dir),
        "--model", str(model),
    ]

    if pca_total is not None:
        command.extend(["--pca-total", str(pca_total)])

    if snp_maf is not None:
        command.extend(["--snp-maf", str(snp_maf)])

    return command


def run_gapit(config, paths, dry_run=False):
    """Run GAPIT for every region, phenotype, and model in the config."""
    gapit_config = config["gapit"]
    models = gapit_config["models"]
    pca_total = gapit_config.get("pca_total")
    snp_maf = gapit_config.get("snp_maf")
    rscript = gapit_config.get("rscript", "Rscript")
    wrapper_script = gapit_config.get("wrapper_script", get_default_wrapper_script())

    commands = []

    for region_name in config["input"]["vcf"]:
        hapmap_file = paths["regions"][region_name]["hapmap_file"]

        for phenotype in config["phenotypes"]:
            if not phenotype_applies_to_region(phenotype, region_name):
                continue

            phenotype_name = phenotype["name"]
            phenotype_file = phenotype["file"]

            for model in models:
                output_dir = paths["regions"][region_name]["gapit_dir"] / phenotype_name / model
                output_dir.mkdir(parents=True, exist_ok=True)

                command = build_gapit_command(
                    rscript,
                    wrapper_script,
                    hapmap_file,
                    phenotype_file,
                    output_dir,
                    model,
                    pca_total,
                    snp_maf,
                )
                commands.append(command)

                if not dry_run:
                    subprocess.run(command, check=True)

    return commands
