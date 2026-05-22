"""Pipeline step: run AccuCalc and collect accuracy outputs."""

from pathlib import Path
import os

from muloc.selection import phenotype_applies_to_region


ROUND_COLUMNS = {
    "p-value": 8,
    "-log10pval": 2,
    "Avr_acc(%)": 2,
    "Acc_WT(%)": 2,
    "Acc_MUT(%)": 2,
    "Avr_acc_pes(%)": 2,
    "Acc_pes_WT(%)": 2,
    "Acc_pes_MUT(%)": 2,
    "Comb_acc(%)": 2,
    "Comb_acc_pes(%)": 2,
    "Missing_gen(%)": 2,
    "Missing_gen_for_WT(%)": 2,
    "Missing_gen_for_MUT_(%)": 2,
    "Missing_phen(%)": 2,
}


def parse_distance_point(raw_value):
    """Parse AccuCalc distance anchor."""
    if raw_value == "max_pval":
        return raw_value

    parts = [part.strip() for part in str(raw_value).split(",")]
    if len(parts) != 2:
        raise ValueError('accucalc.distance_point must be "max_pval" or "chrom,pos".')

    return [int(parts[0]), int(parts[1])]


def bool_to_on_off(value):
    """Convert YAML true/false to AccuCalc on/off strings."""
    if value:
        return "on"
    return "off"


def accucalc_value_list(value):
    """Create WT/MUT value strings in the format AccuCalc expects."""
    values = {str(value)}

    if isinstance(value, (int, float)) and not isinstance(value, bool):
        values.add(str(float(value)))

    return sorted(values)


def round_accuracy_table(accuracy):
    """Round columns that are present in the AccuCalc output."""
    columns_to_round = {}

    for column, digits in ROUND_COLUMNS.items():
        if column in accuracy.columns:
            columns_to_round[column] = digits

    if columns_to_round:
        accuracy = accuracy.round(columns_to_round)

    return accuracy


def find_gapit_gwas_file(gapit_dir, model):
    """Find the GAPIT GWAS result CSV for one model output folder."""
    gapit_dir = Path(gapit_dir)
    pattern = f"GAPIT.Association.GWAS_Results.{model}.*.csv"
    matches = sorted(gapit_dir.glob(pattern))

    if len(matches) == 0:
        raise FileNotFoundError(f"No GAPIT GWAS result file found in {gapit_dir} using pattern {pattern}")

    if len(matches) > 1:
        match_text = ", ".join(str(match) for match in matches)
        raise ValueError(f"More than one GAPIT GWAS result file found in {gapit_dir}: {match_text}")

    return matches[0]


def run_accucalc(config, paths, dry_run=False):
    """Run AccuCalc for every region, phenotype, and GAPIT model."""
    accucalc_config = config["accucalc"]

    if accucalc_config.get("enabled") is False:
        return []

    cal = accucalc_config.get("cal", "A")
    flip = bool_to_on_off(accucalc_config.get("flip", False))
    min_accuracy = accucalc_config.get("min_accuracy", 80)
    plot = accucalc_config.get("plot", False)
    distance_point = accucalc_config.get("distance_point", "max_pval")

    jobs = []

    for region_name in config["input"]["vcf"]:
        hapmap_file = paths["regions"][region_name]["hapmap_file"]

        for phenotype in config["phenotypes"]:
            if not phenotype_applies_to_region(phenotype, region_name):
                continue

            phenotype_name = phenotype["name"]
            phenotype_file = Path(phenotype["file"]).expanduser()

            for model in config["gapit"]["models"]:
                gapit_dir = paths["regions"][region_name]["gapit_dir"] / phenotype_name / model
                output_dir = paths["regions"][region_name]["accucalc_dir"] / phenotype_name / model
                output_dir.mkdir(parents=True, exist_ok=True)

                gwas_file = find_gapit_gwas_file(gapit_dir, model)

                job = {
                    "region": region_name,
                    "phenotype": phenotype_name,
                    "model": model,
                    "hapmap_file": hapmap_file,
                    "phenotype_file": phenotype_file,
                    "gwas_file": gwas_file,
                    "output_dir": output_dir,
                }
                jobs.append(job)

                if dry_run:
                    continue

                run_accucalc_job(
                    hapmap_file,
                    phenotype_file,
                    gwas_file,
                    output_dir,
                    phenotype["wild_type_value"],
                    phenotype["mutant_value"],
                    cal,
                    flip,
                    min_accuracy,
                    plot,
                    distance_point,
                )

    return jobs


def run_accucalc_job(
    hapmap_file,
    phenotype_file,
    gwas_file,
    output_dir,
    wild_type_value,
    mutant_value,
    cal,
    flip,
    min_accuracy,
    plot,
    distance_point,
):
    """Run AccuCalc for one current region/phenotype/model from the main loop."""
    from muloc.external.accucalc import AccuCalc_package_1124 as acc

    hapmap_file = Path(hapmap_file).expanduser()
    phenotype_file = Path(phenotype_file).expanduser()
    gwas_file = Path(gwas_file).expanduser()
    output_dir = Path(output_dir).expanduser()
    output_dir.mkdir(parents=True, exist_ok=True)

    if not hapmap_file.is_file():
        raise FileNotFoundError(f"HapMap file not found: {hapmap_file}")

    if not phenotype_file.is_file():
        raise FileNotFoundError(f"Phenotype file not found: {phenotype_file}")

    if not gwas_file.is_file():
        raise FileNotFoundError(f"GAPIT GWAS results file not found: {gwas_file}")

    print(f"HapMap: {hapmap_file}")
    print(f"Phenotype: {phenotype_file}")
    print(f"GWAS results: {gwas_file}")
    print(f"Output directory: {output_dir}")

    with hapmap_file.open("rt", encoding="utf-8") as genotype_handle:
        genotype = acc.imp_hmp_tab(genotype_handle)

    wild_type_values = accucalc_value_list(wild_type_value)
    mutant_values = accucalc_value_list(mutant_value)

    with phenotype_file.open("rt", encoding="utf-8") as phenotype_handle:
        phenotype = acc.imp_phen_tab(
            phenotype_handle,
            wild_type_values,
            mutant_values,
            Head=True,
            sep="\t",
        )

    genotype_names = list(genotype.columns.values)[9:]
    phenotype = phenotype.reindex(columns=genotype_names, fill_value=-2).copy()

    accuracy = acc.acc_cal(genotype, phenotype, cal=cal, flip=flip)
    if accuracy is None:
        raise RuntimeError("AccuCalc did not return an accuracy table.")

    with gwas_file.open("rt", encoding="utf-8") as pvalue_handle:
        accuracy = acc.add_pval(
            accuracy,
            pvalue_handle,
            file_sep=",",
            pval_pos=3,
            chrom_pos=1,
            pos_pos=2,
        )

    accuracy = round_accuracy_table(accuracy)
    accuracy = acc.add_distance(accuracy, point=parse_distance_point(distance_point))

    full_output = output_dir / "Acc_results_all.csv"
    detailed_output = output_dir / "Accu_calc_results.csv"
    filtered_output = output_dir / f"Acc_Sresults_ACC{int(min_accuracy)}.csv"

    accuracy.to_csv(detailed_output, index=False)
    accuracy.to_csv(full_output, index=False)

    filtered = accuracy[accuracy["Avr_acc(%)"] >= min_accuracy].copy()
    if "-log10pval" in filtered.columns:
        filtered = filtered.sort_values(by=["-log10pval", "Avr_acc(%)"], ascending=False)
    else:
        filtered = filtered.sort_values(by=["Avr_acc(%)"], ascending=False)
    filtered.to_csv(filtered_output, index=False)

    if plot:
        old_dir = Path.cwd()
        try:
            os.chdir(output_dir)
            acc.plot_accuracy(accuracy)
        finally:
            os.chdir(old_dir)

    print(f"Wrote: {detailed_output}")
    print(f"Wrote: {full_output}")
    print(f"Wrote: {filtered_output}")
