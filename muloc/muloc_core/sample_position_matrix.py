"""Build sample-by-position tables for MuLoC."""

import pandas as pd


def get_phenotype_column(phenotype):
    """Find the single phenotype column in a Taxa + phenotype table."""
    phenotype_columns = [
        column for column in phenotype.columns
        if column != "Taxa"
    ]

    if len(phenotype_columns) != 1:
        raise ValueError("Phenotype file must contain Taxa and exactly one phenotype column.")

    return phenotype_columns[0]


def build_samples_genotype_phenotype_table(hapmap_candidates, candidates, phenotype):
    """Build one row per sample and candidate genomic position."""
    phenotype_column = get_phenotype_column(phenotype)

    metadata_columns = [
        "rs",
        "alleles",
        "chrom",
        "pos",
        "strand",
        "assembly",
        "center",
        "protLSID",
        "assayLSID",
        "panelLSID",
        "QCcode",
    ]

    sample_columns = [
        column for column in hapmap_candidates.columns
        if column not in metadata_columns
    ]

    samples_genotype_phenotype_table = hapmap_candidates.melt(
        id_vars=metadata_columns,
        value_vars=sample_columns,
        var_name="sample_id",
        value_name="genotype",
    )

    columns_to_keep = ["rs", "alleles", "chrom", "pos", "sample_id", "genotype"]
    samples_genotype_phenotype_table = samples_genotype_phenotype_table[columns_to_keep].copy()

    samples_genotype_phenotype_table = samples_genotype_phenotype_table.merge(
        phenotype,
        left_on="sample_id",
        right_on="Taxa",
        how="inner",
    )

    candidates = candidates.copy()

    samples_genotype_phenotype_table["chrom"] = samples_genotype_phenotype_table["chrom"].astype(int)
    samples_genotype_phenotype_table["pos"] = samples_genotype_phenotype_table["pos"].astype(int)
    candidates["#CHROM"] = candidates["#CHROM"].astype(int)
    candidates["POS"] = candidates["POS"].astype(int)

    samples_genotype_phenotype_table = samples_genotype_phenotype_table.merge(
        candidates,
        left_on=["chrom", "pos"],
        right_on=["#CHROM", "POS"],
        how="left",
    )

    samples_genotype_phenotype_table["has_class1_allele"] = (
        samples_genotype_phenotype_table["genotype"]
        == samples_genotype_phenotype_table["phen_class_1_allele"]
    )

    columns_to_keep = [
        "rs",
        "alleles",
        "chrom",
        "pos",
        "sample_id",
        "genotype",
        phenotype_column,
        "REF",
        "ALT",
        "phen_class_0_allele",
        "phen_class_1_allele",
        "Avr_acc(%)",
        "Acc_WT(%)",
        "Acc_MUT(%)",
        "-log10pval",
        "has_class1_allele",
    ]

    samples_genotype_phenotype_table = samples_genotype_phenotype_table[columns_to_keep].copy()

    return samples_genotype_phenotype_table


def add_position_key(sample_position_table):
    """Create stable position IDs from chromosome and position."""
    sample_position_table = sample_position_table.copy()

    sample_position_table["position_key"] = (
        "Chr"
        + sample_position_table["chrom"].astype(int).astype(str).str.zfill(2)
        + "_"
        + sample_position_table["pos"].astype(int).astype(str)
    )

    return sample_position_table


def build_class1_matrix(sample_position_table):
    """Build matrix showing whether each sample has the class1-associated allele."""
    sample_position_table = add_position_key(sample_position_table)

    class1_matrix = sample_position_table.pivot_table(
        index="sample_id",
        columns="position_key",
        values="has_class1_allele",
        aggfunc="first",
    )

    return class1_matrix


def build_class1_matrix_directly(hapmap_candidates, position_info):
    """Build class1 allele matrix directly from HapMap rows without melting."""
    metadata_columns = [
        "rs",
        "alleles",
        "chrom",
        "pos",
        "strand",
        "assembly",
        "center",
        "protLSID",
        "assayLSID",
        "panelLSID",
        "QCcode",
    ]

    sample_columns = [
        column for column in hapmap_candidates.columns
        if column not in metadata_columns
    ]

    hapmap_candidates = hapmap_candidates.copy()
    position_info = position_info.copy()

    hapmap_candidates["chrom"] = hapmap_candidates["chrom"].astype(int)
    hapmap_candidates["pos"] = hapmap_candidates["pos"].astype(int)
    position_info["#CHROM"] = position_info["#CHROM"].astype(int)
    position_info["POS"] = position_info["POS"].astype(int)

    position_lookup = position_info[
        ["position_key", "#CHROM", "POS", "phen_class_1_allele"]
    ].drop_duplicates()

    hapmap_with_position_info = hapmap_candidates.merge(
        position_lookup,
        left_on=["chrom", "pos"],
        right_on=["#CHROM", "POS"],
        how="inner",
    )

    genotype_values = hapmap_with_position_info[sample_columns]
    class1_alleles = hapmap_with_position_info["phen_class_1_allele"]

    position_by_sample_matrix = genotype_values.eq(class1_alleles, axis=0)
    position_by_sample_matrix.index = hapmap_with_position_info["position_key"]

    class1_matrix = position_by_sample_matrix.transpose()
    class1_matrix.index.name = "sample_id"
    class1_matrix.columns.name = "position_key"

    return class1_matrix
