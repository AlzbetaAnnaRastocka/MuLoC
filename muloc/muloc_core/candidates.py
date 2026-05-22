


def filter_candidates(candidates, min_avr_accuracy):
    
    filtered = candidates[candidates["Avr_acc(%)"] >= min_avr_accuracy].copy()

    return filtered


def add_associated_alleles(candidates):
    candidates = candidates.copy()

    candidates["phen_class_0_allele"] = None
    candidates["phen_class_1_allele"] = None

    ref_is_wt = candidates["Ref_phen_for_Acc"] == "WT"
    ref_is_mut = candidates["Ref_phen_for_Acc"] == "MUT"

    # phen_class_0_allele represents the allele that is more common in samples with phenotype class 0
    # phen_class_1_allele represents the allele that is more common in samples with phenotype class 1
    candidates.loc[ref_is_wt, "phen_class_0_allele"] = candidates.loc[ref_is_wt, "REF"]
    candidates.loc[ref_is_wt, "phen_class_1_allele"] = candidates.loc[ref_is_wt, "ALT"]

    candidates.loc[ref_is_mut, "phen_class_0_allele"] = candidates.loc[ref_is_mut, "ALT"]
    candidates.loc[ref_is_mut, "phen_class_1_allele"] = candidates.loc[ref_is_mut, "REF"]

    return candidates

def prepare_candidate_markers(candidates):
    columns = [
        "#CHROM",
        "POS",
        "ID",
        "REF",
        "ALT",
        "phen_class_0_allele",
        "phen_class_1_allele",
        "Avr_acc(%)",
        "Acc_WT(%)",
        "Acc_MUT(%)",
        "-log10pval",
    ]

    candidate_positions = candidates[columns].copy()
    return candidate_positions


def build_position_info_table(candidates):
    """Create one position information row per candidate genomic position."""
    candidates = candidates.copy()

    candidates["position_key"] = (
        "Chr"
        + candidates["#CHROM"].astype(int).astype(str).str.zfill(2)
        + "_"
        + candidates["POS"].astype(int).astype(str)
    )

    columns = [
        "position_key",
        "#CHROM",
        "POS",
        "ID",
        "REF",
        "ALT",
        "phen_class_0_allele",
        "phen_class_1_allele",
        "Avr_acc(%)",
        "Acc_WT(%)",
        "Acc_MUT(%)",
        "-log10pval",
    ]

    position_info = candidates[columns].drop_duplicates().copy()

    return position_info
    
