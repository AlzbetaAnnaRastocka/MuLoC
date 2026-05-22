
CORRECT_CLASS0 = 0
SPOILED_CLASS0 = 1
UNRESOLVED_CLASS1 = 2
RESOLVED_CLASS1 = 3

STATUS_NAMES = {
    CORRECT_CLASS0: "correct_class0",
    SPOILED_CLASS0: "spoiled_class0",
    UNRESOLVED_CLASS1: "unresolved_class1",
    RESOLVED_CLASS1: "resolved_class1",
}


def initialize_samples_status(phen_df, class1_matrix):
    """ Initialize table that keeps record of every sample and its status.
        in the beggining: all WT phenotype samples are correct_class_0 
                          all MUT phenotype samples are considered yet unexplained,therefore status unresolved_class_1 """
    
    # detect the name of phenotype column
    phenotype_columns = [
        column for column in phen_df.columns
        if column != "Taxa"
    ]

    if len(phenotype_columns) != 1:
        raise ValueError("Phenotype file must contain Taxa and exactly one phenotype column.")

    # name of phenotype column
    phenotype_column = phenotype_columns[0]

    sample_status_table = phen_df[["Taxa", phenotype_column]].copy()
    sample_status_table = sample_status_table.rename(columns={"Taxa": "sample_id", phenotype_column: "phenotype"})

    # from original inputed phenotype file we want to only keep samples that are also present in hapmap
    sample_status_table = sample_status_table[
        sample_status_table["sample_id"].isin(class1_matrix.index)
    ].copy()

    sample_status_table["status"] = None
    sample_status_table.loc[sample_status_table["phenotype"] == 0,"status"] = CORRECT_CLASS0

    sample_status_table.loc[sample_status_table["phenotype"] == 1, "status"] = UNRESOLVED_CLASS1

    if sample_status_table["status"].isna().any():
        raise ValueError("Phenotype values must be only 0 and 1.")
    
    # sample_id will be the index of our sampples status table
    sample_status_table = sample_status_table.set_index("sample_id")
    # we reorder the samples status table, so the order is the same as order of rows in class1_matrix
    sample_status_table = sample_status_table.loc[class1_matrix.index]

    # add human readable status 
    sample_status_table["status_name"] = sample_status_table["status"].map(STATUS_NAMES)


    return sample_status_table


def update_samples_status(samples_status_table, class1_matrix, position_key):
    """Update sample statuses after selecting one position."""
    samples_status_table = samples_status_table.copy()
    has_class1_allele = class1_matrix[position_key]

    class1_to_resolve = (
        (samples_status_table["status"] == UNRESOLVED_CLASS1)
        & has_class1_allele
    )

    class0_to_spoil = (
        (samples_status_table["status"] == CORRECT_CLASS0)
        & has_class1_allele
    )

    samples_status_table.loc[class1_to_resolve, "status"] = RESOLVED_CLASS1
    samples_status_table.loc[class0_to_spoil, "status"] = SPOILED_CLASS0
    samples_status_table["status_name"] = samples_status_table["status"].map(STATUS_NAMES)

    return samples_status_table


def summarize_samples_status(samples_status_table):
    """Count samples in every current MuLoC status."""
    counts = samples_status_table["status_name"].value_counts().to_dict()

    return {
        "correct_class0": counts.get("correct_class0", 0),
        "spoiled_class0": counts.get("spoiled_class0", 0),
        "unresolved_class1": counts.get("unresolved_class1", 0),
        "resolved_class1": counts.get("resolved_class1", 0),
    }
