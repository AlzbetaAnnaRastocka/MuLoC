import pandas as pd
import numpy as np
from numbers import Integral, Real
from time import perf_counter

from muloc.muloc_core.greedy import run_greedy_muloc
from muloc.muloc_core.search import run_search


def validate_sampling_inputs(class_1_matrix, initial_samples_status, fraction):
    """Reject invalid inputs and fractions that leave a phenotype class empty."""
    if isinstance(fraction, bool) or not isinstance(fraction, Real) or not 0 < fraction <= 1:
        raise ValueError("fraction must be a number greater than 0 and at most 1.")
    if not isinstance(class_1_matrix, pd.DataFrame) or class_1_matrix.empty:
        raise ValueError("class_1_matrix must be a nonempty DataFrame.")
    if not isinstance(initial_samples_status, pd.DataFrame):
        raise ValueError("initial_samples_status must be a DataFrame.")
    for table in (class_1_matrix, initial_samples_status):
        if not table.index.is_unique or table.index.isna().any():
            raise ValueError("Accession IDs must be unique and nonmissing.")
        if not table.columns.is_unique:
            raise ValueError("Table column names must be unique.")
    if (len(class_1_matrix) != len(initial_samples_status)
            or not class_1_matrix.index.isin(initial_samples_status.index).all()):
        raise ValueError("Matrix and status table must contain the same accession IDs.")
    required = {"phenotype", "status", "status_name"}
    if not required.issubset(initial_samples_status.columns):
        raise ValueError("Initial statuses require phenotype, status, and status_name columns.")
    phenotype = initial_samples_status["phenotype"]
    if not phenotype.isin([0, 1]).all():
        raise ValueError("Phenotype labels must be only 0 and 1, without missing values.")
    for label, code, name in ((0, 0, "correct_class0"), (1, 2, "unresolved_class1")):
        rows = initial_samples_status.loc[phenotype == label]
        if rows.empty:
            raise ValueError("Both phenotype classes must be present.")
        # pandas sample(frac=...) rounds the requested number of rows.
        if round(len(rows) * fraction) == 0:
            raise ValueError(f"fraction would sample zero accessions from phenotype class {label}.")
        if not rows["status"].eq(code).all() or not rows["status_name"].eq(name).all():
            raise ValueError("Sample statuses must be initial, before any loci were selected.")
    if (class_1_matrix.isna().any().any()
            or not all(pd.api.types.is_bool_dtype(dtype) for dtype in class_1_matrix.dtypes)):
        raise ValueError("class_1_matrix must contain Boolean values without missing calls.")


def validate_position_info(position_info):
    """Require one annotation row per marker so merges cannot duplicate results."""
    if not isinstance(position_info, pd.DataFrame) or "position_key" not in position_info:
        raise ValueError("position_info must contain a position_key column.")
    keys = position_info["position_key"]
    if keys.isna().any() or not keys.is_unique:
        raise ValueError("position_info position keys must be unique and nonmissing.")


def sample_accessions(class_1_matrix, initial_samples_status, fraction = 0.5, seed = 42):
    """
        samples the accessions for subsampling
        from the input class_1_matrix a fraction of the accessions are sampled
        WITHOUT the replacement
    """
    validate_sampling_inputs(class_1_matrix, initial_samples_status, fraction)
    rng = np.random.default_rng(seed)
    return _draw_subsample(class_1_matrix, initial_samples_status, fraction, rng)


def _draw_subsample(class_1_matrix, initial_samples_status, fraction, rng):
    """Choose IDs first, then copy only the selected genotype rows."""
    draws = []
    for label in (0, 1):
        ids = initial_samples_status.index[initial_samples_status["phenotype"] == label]
        draws.extend(ids.to_series().sample(
            frac=fraction, replace=False, random_state=rng,
        ).tolist())
    return class_1_matrix.loc[draws]


def summarize_selection_frequency(results, position_info):
    """
        Summarizes the frequency of selection of each position across all replicates.
        Returns a DataFrame with the position keys and their corresponding selection frequencies.
    """
    if not results:
        raise ValueError("results must contain at least one replicate.")
    validate_position_info(position_info)
    selection_counts = dict.fromkeys(
        position_info["position_key"].unique(),
        0,
    )

    for result in results:
        selected = result["selected_positions"]

        if selected.empty:
            continue

        for position in selected["position_key"].unique():
            if position not in selection_counts:
                raise ValueError(f"Selected position is missing from position_info: {position}")
            selection_counts[position] += 1

    # Create a DataFrame to summarize the selection frequencies
    summary_df = pd.DataFrame(list(selection_counts.items()), columns=["position_key", "selection_count"])
    summary_df["selection_frequency"] = summary_df["selection_count"] / len(results)

    # Merge with position_info to include additional information if needed
    summary_df = summary_df.merge(position_info, on="position_key", how="left")

    print("\nSelection Frequency Summary:")
    print(summary_df)

    return summary_df

def run_subsampling(
    class_1_matrix,
    initial_samples_status,
    position_info,
    replicates=100,
    fraction=0.5,
    seed=42,
    max_loci=4,
    misclassification_penalty=1,
    min_new_class1_resolved=1,
    search_method="beam",
    beam_width=10,
):
    """
        Run the selected MuLoC search on reproducible accession subsets without replacement.

        Return one dictionary per replicate containing its number, selected
        positions, and final sample statuses. Candidates remain fixed.
    """
    if isinstance(replicates, bool) or not isinstance(replicates, Integral) or replicates <= 0:
        raise ValueError("replicates must be a positive integer.")
    validate_sampling_inputs(class_1_matrix, initial_samples_status, fraction)
    validate_position_info(position_info)
    if not class_1_matrix.columns.isin(position_info["position_key"]).all():
        raise ValueError("Every matrix position must have a position_info annotation.")
    for name, value in (("max_loci", max_loci), ("min_new_class1_resolved", min_new_class1_resolved)):
        if isinstance(value, bool) or not isinstance(value, Integral) or value <= 0:
            raise ValueError(f"{name} must be a positive integer.")
    if (isinstance(misclassification_penalty, bool)
            or not isinstance(misclassification_penalty, Real)
            or not np.isfinite(misclassification_penalty) or misclassification_penalty < 0):
        raise ValueError("misclassification_penalty must be a finite nonnegative number.")
    rng = np.random.default_rng(seed)
    results = []
    total_replicate_seconds = 0.0

    for replicate in range(replicates):
        print(f"Subsampling replicate {replicate + 1}/{replicates}", flush=True)
        started = perf_counter()
        subset = _draw_subsample(
            class_1_matrix,
            initial_samples_status,
            fraction=fraction,
            rng=rng, # Reuse the generator so each iteration advances its state.
        )
        subset_status = initial_samples_status.loc[subset.index].copy()
        selected_positions, final_status = run_search(
            class1_matrix=subset,
            samples_status_table=subset_status,
            position_info=position_info,
            max_loci=max_loci,
            misclassification_penalty=misclassification_penalty,
            min_new_class1_resolved=min_new_class1_resolved,
            search_method=search_method, beam_width=beam_width,
        )
        results.append({
            "replicate": replicate + 1,
            "selected_positions": selected_positions,
            "final_status": final_status,
        })
        elapsed = perf_counter() - started
        total_replicate_seconds += elapsed
        average = total_replicate_seconds / (replicate + 1)
        print(
            f"Completed replicate {replicate + 1} in {elapsed:.1f} seconds. "
            f"Average: {average:.1f} seconds/replicate. "
            f"Estimated remaining: {average * (replicates - replicate - 1) / 60:.1f} minutes. "
            f"Estimated time for 100 replicates: {average * 100 / 60:.1f} minutes "
            "(sampling and selection only).",
            flush=True,
        )
    return results
