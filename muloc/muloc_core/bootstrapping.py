"""Stratified full-size bootstrap: accessions are drawn with replacement."""

from numbers import Integral, Real
from time import perf_counter

import numpy as np
import pandas as pd

from muloc.muloc_core.greedy import run_greedy_muloc
from muloc.muloc_core.search import run_search
from muloc.muloc_core.subsampling import validate_sampling_inputs, validate_position_info


def bootstrap_accessions(class_1_matrix, initial_samples_status, seed=42):
    """Return aligned genotype/status tables with one unique row per draw.

    Draw the original number of accessions within each phenotype class. The
    source_accession column records repeats; unique draw IDs ensure every repeat
    contributes independently to greedy counts without pandas index expansion.
    """
    validate_sampling_inputs(class_1_matrix, initial_samples_status, 1.0)
    rng = np.random.default_rng(seed)
    status = initial_samples_status.loc[class_1_matrix.index]
    return _draw_bootstrap_accessions(class_1_matrix, status, rng)


def _draw_bootstrap_accessions(class_1_matrix, status, rng):
    """Draw from already validated, aligned inputs; internal run-loop helper."""
    draws = []
    for label in (0, 1):
        ids = status.index[status["phenotype"] == label].to_numpy()
        draws.extend(rng.choice(ids, size=len(ids), replace=True).tolist())
    # List-based row selection creates the drawn tables; no extra full copy.
    matrix = class_1_matrix.loc[draws]
    sampled_status = status.loc[draws]
    sampled_status["source_accession"] = draws
    draw_ids = pd.RangeIndex(len(draws), name="bootstrap_draw")
    matrix.index = draw_ids
    sampled_status.index = draw_ids
    return matrix, sampled_status


def run_bootstrapping(
    class_1_matrix,
    initial_samples_status,
    position_info,
    replicates=100,
    seed=42,
    max_loci=4,
    misclassification_penalty=1,
    min_new_class1_resolved=1,
    search_method="beam",
    beam_width=10,
):
    """
        Run stratified full-size bootstrap replicates with replacement.

        Return one dictionary per replicate containing its number, selected
        positions, and final sample statuses. Candidates remain fixed.
    """
    if isinstance(replicates, bool) or not isinstance(replicates, Integral) or replicates <= 0:
        raise ValueError("replicates must be a positive integer.")
    validate_sampling_inputs(class_1_matrix, initial_samples_status, 1.0)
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
    aligned_status = initial_samples_status.loc[class_1_matrix.index]

    for replicate in range(replicates):
        print(f"Bootstrap replicate {replicate + 1}/{replicates}", flush=True)
        started = perf_counter()
        subset, subset_status = _draw_bootstrap_accessions(
            class_1_matrix, aligned_status, rng,
        )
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
