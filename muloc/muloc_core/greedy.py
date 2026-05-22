"""Greedy MuLoC position selection."""

import pandas as pd

from muloc.muloc_core.samples_status import summarize_samples_status, update_samples_status
from muloc.muloc_core.scoring import (
    prepare_fixed_scoring_context,
    prepare_step_scoring_context,
    score_all_positions,
    select_best_position,
)


def run_greedy_muloc(
    class1_matrix,
    samples_status_table,
    position_info,
    max_loci=4,
    misclassification_penalty=1,
    min_new_class1_resolved=1,
):
    """Select a combination of positions using greedy MuLoC scoring."""
    selected_positions = []
    selected_steps = []
    current_status = samples_status_table.copy()
    fixed_context = prepare_fixed_scoring_context(current_status)

    for step in range(1, max_loci + 1):
        step_context = prepare_step_scoring_context(current_status)
        scores_table = score_all_positions(
            class1_matrix,
            fixed_context,
            step_context,
            misclassification_penalty=misclassification_penalty,
            selected_positions=selected_positions,
        )

        best_position = select_best_position(scores_table)

        if best_position is None:
            break

        if best_position["net_gain"] <= 0:
            break

        if best_position["new_class1_resolved"] < min_new_class1_resolved:
            break

        position_key = best_position["position_key"]
        selected_positions.append(position_key)
        current_status = update_samples_status(current_status, class1_matrix, position_key)
        status_summary = summarize_samples_status(current_status)

        step_result = {
            "step": step,
            "position_key": position_key,
            "new_class1_resolved": best_position["new_class1_resolved"],
            "new_class0_spoiled": best_position["new_class0_spoiled"],
            "total_class0_spoiled": best_position["total_class0_spoiled"],
            "unresolved_class1_count": best_position["unresolved_class1_count"],
            "correct_class0_count": best_position["correct_class0_count"],
            "total_class1_count": best_position["total_class1_count"],
            "total_class0_count": best_position["total_class0_count"],
            "class1_resolved_fraction_of_total": round(best_position["class1_resolved_fraction_of_total"], 2),
            "class0_spoiled_fraction_of_total": round(best_position["class0_spoiled_fraction_of_total"], 2),
            "net_gain": round(best_position["net_gain"], 2),
            "correct_class0": status_summary["correct_class0"],
            "spoiled_class0": status_summary["spoiled_class0"],
            "unresolved_class1": status_summary["unresolved_class1"],
            "resolved_class1": status_summary["resolved_class1"],
        }

        selected_steps.append(step_result)

        if status_summary["unresolved_class1"] == 0:
            break

    selected_table = pd.DataFrame(selected_steps)

    if len(selected_table) > 0:
        selected_table = selected_table.merge(position_info, on="position_key", how="left")

    return selected_table, current_status
