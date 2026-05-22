"""Scoring functions for single loci and locus combinations."""


import pandas as pd

from muloc.muloc_core.samples_status import CORRECT_CLASS0, UNRESOLVED_CLASS1


def prepare_fixed_scoring_context(samples_status_table):
    """Prepare phenotype-based masks and counts that do not change during MuLoC."""
    class0_samples = samples_status_table["phenotype"] == 0
    class1_samples = samples_status_table["phenotype"] == 1

    return {
        "class0_samples": class0_samples,
        "class1_samples": class1_samples,
        "total_class0_count": class0_samples.sum(),
        "total_class1_count": class1_samples.sum(),
    }


def prepare_step_scoring_context(samples_status_table):
    """Prepare status-based masks and counts for one greedy step."""
    unresolved_class1_samples = samples_status_table["status"] == UNRESOLVED_CLASS1
    correct_class0_samples = samples_status_table["status"] == CORRECT_CLASS0

    return {
        "unresolved_class1_samples": unresolved_class1_samples,
        "correct_class0_samples": correct_class0_samples,
        "unresolved_class1_count": unresolved_class1_samples.sum(),
        "correct_class0_count": correct_class0_samples.sum(),
    }


def score_candidate_position(class1_matrix, position_key, fixed_context, step_context, misclassification_penalty):
    # first we look at all the samples, whether they have the class1 phenotype associated allele or not
    has_class1_allele = class1_matrix[position_key]

    unresolved_class1_samples = step_context["unresolved_class1_samples"]
    correct_class0_samples = step_context["correct_class0_samples"]
    class0_samples = fixed_context["class0_samples"]

    # now we look how many  mutant class 1 unresolved samples would this position explain and how many wild-type class0 samples would this position spoil
    # position spoils a wt sample if sample has mut (class1) associated allele at this position, but sample is wt (class0 phenotype)
    # if many samples are spoiled the position is likely not corresponding with the phenotype
    new_class1_resolved = (unresolved_class1_samples & has_class1_allele).sum()
    new_class0_spoiled = (correct_class0_samples & has_class1_allele).sum()
    total_class0_spoiled = (class0_samples & has_class1_allele).sum()

    unresolved_class1_count = step_context["unresolved_class1_count"]
    correct_class0_count = step_context["correct_class0_count"]
    total_class1_count = fixed_context["total_class1_count"]
    total_class0_count = fixed_context["total_class0_count"]

    if total_class1_count == 0:
        class1_resolved_fraction_of_total = 0
    else:
        class1_resolved_fraction_of_total = new_class1_resolved / total_class1_count

    if total_class0_count == 0:
        class0_spoiled_fraction_of_total = 0
    else:
        class0_spoiled_fraction_of_total = new_class0_spoiled / total_class0_count

    net_gain = class1_resolved_fraction_of_total - misclassification_penalty * class0_spoiled_fraction_of_total

    return {
        "position_key": position_key,
        "new_class1_resolved": new_class1_resolved,
        "new_class0_spoiled": new_class0_spoiled,
        "total_class0_spoiled": total_class0_spoiled,
        "unresolved_class1_count": unresolved_class1_count,
        "correct_class0_count": correct_class0_count,
        "total_class1_count": total_class1_count,
        "total_class0_count": total_class0_count,
        "class1_resolved_fraction_of_total": class1_resolved_fraction_of_total,
        "class0_spoiled_fraction_of_total": class0_spoiled_fraction_of_total,
        "net_gain": net_gain,
    }


def score_all_positions(
    class1_matrix,
    fixed_context,
    step_context,
    misclassification_penalty,
    selected_positions=None,
):
    if selected_positions is None:
        selected_positions = []

    # prepare a list of dictionaries
    scores = []

    # we only count score for remaining positions, not those that are aleready selected
    for position_key in class1_matrix.columns:
        if position_key in selected_positions:
            continue

        score = score_candidate_position(
            class1_matrix,
            position_key,
            fixed_context,
            step_context,
            misclassification_penalty,
        )

        scores.append(score)

    # list of dictionaries becomes a dataframe  every row is a position and columns are position_key, new_class1_resolved, total_class0_spoiled, net_gain
    scores_table = pd.DataFrame(scores)

    if len(scores_table) == 0:
        return scores_table

    scores_table = scores_table.sort_values(
        by="net_gain",
        ascending=False,
    )

    return scores_table

def select_best_position(scores_table):
    if len(scores_table) == 0:
        return None

    best_position = scores_table.iloc[0]

    return best_position
