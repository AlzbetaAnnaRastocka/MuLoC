"""Checks for accession sampling and MuLoC selection stability summaries.

Run from the project root: python3 -m pytest tests/test_subsampling.py -q
"""

import numpy as np
import pandas as pd
import pytest

from muloc.muloc_core.samples_status import initialize_samples_status
from muloc.muloc_core.subsampling import (
    run_subsampling,
    sample_accessions,
    summarize_selection_frequency,
)


@pytest.fixture
def inputs():
    """Six controls and six cases; two markers explain complementary cases."""
    ids = [f"accession_{i}" for i in range(12)]
    matrix = pd.DataFrame(
        {
            "position_1": [False] * 6 + [True] * 3 + [False] * 3,
            "position_2": [False] * 9 + [True] * 3,
            "position_3": [False] * 12,
        },
        index=ids,
    )
    phenotype = pd.DataFrame({"Taxa": ids, "phenotype": [0] * 6 + [1] * 6})
    status = initialize_samples_status(phenotype, matrix)
    info = pd.DataFrame({"position_key": matrix.columns.tolist()})
    return matrix, status, info


def test_sampling_preserves_rows_and_samples_both_classes(inputs):
    matrix, status, _ = inputs
    subset = sample_accessions(matrix, status, fraction=0.5, seed=42)

    assert len(subset) == 6
    assert subset.index.is_unique
    assert set(subset.index).issubset(matrix.index)
    assert status.loc[subset.index, "phenotype"].value_counts().to_dict() == {0: 3, 1: 3}
    pd.testing.assert_frame_equal(subset, matrix.loc[subset.index])


def test_seed_reproduces_sequence_of_subsets(inputs):
    matrix, status, _ = inputs

    def draw_sequence():
        rng = np.random.default_rng(42)
        return [sample_accessions(matrix, status, seed=rng) for _ in range(5)]

    first = draw_sequence()
    second = draw_sequence()
    for left, right in zip(first, second):
        pd.testing.assert_frame_equal(left, right)
    # This fixture and seed produce multiple distinct subsets. Individual draws
    # are allowed to coincide; we do not require every pair to be different.
    assert len({tuple(subset.index) for subset in first}) > 1


def test_frequency_includes_never_selected_markers(inputs):
    _, _, info = inputs
    results = [{"selected_positions": pd.DataFrame({"position_key": ["position_1"]})}]
    summary = summarize_selection_frequency(results, info).set_index("position_key")

    assert set(summary.index) == set(info["position_key"])
    assert summary.index.is_unique
    assert summary.loc["position_1", "selection_count"] == 1
    assert summary.loc["position_2", "selection_count"] == 0
    assert summary.loc["position_2", "selection_frequency"] == 0


def test_empty_replicates_stay_in_denominator_and_duplicates_count_once(inputs):
    _, _, info = inputs
    results = [
        {"selected_positions": pd.DataFrame({"position_key": ["position_1", "position_1"]})},
        {"selected_positions": pd.DataFrame()},
        {"selected_positions": pd.DataFrame({"position_key": ["position_1"]})},
    ]
    summary = summarize_selection_frequency(results, info).set_index("position_key")

    assert summary.loc["position_1", "selection_count"] == 2
    assert summary.loc["position_1", "selection_frequency"] == pytest.approx(2 / 3)
    assert summary.loc["position_2", "selection_frequency"] == 0


def test_all_replicates_can_select_nothing(inputs):
    _, _, info = inputs
    results = [{"selected_positions": pd.DataFrame()} for _ in range(3)]
    summary = summarize_selection_frequency(results, info)

    assert len(summary) == len(info)
    assert (summary["selection_count"] == 0).all()
    assert (summary["selection_frequency"] == 0).all()


def test_repeated_muloc_returns_requested_replicates_and_preserves_inputs(inputs):
    matrix, status, info = inputs
    originals = [table.copy(deep=True) for table in inputs]
    results = run_subsampling(matrix, status, info, replicates=100, seed=42)

    assert len(results) == 100
    assert [result["replicate"] for result in results] == list(range(1, 101))
    for result in results:
        final = result["final_status"]
        assert final.index.is_unique
        assert len(final) == 6
        assert final["phenotype"].value_counts().to_dict() == {0: 3, 1: 3}
        pd.testing.assert_series_equal(final["phenotype"], status.loc[final.index, "phenotype"])
        selected = result["selected_positions"]
        assert set(selected["position_key"]).issubset(matrix.columns)
        assert selected["position_key"].is_unique
    for table, original in zip(inputs, originals):
        pd.testing.assert_frame_equal(table, original)


def test_repeated_muloc_is_reproducible(inputs):
    matrix, status, info = inputs
    first = run_subsampling(matrix, status, info, replicates=5, seed=42)
    second = run_subsampling(matrix, status, info, replicates=5, seed=42)

    for left, right in zip(first, second):
        assert left["replicate"] == right["replicate"]
        pd.testing.assert_frame_equal(left["selected_positions"], right["selected_positions"])
        pd.testing.assert_frame_equal(left["final_status"], right["final_status"])


def test_full_sample_recovers_complementary_markers(inputs):
    matrix, status, info = inputs
    result = run_subsampling(matrix, status, info, replicates=1, fraction=1)[0]

    assert set(result["selected_positions"]["position_key"]) == {"position_1", "position_2"}
    final = result["final_status"]
    assert (final.loc[final["phenotype"] == 1, "status_name"] == "resolved_class1").all()
    assert (final.loc[final["phenotype"] == 0, "status_name"] == "correct_class0").all()


@pytest.mark.parametrize("replicates", [0, -1, 2.5, True, "100"])
def test_invalid_replicate_counts(inputs, replicates):
    with pytest.raises(ValueError, match="replicates"):
        run_subsampling(*inputs, replicates=replicates)


@pytest.mark.parametrize("fraction", [0, -0.5, 1.1, True, "0.5", np.nan, np.inf])
def test_invalid_fractions(inputs, fraction):
    matrix, status, _ = inputs
    with pytest.raises(ValueError, match="fraction"):
        sample_accessions(matrix, status, fraction=fraction)


def test_fraction_cannot_round_class_size_to_zero(inputs):
    matrix, status, _ = inputs
    with pytest.raises(ValueError, match="zero accessions"):
        sample_accessions(matrix, status, fraction=0.01)


@pytest.mark.parametrize("problem", [
    "duplicate_matrix_ids", "duplicate_status_ids", "mismatched_ids",
    "invalid_phenotype", "missing_phenotype", "single_class", "final_status",
    "missing_status_column", "missing_genotype", "empty_matrix",
])
def test_invalid_sampling_tables(inputs, problem):
    matrix, status, _ = [table.copy(deep=True) for table in inputs]
    if problem == "duplicate_matrix_ids":
        matrix.index = [matrix.index[0]] * len(matrix)
    elif problem == "duplicate_status_ids":
        status.index = [status.index[0]] * len(status)
    elif problem == "mismatched_ids":
        status = status.rename(index={status.index[0]: "other_accession"})
    elif problem == "invalid_phenotype":
        status.loc[status.index[0], "phenotype"] = 2
    elif problem == "missing_phenotype":
        status.loc[status.index[0], "phenotype"] = np.nan
    elif problem == "single_class":
        matrix, status = matrix.iloc[:6], status.iloc[:6]
    elif problem == "final_status":
        status.loc[status.index[-1], ["status", "status_name"]] = [3, "resolved_class1"]
    elif problem == "missing_status_column":
        status = status.drop(columns="status")
    elif problem == "missing_genotype":
        matrix["position_1"] = matrix["position_1"].astype("boolean")
        matrix.loc[matrix.index[0], "position_1"] = pd.NA
    elif problem == "empty_matrix":
        matrix = matrix.iloc[:0]
    with pytest.raises(ValueError):
        sample_accessions(matrix, status)


@pytest.mark.parametrize("problem", ["missing_column", "duplicate_keys", "missing_key", "unannotated_marker"])
def test_invalid_position_annotations(inputs, problem):
    matrix, status, info = [table.copy(deep=True) for table in inputs]
    if problem == "missing_column":
        info = info.rename(columns={"position_key": "wrong_column"})
    elif problem == "duplicate_keys":
        info = pd.concat([info, info.iloc[:1]], ignore_index=True)
    elif problem == "missing_key":
        info.loc[0, "position_key"] = None
    else:
        info = info.iloc[:1]
    with pytest.raises(ValueError):
        run_subsampling(matrix, status, info, replicates=1)


def test_status_rows_can_be_reordered(inputs):
    matrix, status, _ = inputs
    subset = sample_accessions(matrix, status.iloc[::-1], seed=42)
    assert status.loc[subset.index, "phenotype"].value_counts().to_dict() == {0: 3, 1: 3}


def test_summary_rejects_zero_replicates(inputs):
    with pytest.raises(ValueError, match="at least one replicate"):
        summarize_selection_frequency([], inputs[2])


def test_subsampling_validates_once_and_preserves_original_draws(inputs, monkeypatch):
    import importlib.util
    from pathlib import Path
    from unittest.mock import Mock
    from muloc.muloc_core import subsampling
    old_rng, new_rng = np.random.default_rng(42), np.random.default_rng(42)
    for _ in range(3):
        ids=[]
        for label in (0,1):
            eligible=inputs[1].index[inputs[1].phenotype.eq(label)]
            ids.extend(eligible.to_series().sample(frac=.5,replace=False,random_state=old_rng))
        expected=inputs[0].loc[ids]
        actual = sample_accessions(inputs[0], inputs[1], seed=new_rng)
        pd.testing.assert_frame_equal(actual, expected)
    validator = Mock(wraps=subsampling.validate_sampling_inputs)
    monkeypatch.setattr(subsampling, "validate_sampling_inputs", validator)
    run_subsampling(*inputs, replicates=3, search_method="greedy")
    assert validator.call_count == 1


@pytest.mark.parametrize("parameter,value", [
    ("max_loci", 0), ("min_new_class1_resolved", -1),
    ("misclassification_penalty", -1), ("misclassification_penalty", np.nan),
])
def test_invalid_greedy_settings(inputs, parameter, value):
    with pytest.raises(ValueError, match=parameter):
        run_subsampling(*inputs, **{parameter: value})
