"""Bootstrap draws preserve class size and count repeated accessions fully."""

import numpy as np
import pandas as pd
import pytest

from muloc.config import validate_muloc
from muloc.muloc_core.bootstrapping import bootstrap_accessions, run_bootstrapping
from muloc.muloc_core.samples_status import initialize_samples_status


@pytest.fixture
def inputs():
    matrix = pd.DataFrame({
        "marker": [False] * 6 + [True, False, True, False, True, False],
    }, index=[f"A{i}" for i in range(12)])
    phenotype = pd.DataFrame({"Taxa": matrix.index, "trait": [0] * 6 + [1] * 6})
    return matrix, initialize_samples_status(phenotype, matrix), pd.DataFrame({"position_key": ["marker"]})


def test_full_size_draws_repeat_accessions_and_preserve_alignment(inputs):
    matrix, status, _ = inputs
    original_matrix, original_status = matrix.copy(deep=True), status.copy(deep=True)
    drawn, drawn_status = bootstrap_accessions(matrix, status, seed=42)
    assert len(drawn) == len(matrix)
    assert drawn_status["phenotype"].value_counts().to_dict() == {0: 6, 1: 6}
    assert drawn_status["source_accession"].duplicated().any()
    assert drawn.index.is_unique
    assert drawn.index.equals(drawn_status.index)
    expected = matrix.loc[drawn_status["source_accession"]].copy()
    expected.index = drawn.index
    pd.testing.assert_frame_equal(drawn, expected)
    np.testing.assert_array_equal(
        drawn_status["phenotype"], status.loc[drawn_status["source_accession"], "phenotype"],
    )
    pd.testing.assert_frame_equal(matrix, original_matrix)
    pd.testing.assert_frame_equal(status, original_status)


def test_duplicates_contribute_to_scoring_and_final_status(inputs):
    matrix, status, info = inputs
    drawn, drawn_status = bootstrap_accessions(matrix, status, seed=42)
    # Calculate expected resolved count independently, retaining all repeated draws.
    expected = int((drawn["marker"] & drawn_status["phenotype"].eq(1)).sum())
    assert expected > 0
    result = run_bootstrapping(matrix, status, info, replicates=1, seed=42)[0]
    row = result["selected_positions"].iloc[0]
    assert row["new_class1_resolved"] == expected
    assert row["total_class1_count"] == 6
    assert row["net_gain"] == round(expected / 6, 2)
    assert len(result["final_status"]) == 12
    assert result["final_status"]["status_name"].eq("resolved_class1").sum() == expected
    assert result["final_status"]["source_accession"].tolist() == drawn_status["source_accession"].tolist()


def test_bootstrap_sequence_is_reproducible_and_advances(inputs):
    first = run_bootstrapping(*inputs, replicates=5, seed=42)
    second = run_bootstrapping(*inputs, replicates=5, seed=42)
    for left, right in zip(first, second):
        pd.testing.assert_frame_equal(left["selected_positions"], right["selected_positions"])
        pd.testing.assert_frame_equal(left["final_status"], right["final_status"])
    assert len({tuple(r["final_status"]["source_accession"]) for r in first}) > 1


def test_single_accession_per_class_is_valid():
    matrix = pd.DataFrame({"marker": [False, True]}, index=["A", "B"])
    status = initialize_samples_status(pd.DataFrame({"Taxa": ["A", "B"], "trait": [0, 1]}), matrix)
    drawn, sampled_status = bootstrap_accessions(matrix, status)
    assert len(drawn) == 2
    assert sampled_status["phenotype"].tolist() == [0, 1]


@pytest.mark.parametrize("settings,valid", [
    (None, True), ({}, True), ({"enabled": True, "seed": None}, True),
    ({"replicates": 0}, False), ({"enabled": "true"}, False),
    ({"fraction": 0.5}, False), ({"seed": -1}, False),
])
def test_bootstrap_yaml_validation(settings, valid):
    errors = []
    validate_muloc({"max_loci": 4, "min_avr_acc": 50, "bootstrapping": settings}, errors)
    assert (not errors) == valid
    if not valid:
        assert any("bootstrapping" in error for error in errors)


def test_both_methods_cannot_be_enabled():
    errors = []
    validate_muloc({"max_loci": 4, "min_avr_acc": 50,
                    "subsampling": {"enabled": True}, "bootstrapping": {"enabled": True}}, errors)
    assert any("not both" in error for error in errors)


@pytest.mark.parametrize("replicates", [0, -1, True, 1.5])
def test_invalid_replicates(inputs, replicates):
    with pytest.raises(ValueError, match="replicates"):
        run_bootstrapping(*inputs, replicates=replicates)


def test_reordered_status_table_keeps_seeded_draws(inputs):
    matrix, status, _ = inputs
    first = bootstrap_accessions(matrix, status)
    second = bootstrap_accessions(matrix, status.iloc[::-1])
    for left, right in zip(first, second):
        pd.testing.assert_frame_equal(left, right)


def test_full_input_validation_runs_once_per_bootstrap_job(inputs, monkeypatch):
    from unittest.mock import Mock
    from muloc.muloc_core import bootstrapping
    validate = Mock(wraps=bootstrapping.validate_sampling_inputs)
    monkeypatch.setattr(bootstrapping, "validate_sampling_inputs", validate)
    run_bootstrapping(*inputs, replicates=3)
    assert validate.call_count == 1
    bootstrap_accessions(inputs[0], inputs[1])
    assert validate.call_count == 2  # Public direct callers are still checked.


def test_drawing_tables_do_not_share_writable_values_with_inputs(inputs):
    matrix, status, _ = inputs
    original_matrix, original_status = matrix.copy(deep=True), status.copy(deep=True)
    drawn, drawn_status = bootstrap_accessions(matrix, status)
    drawn.iloc[0, 0] = not drawn.iloc[0, 0]
    drawn_status.iloc[0, drawn_status.columns.get_loc("status")] = 99
    pd.testing.assert_frame_equal(matrix, original_matrix)
    pd.testing.assert_frame_equal(status, original_status)
