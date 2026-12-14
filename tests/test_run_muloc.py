"""MuLoC orchestration tests using small on-disk inputs and real selection logic."""

from copy import deepcopy
from unittest.mock import Mock

import pandas as pd
import pytest

from muloc.steps import run_muloc as step


@pytest.fixture
def config(tmp_path, monkeypatch):
    """One perfect marker and one never-selected marker, with four accessions."""
    candidates = pd.DataFrame({
        "#CHROM": [6, 6], "POS": [100, 200], "ID": ["m1", "m2"],
        "REF": ["A", "A"], "ALT": ["G", "G"],
        "Ref_phen_for_Acc": ["WT", "WT"], "Avr_acc(%)": [100, 50],
        "Acc_WT(%)": [100, 100], "Acc_MUT(%)": [100, 0], "-log10pval": [5, 1],
    })
    accuracy_file = tmp_path / "accuracy.csv"
    candidates.to_csv(accuracy_file, index=False)
    phenotype_file = tmp_path / "phenotype.tsv"
    pd.DataFrame({"Taxa": list("ABCD"), "trait": [0, 0, 1, 1]}).to_csv(
        phenotype_file, sep="\t", index=False,
    )
    hapmap_file = tmp_path / "Chr06.hmp.txt"
    pd.DataFrame({
        "rs": ["m1", "m2"], "alleles": ["A/G", "A/G"],
        "chrom": [6, 6], "pos": [100, 200],
        **{name: ["NA", "NA"] for name in (
            "strand", "assembly", "center", "protLSID", "assayLSID", "panelLSID", "QCcode",
        )},
        "A": ["A", "A"], "B": ["A", "A"], "C": ["G", "A"], "D": ["G", "A"],
    }).to_csv(hapmap_file, sep="\t", index=False)
    # Plot rendering is tested separately; these tests focus on analysis and CSVs.
    monkeypatch.setattr(step, "make_resolution_pie_chart", Mock())
    return {"muloc": {
        "accucalc_results": [str(accuracy_file)],
        "hapmap_files": {"Chr06": str(hapmap_file)},
        "phenotype_file": str(phenotype_file),
        "max_loci": 3, "min_avr_acc": 50, "search_method": "greedy",
        "misclassification_penalty": 2, "min_new_class1_resolved": 1,
        "subsampling": {"enabled": True, "replicates": 3, "fraction": 0.5, "seed": 42},
    }}


def test_enabled_saves_frequency_summary_and_ordinary_outputs(config, tmp_path):
    output = tmp_path / "results" / "trait"
    original = deepcopy(config)
    selected = step.run_muloc_from_config(config, output_dir=str(output))

    assert selected["position_key"].tolist() == ["Chr06_100"]
    summary = pd.read_csv(output / "bootstrapping" / "marker_selection_frequency.csv")
    assert "Unnamed: 0" not in summary.columns
    summary = summary.set_index("position_key")
    assert summary.loc["Chr06_100", "selection_count"] == 3
    assert summary.loc["Chr06_100", "selection_frequency"] == 1
    assert summary.loc["Chr06_200", "selection_count"] == 0
    assert summary.loc["Chr06_200", "selection_frequency"] == 0
    assert summary.loc["Chr06_100", "POS"] == 100
    for filename in (
        "combined_candidates.csv", "position_info.csv",
        "samples_status_initial.csv", "muloc_selected_positions.csv", "muloc_final_samples_status.csv",
    ):
        assert (output / filename).is_file()
    assert config == original


@pytest.mark.parametrize("settings", [None, {}, {"enabled": False}, "omitted"])
def test_disabled_returns_normal_selection_without_subsampling(config, tmp_path, monkeypatch, settings):
    if settings == "omitted":
        config["muloc"].pop("subsampling")
    else:
        config["muloc"]["subsampling"] = settings
    sampling = Mock()
    summary = Mock()
    monkeypatch.setattr(step, "run_subsampling", sampling)
    monkeypatch.setattr(step, "summarize_selection_frequency", summary)

    selected = step.run_muloc_from_config(config, output_dir=tmp_path / "output")

    assert selected["position_key"].tolist() == ["Chr06_100"]
    sampling.assert_not_called()
    summary.assert_not_called()
    assert not (tmp_path / "output" / "bootstrapping").exists()


def test_standalone_summary_uses_working_directory(config, tmp_path, monkeypatch):
    workdir = tmp_path / "standalone"
    workdir.mkdir()
    monkeypatch.chdir(workdir)
    candidates_output = tmp_path / "custom" / "candidates.csv"
    step.run_muloc_from_config(config, output_file=candidates_output)

    assert candidates_output.is_file()
    assert (workdir / "bootstrapping" / "marker_selection_frequency.csv").is_file()
    assert not (candidates_output.parent / "bootstrapping").exists()


def test_passes_initial_statuses_and_selection_settings(config, tmp_path, monkeypatch):
    sampling = Mock(wraps=step.run_subsampling)
    monkeypatch.setattr(step, "run_subsampling", sampling)
    step.run_muloc_from_config(config, output_dir=tmp_path / "output")

    sampling.assert_called_once()
    args = sampling.call_args.kwargs
    assert args["replicates"] == 3
    assert args["fraction"] == 0.5
    assert args["seed"] == 42
    assert args["max_loci"] == 3
    assert args["misclassification_penalty"] == 2
    assert args["min_new_class1_resolved"] == 1
    assert args["initial_samples_status"].loc[["C", "D"], "status"].tolist() == [2, 2]
    assert args["class_1_matrix"].index.equals(args["initial_samples_status"].index)


def test_no_selected_markers_still_saves_zero_frequencies(config, tmp_path):
    hapmap_file = config["muloc"]["hapmap_files"]["Chr06"]
    hapmap = pd.read_csv(hapmap_file, sep="\t")
    hapmap[list("ABCD")] = "A"
    hapmap.to_csv(hapmap_file, sep="\t", index=False)
    selected = step.run_muloc_from_config(config, output_dir=tmp_path / "output")

    assert selected.empty
    summary = pd.read_csv(tmp_path / "output" / "bootstrapping" / "marker_selection_frequency.csv")
    assert len(summary) == 2
    assert (summary["selection_count"] == 0).all()
    assert (summary["selection_frequency"] == 0).all()


def test_invalid_subsampling_rejected_before_reads_or_output(config, tmp_path, monkeypatch):
    config["muloc"]["subsampling"]["replicates"] = 0
    reader = Mock()
    monkeypatch.setattr(step, "read_accucalc_results", reader)
    output = tmp_path / "output"
    with pytest.raises(ValueError, match="subsampling.replicates"):
        step.run_muloc_from_config(config, output_dir=output)
    reader.assert_not_called()
    assert not output.exists()


def test_missing_accucalc_list_rejected(config, tmp_path):
    config["muloc"]["accucalc_results"] = []
    with pytest.raises(ValueError, match="at least one AccuCalc"):
        step.run_muloc_from_config(config, output_dir=tmp_path / "output")


def test_bootstrap_pipeline_saves_identified_full_size_results(config, tmp_path, monkeypatch):
    config["muloc"].pop("subsampling")
    config["muloc"]["bootstrapping"] = {"enabled": True, "replicates": 3, "seed": 42}
    bootstrap = Mock(wraps=step.run_bootstrapping)
    subsampling = Mock()
    monkeypatch.setattr(step, "run_bootstrapping", bootstrap)
    monkeypatch.setattr(step, "run_subsampling", subsampling)
    output = tmp_path / "bootstrap_output"
    selected = step.run_muloc_from_config(config, output_dir=output)
    bootstrap.assert_called_once()
    subsampling.assert_not_called()
    summary = pd.read_csv(output / "bootstrapping" / "marker_selection_frequency.csv")
    assert (summary["total_replicates"] == 3).all()
    assert (summary["resampling_method"] == "stratified_bootstrap_with_replacement").all()
    assert summary.set_index("position_key").loc["Chr06_100", "selection_count"] == 3
    assert summary.set_index("position_key").loc["Chr06_200", "selection_count"] == 0
    saved = pd.read_csv(output / "muloc_selected_positions.csv")
    pd.testing.assert_frame_equal(saved, selected, check_dtype=False)
    assert selected["bootstrap_selection_count"].tolist() == [3]
    assert selected["bootstrap_total_runs"].tolist() == [3]
    assert selected["bootstrap_selection_frequency"].tolist() == [1.0]
    assert selected["bootstrap_support"].tolist() == ["3/3"]
    assert (output / "muloc_bootstrap_support.png").read_bytes().startswith(b"\x89PNG")
    assert (output / "muloc_bootstrap_support.pdf").read_bytes().startswith(b"%PDF-")
    assert (output / "bootstrap_genome.png").read_bytes().startswith(b"\x89PNG")
    assert (output / "bootstrap_genome.pdf").read_bytes().startswith(b"%PDF-")
    # This is the actual return from the wrapped function, obtained on a second
    # tiny call to verify full-size draws rather than a half-size subsample.
    results = step.run_bootstrapping(**bootstrap.call_args.kwargs)
    assert all(len(result["final_status"]) == 4 for result in results)


@pytest.mark.parametrize("settings", [None, {}, {"enabled": False}])
def test_disabled_bootstrap_skips_bootstrap_work(config, tmp_path, monkeypatch, settings):
    config["muloc"].pop("subsampling")
    config["muloc"]["bootstrapping"] = settings
    bootstrap = Mock()
    plot = Mock()
    genome_plot = Mock()
    monkeypatch.setattr(step, "run_bootstrapping", bootstrap)
    monkeypatch.setattr(step, "make_bootstrap_support_chart", plot)
    monkeypatch.setattr(step, "make_bootstrap_genome_plot", genome_plot)
    selected = step.run_muloc_from_config(config, output_dir=tmp_path / "output")
    assert not selected.empty
    assert not any(column.startswith("bootstrap_") for column in selected.columns)
    bootstrap.assert_not_called()
    plot.assert_not_called()
    genome_plot.assert_not_called()
    assert not (tmp_path / "output" / "bootstrapping").exists()


def test_support_merge_preserves_order_and_reports_zero_support(config, tmp_path, monkeypatch):
    config["muloc"].pop("subsampling")
    config["muloc"]["bootstrapping"] = {"enabled": True, "replicates": 3, "seed": 42}
    # Deliberately reverse marker order to catch accidental sorting during merge.
    ordinary = pd.DataFrame({"step": [1, 2], "position_key": ["Chr06_200", "Chr06_100"]})
    monkeypatch.setattr(step, "run_search", Mock(return_value=(ordinary, pd.DataFrame())))
    bootstrap_results = [
        {"selected_positions": pd.DataFrame({"position_key": ["Chr06_100"]})},
        {"selected_positions": pd.DataFrame()},
        {"selected_positions": pd.DataFrame({"position_key": ["Chr06_100"]})},
    ]
    monkeypatch.setattr(step, "run_bootstrapping", Mock(return_value=bootstrap_results))
    output = tmp_path / "output"
    selected = step.run_muloc_from_config(config, output_dir=output)

    assert selected["position_key"].tolist() == ["Chr06_200", "Chr06_100"]
    assert selected["step"].tolist() == [1, 2]
    assert selected["bootstrap_selection_count"].tolist() == [0, 2]
    assert selected["bootstrap_total_runs"].tolist() == [3, 3]
    assert selected["bootstrap_support"].tolist() == ["0/3", "2/3"]
    assert selected["bootstrap_selection_frequency"].tolist() == pytest.approx([0, 2 / 3])
    saved = pd.read_csv(output / "muloc_selected_positions.csv")
    pd.testing.assert_frame_equal(saved, selected, check_dtype=False)
    summary = pd.read_csv(output / "bootstrapping" / "marker_selection_frequency.csv").set_index("position_key")
    for _, row in selected.iterrows():
        assert row["bootstrap_selection_count"] == summary.loc[row["position_key"], "selection_count"]
        assert row["bootstrap_selection_frequency"] == pytest.approx(summary.loc[row["position_key"], "selection_frequency"])


def test_bootstrap_support_handles_no_ordinary_selections(config, tmp_path):
    config["muloc"].pop("subsampling")
    config["muloc"]["bootstrapping"] = {"enabled": True, "replicates": 3, "seed": 42}
    hapmap_file = config["muloc"]["hapmap_files"]["Chr06"]
    hapmap = pd.read_csv(hapmap_file, sep="\t")
    hapmap[list("ABCD")] = "A"
    hapmap.to_csv(hapmap_file, sep="\t", index=False)
    output = tmp_path / "output"
    selected = step.run_muloc_from_config(config, output_dir=output)
    assert selected.empty
    assert (output / "muloc_selected_positions.csv").is_file()
    summary = pd.read_csv(output / "bootstrapping" / "marker_selection_frequency.csv")
    assert (summary["selection_count"] == 0).all()
    assert not (output / "muloc_bootstrap_support.png").exists()
    assert not (output / "muloc_bootstrap_support.pdf").exists()


def test_bootstrap_chart_saved_in_standalone_working_directory(config, tmp_path, monkeypatch):
    config["muloc"].pop("subsampling")
    config["muloc"]["bootstrapping"] = {"enabled": True, "replicates": 1, "seed": 42}
    workdir = tmp_path / "standalone_plot"
    workdir.mkdir()
    monkeypatch.chdir(workdir)
    step.run_muloc_from_config(config)
    assert (workdir / "muloc_bootstrap_support.png").is_file()
    assert (workdir / "muloc_bootstrap_support.pdf").is_file()
    assert (workdir / "bootstrap_genome.png").is_file()
    assert (workdir / "bootstrap_genome.pdf").is_file()


def test_hapmap_table_released_before_bootstrapping(config, tmp_path, monkeypatch):
    import weakref
    config["muloc"].pop("subsampling")
    config["muloc"]["bootstrapping"] = {"enabled": True, "replicates": 1, "seed": 42}
    references = []
    build_matrix = step.build_class1_matrix_directly
    bootstrap = step.run_bootstrapping

    def record_hapmap(hapmap, info):
        references.append(weakref.ref(hapmap))
        return build_matrix(hapmap, info)

    def check_released(*args, **kwargs):
        assert references[0]() is None
        return bootstrap(*args, **kwargs)

    monkeypatch.setattr(step, "build_class1_matrix_directly", record_hapmap)
    monkeypatch.setattr(step, "run_bootstrapping", check_released)
    selected = step.run_muloc_from_config(config, output_dir=tmp_path / "output")
    assert selected["position_key"].tolist() == ["Chr06_100"]


def test_default_beam10_cli_bootstrap_outputs(config,tmp_path):
    import yaml
    from muloc.cli import main
    config['muloc'].pop('search_method')
    config['muloc'].pop('subsampling')
    config['muloc']['bootstrapping']={'enabled':True,'replicates':3,'seed':42}
    path=tmp_path/'config.yaml';path.write_text(yaml.safe_dump(config))
    out=tmp_path/'beam_cli'
    with pytest.raises(SystemExit) as exc:
        main(['run-muloc','--config',str(path),'--output-dir',str(out)])
    assert exc.value.code==0
    selected=pd.read_csv(out/'muloc_selected_positions.csv')
    assert selected.search_method.eq('beam').all() and selected.beam_width.eq(10).all()
    assert selected.bootstrap_support.tolist()==['3/3']
    assert selected.combination_score.tolist()==[1.]
    summary=pd.read_csv(out/'bootstrapping/marker_selection_frequency.csv')
    assert summary.search_method.eq('beam').all() and summary.beam_width.eq(10).all()
    assert summary.set_index('position_key').loc['Chr06_200','selection_count']==0
    assert (out/'muloc_bootstrap_support.pdf').read_bytes().startswith(b'%PDF-')
    assert (out/'bootstrap_genome.png').read_bytes().startswith(b'\x89PNG')
    assert (out/'class1_matrix.csv').is_file()
