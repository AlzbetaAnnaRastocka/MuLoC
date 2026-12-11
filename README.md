# MuLoC Pipeline

MuLoC is a modular command-line workflow for regional GAPIT/GLAS analyses, AccuCalc marker-accuracy calculation, Manhattan plot highlighting, and multilocus phenotype explanation using Beam 10 by default.

## Workflow

1. Validate a YAML configuration and input files.
2. Convert chromosome or regional VCF files to GAPIT-compatible HapMap files.
3. Run GAPIT for each configured region, phenotype, and model.
4. Generate Manhattan plots with optional highlighted positions.
5. Run AccuCalc on GAPIT association results.
6. Run MuLoC to select loci that explain phenotype class 1 while penalizing class 0 misclassification.
7. Write selected-position tables, sample-status tables, and summary plots.

## Example Configuration

An example YAML file is included at:

```text
configs/example_pubescence_color.yaml
```

This file is intended as a template. Copy it and replace the placeholder paths, phenotype file, sample-mapping columns, chromosome windows, highlighted positions, GAPIT settings, and MuLoC parameters with values appropriate for your own dataset.

The example uses placeholder paths such as `/path/to/your/...` rather than real local server paths so that the repository can be shared publicly without exposing private filesystem structure or dataset locations.

## Running MuLoC

MuLoC can be used in two modes.

### Full Pipeline Mode

Use this mode when starting from VCF files. The workflow converts VCF files to HapMap, runs GAPIT, runs AccuCalc, and then runs MuLoC.

```bash
PYTHONPATH=/path/to/MuLoC python3 -m muloc.cli run \
  --config /path/to/MuLoC/configs/example_pubescence_color.yaml \
  --output-base /path/to/output_folder
```

### Standalone MuLoC Mode

Use this mode when GAPIT and AccuCalc have already been run and you only want to run the MuLoC algorithm on existing results. In this case, provide AccuCalc result tables, HapMap files, and a binary phenotype file in the YAML config.

An example standalone config is included at:

```text
configs/example_muloc_standalone.yaml
```

Run standalone MuLoC with:

```bash
PYTHONPATH=/path/to/MuLoC python3 -m muloc.cli run-muloc \
  --config /path/to/MuLoC/configs/example_muloc_standalone.yaml \
  --output-dir /path/to/output_folder
```

## Beam 10 and bootstrap support

The default search is now **Beam 10**. Earlier versions used Greedy.
Both the full-data run and every bootstrap replicate use the configured method.
To reproduce the earlier search, explicitly set `search_method: greedy` and disable
bootstrapping if it is not wanted. The original Greedy implementation is retained.

```yaml
muloc:
  search_method: beam
  beam_width: 10
  max_loci: 4
  min_avr_acc: 50
  misclassification_penalty: 1
  bootstrapping:
    enabled: true
    replicates: 100
    seed: 42
```

Keep your existing input paths in the same `muloc` section. The standalone example
includes these settings; the full-pipeline example uses Beam 10 without enabling
bootstrap automatically.

### Search behaviour

Predictions combine class-1 allele presence using Boolean OR. Combinations are
ranked by `TP / total positives - penalty * FP / total negatives` on the fraction
scale. The beam retains up to ten unique combinations at each depth and returns
the best combination encountered at any depth, including the empty combination
if no positive score is found. Maximum depth is `max_loci`.

Tie handling matches the simulation Beam search: retain the first-generated
combination for duplicates, preserve generation order for equal scores, and
replace the best answer only for a strictly better score. Intermediate zero or
negative gains are allowed. Beam search is approximate and does not guarantee a
global optimum. `min_new_class1_resolved` is a Greedy-specific stopping setting;
remove custom values when using Beam. Its default value of one is accepted for
shared-call compatibility but does not impose a Beam stopping rule.

The implementation scores candidate extensions in batches and stores only the
best retained extensions. This avoids allocating predictions for every extension
simultaneously. It preserves the simulation Beam's selection and tie behaviour.

### Resampling and outputs

Each bootstrap replicate draws with replacement separately within phenotype
classes 0 and 1, preserving each class's original size. Every repeated draw counts
independently. Candidate markers and class-1 allele assignments remain fixed;
GWAS and AccuCalc are not rerun in each replicate. Seed 42 reproduces the same draws
as the development pipeline's Greedy bootstrap. The optional older `subsampling`
mode draws without replacement; enable only one resampling mode at a time.

Outputs retain the existing filenames, including `muloc_selected_positions.csv`,
`muloc_final_samples_status.csv`, the resolution pie, and supporting input tables.
With bootstrapping enabled, outputs additionally include:

- `bootstrapping/marker_selection_frequency.csv`: counts and frequencies for all
  candidates, including never-selected positions.
- `muloc_bootstrap_support.pdf` / `.png`: support for the full-data selections.
- `bootstrap_genome.pdf` / `.png`: support across candidate genomic positions.

The selected-position table contains `combination_score`, `search_method` and
`beam_width` for Beam runs. Steps follow the actual addition path leading to the
winning combination, not sorted genomic coordinates. Per-step coverage in the
resolution pie is conditional on this path and is not a unique biological effect.
Bootstrap support is selection stability, not a probability that a SNP is causal.
Empty selections produce valid tables and skip selection-specific plots.

`class1_matrix.csv` is saved by default, as in the original public version. For
large datasets, set `save_class1_matrix: false` to avoid writing a large CSV.
Use a new output directory for each comparison. Beam and repeated bootstrap runs
can be more expensive than Greedy; benchmark your actual dataset before a full run.
No large real-data case study is run automatically by this update.

## Installation and tests

Python 3.10+ and the existing Python/R dependencies of the full workflow are
required. For the Python MuLoC stage:

```bash
python3 -m pip install -r requirements.txt
python3 -m pip install pytest
python3 -m pytest -q
```

Tests cover exact agreement with a literal simulation Beam reference, including
stable ties and duplicate combinations, improvement over a Greedy trap, bootstrap
draw reproducibility, repeated-accession handling, output summaries and plots,
and a complete standalone CLI run on tiny synthetic inputs.

## Repository Structure

```text
muloc/                 Python package with pipeline and MuLoC logic
muloc/steps/           Pipeline steps: VCF conversion, GAPIT, AccuCalc, MuLoC
muloc/muloc_core/      Beam/Greedy search, scoring, and bootstrap resampling
muloc/io/              Input readers for phenotype, HapMap, AccuCalc, and related tables
muloc/plotting/        Plotting utilities
muloc/wrappers/        R wrapper used to run GAPIT
muloc/external/        Bundled external dependencies used by the pipeline
configs/               Example YAML configuration
```

## Citations

If you use MuLoC together with GAPIT and AccuCalc, please cite the external tools used by the workflow.

GAPIT citation:
Lipka, A. E., Tian, F., Wang, Q., Peiffer, J., Li, M., Bradbury, P. J., Gore, M. A., Buckler, E. S., & Zhang, Z. (2012). GAPIT: genome association and prediction integrated tool. Bioinformatics, 28(18), 2397-2399. https://doi.org/10.1093/bioinformatics/bts444

AccuCalc citation:
Biova J. et al. AccuCalc: A Python Package for Accuracy Calculation in GWAS. Genes 2023, 14(1), 123. https://doi.org/10.3390/genes14010123

## Bundled External Tool

This repository bundles AccuCalc under its original license in `muloc/external/accucalc`.
