# MuLoC Pipeline

MuLoC is a modular command-line workflow for regional GAPIT/GLAS analyses, AccuCalc marker-accuracy calculation, Manhattan plot highlighting, and greedy multilocus phenotype explanation.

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
  --output /path/to/combined_candidates.csv
```

## Repository Structure

```text
muloc/                 Python package with pipeline and MuLoC logic
muloc/steps/           Pipeline steps: VCF conversion, GAPIT, AccuCalc, MuLoC
muloc/muloc_core/      Greedy MuLoC algorithm and scoring logic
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
