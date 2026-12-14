# MuLoC — Multiple Locus Complementation Analysis Tool

MuLoC identifies combinations of candidate genetic positions whose allele patterns jointly explain a **binary phenotype**. It is intended for investigating complementary signals among candidate loci, for example after regional association analysis.

A strong candidate may explain many phenotype-positive accessions while leaving others unresolved. MuLoC searches for additional positions that cover those remaining positives, while penalizing predictions that incorrectly classify phenotype-negative accessions as positive.

The default search is **beam search with a beam width of 10 (Beam 10)**. The original Greedy search is also available. Optional bootstrap resampling measures how consistently each position is selected.

MuLoC can run directly from existing **AccuCalc results, HapMap genotypes and phenotype labels**. This repository also provides an optional workflow for preparing these inputs from VCF files using GAPIT and AccuCalc.

## Contents

- [What MuLoC explains](#what-muloc-explains)
- [Scoring and search](#scoring-and-search)
- [Installation](#installation)
- [Run MuLoC on existing data](#run-muloc-on-existing-data)
- [Input requirements](#input-requirements)
- [Parameters](#parameters)
- [Results and interpretation](#results-and-interpretation)
- [Bootstrap support](#bootstrap-support)
- [Optional full workflow](#optional-full-workflow)
- [Scope and limitations](#scope-and-limitations)
- [Development and references](#development-and-references)

## What MuLoC explains

The phenotype has two classes:

- **Class 1:** the phenotype whose presence the selected combination should explain.
- **Class 0:** the comparison class, whose accessions should remain predicted negative.

These labels are configurable biological categories. For example, class 1 could represent grey soybean pubescence and class 0 tan pubescence. They do not inherently mean mutant and wild type.

Each candidate position has a **class-1-associated allele**, assigned from the AccuCalc result. MuLoC converts genotypes into a Boolean matrix: an entry is true when the accession's genotype call equals that allele.

A combination predicts class 1 if an accession carries the class-1 allele at **at least one** selected position. This is a Boolean **OR** rule.

For example, candidate A might cover 80 positive accessions. Candidate B might cover another 10 that A misses. Their combination covers 90 distinct positives. An accession covered by both counts only once. If B also covers negative accessions, those errors reduce the combination's score.

Here, *complementation* means complementary phenotype coverage. It does not by itself establish molecular complementation or a biological interaction between genes.

## Scoring and search

For a selected combination, MuLoC uses:

```text
Score = TP / P − penalty × FP / N
```

| Symbol | Meaning |
|---|---|
| TP | Phenotype-positive accessions covered by at least one selected position |
| P | Total phenotype-positive accessions |
| FP | Phenotype-negative accessions covered by at least one selected position |
| N | Total phenotype-negative accessions |
| penalty | Weight assigned to negative misclassification |

Both classes are normalized by their own sizes. A position covering 20 positives and 30 negatives can therefore have a positive score, depending on the total class sizes and penalty. Comparing raw positive and negative counts alone does not determine its score.

With penalty 1, the score is equivalent to `2 × balanced accuracy − 1`. Penalty 2 doubles the negative-error cost. A score of 1 means all positives are covered and no negatives are misclassified, for a positive penalty. Scores use fractions, not percentages.

### Beam 10

1. Score each single-position combination and retain up to 10 combinations.
2. Extend each retained combination by one unselected candidate position.
3. Score the complete extended combinations, remove duplicate combinations, and retain the best 10 overall.
4. Continue up to `max_loci`, returning the highest-scoring combination encountered across all depths.

The beam stores **combinations**, not simply the ten individually best SNPs. A wider beam explores more paths but costs more computation. Beam search is approximate and does not guarantee the global optimum.

Intermediate additions with zero or negative gain are allowed. The search does not stop merely because one depth fails to improve the score. It can return fewer than `max_loci` positions, or an empty combination if no strictly positive score is found. Equal scores preserve generation order; the saved best answer is replaced only by a strictly better score. Consequently, equally scoring alternatives can depend on candidate order.

### Original Greedy search

Set `search_method: greedy` to use the original implementation. Greedy commits to one path, selecting the next position based on its incremental score and stopping according to its gain/coverage rules. `min_new_class1_resolved` controls the minimum newly covered positive count for Greedy. Custom values of this parameter are not supported for Beam; its accepted default of 1 does not impose a Beam stopping rule.

## Installation

Use Python 3.10 or later. From the repository directory:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m muloc.cli --help
```

The standalone MuLoC stage uses NumPy, pandas, Matplotlib and PyYAML. R and GAPIT are needed only if running the optional upstream association workflow.

## Run MuLoC on existing data

Create a YAML file such as `my_analysis.yaml`, replacing the paths below with your own files:

```yaml
project:
  name: my_analysis

muloc:
  search_method: beam
  beam_width: 10

  accucalc_results:
    - /absolute/path/Chr06/Acc_results_all.csv
    - /absolute/path/Chr12/Acc_results_all.csv

  hapmap_files:
    Chr06: /absolute/path/Chr06.hmp.txt
    Chr12: /absolute/path/Chr12.hmp.txt

  phenotype_file: /absolute/path/phenotype.tsv
  min_avr_acc: 50
  max_loci: 10
  misclassification_penalty: 2
  allow_missing_p_value: true
  save_class1_matrix: false

  bootstrapping:
    enabled: true
    replicates: 100
    seed: 42
```

Run from the repository directory with the environment activated:

```bash
python -m muloc.cli run-muloc \
  --config my_analysis.yaml \
  --output-dir results/my_analysis
```

This runs the full-data search and then the configured bootstrap replicates. Set `bootstrapping.enabled: false` to run only the full-data search. Use a separate output directory for each parameter setting; output files can be overwritten when a folder is reused.

The repository also includes [a standalone example](configs/example_muloc_standalone.yaml). Its paths must be adapted to your environment. The inline example above is independent of the soybean case-study files.

## Input requirements

### Phenotypes

Provide a tab-separated table with a `Taxa` column and exactly one phenotype column containing 0 or 1:

```text
Taxa    phenotype
sample_A    0
sample_B    1
sample_C    1
```

Use actual tabs as separators. Both phenotype classes must be represented. Accession names must match the HapMap sample names, and the sample set must be aligned before analysis. Check `samples_status_initial.csv` to confirm which accessions were analysed.

### Genotypes

Supply HapMap files for the candidate regions, using standard metadata columns followed by accession columns. Region keys such as `Chr06` identify the chromosome and must match the numeric chromosome in the candidate table. Positions and allele encodings must agree between HapMap and AccuCalc inputs.

The current standalone implementation tests **exact equality to the class-1 allele**. It is intended for single-allele calls such as those used for inbred soybean accessions; a value such as `A/G` is not automatically interpreted as carrying both alleles. Missing or unmatched calls are not automatically excluded from scoring and can behave as class-1 absence. Resolve genotype coding and missing-data handling before running.

### Candidate tables and allele assignment

Use compatible AccuCalc result tables containing chromosome, position, REF/ALT, accuracy values and `Ref_phen_for_Acc`. In particular:

- `Ref_phen_for_Acc = WT`: REF is assigned to class 0 and ALT to class 1.
- `Ref_phen_for_Acc = MUT`: ALT is assigned to class 0 and REF to class 1.

These assignments are read from the table; MuLoC does not determine them anew during the search. A class-1 allele is **not necessarily the minor allele or ALT**. Encoded indel alleles, such as D/E, must use the same encoding in both input types.

The `min_avr_acc` filter retains candidates whose AccuCalc `Avr_acc(%)` is greater than or equal to the threshold. A threshold of 50 includes values equal to 50. It does **not** remove monomorphic markers automatically. Apply genotype quality control and remove uninformative constant markers during input preparation.

## Parameters

| Parameter | Role |
|---|---|
| `search_method` | `beam` (default) or `greedy` |
| `beam_width` | Number of retained combinations at each Beam depth; default 10 |
| `max_loci` | Maximum number of positions in a combination |
| `misclassification_penalty` | Weight on normalized false-positive coverage |
| `min_avr_acc` | Minimum individual AccuCalc average accuracy, in percent |
| `allow_missing_p_value` | Whether upstream candidate preparation permits missing association p-values; p-values are not part of the MuLoC score |
| `save_class1_matrix` | Save the Boolean matrix as CSV; defaults to true and can produce large files |
| `bootstrapping.enabled` | Enable stratified bootstrap resampling |
| `bootstrapping.replicates` | Number of bootstrap searches |
| `bootstrapping.seed` | Random seed for reproducible resampling |

The search uses the coverage score above. The legacy `score: balanced_accuracy` field in example configurations does not select a different scoring function.

## Results and interpretation

| Output | Contents |
|---|---|
| `muloc_selected_positions.csv` | Selected positions in their addition order, additional coverage/errors, allele annotations, individual accuracies, and bootstrap support when enabled |
| `muloc_final_samples_status.csv` | Final classification status of each accession |
| `samples_status_initial.csv` | Starting phenotype labels and statuses |
| `combined_candidates.csv` | Candidate table after the accuracy filter |
| `position_info.csv` | Position and allele annotations used by MuLoC |
| `class1_matrix.csv` | Boolean allele-presence matrix, if saving is enabled |
| `muloc_resolution_pie.png` / `.pdf` | Coverage contributions along the selected path |

For Beam, the selected-position table also records `combination_score`, `search_method` and `beam_width`.

**Read the coverage and accuracy columns differently:**

- `new_class1_resolved` and `new_class0_spoiled` count additional positives and negatives covered at that step.
- `unresolved_class1` records positives remaining **after** that addition.
- `Avr_acc(%)`, `Acc_WT(%)` and `Acc_MUT(%)` are the individual marker accuracies supplied by AccuCalc, not the cumulative combination accuracy.
- Per-step contributions depend on which positions precede them. They are not estimates of unique biological effect size.

An accession predicted positive is labelled `resolved_class1` if its phenotype is 1, or `spoiled_class0` if its phenotype is 0. Remaining accessions are `unresolved_class1` or `correct_class0` respectively.

## Bootstrap support

Each replicate samples accessions **with replacement within each phenotype class**, preserving the original class sizes. The configured search is repeated on each resampled dataset. Repeated draws of the same accession count independently.

Candidate markers and class-1 allele assignments remain fixed: GAPIT and AccuCalc are not rerun. Bootstrap replicates currently run sequentially.

Additional outputs are:

| Output | Contents |
|---|---|
| `bootstrapping/marker_selection_frequency.csv` | Selection counts and frequencies for all candidate positions, including unselected positions |
| `muloc_bootstrap_support.png` / `.pdf` | Bootstrap support for positions selected in the full-data run |
| `bootstrap_genome.png` / `.pdf` | Selection frequencies across candidate genomic positions |

Support of `81/100` means that the position appeared in 81 of 100 bootstrap selections. It measures **selection stability**, not a probability of causality or a significance-test p-value. Frequencies need not sum to 1 because each replicate can select multiple positions. The genome plot's y-axis scales to the highest observed frequency.

The older `subsampling` option draws without replacement. Enable either subsampling or bootstrapping, not both. Empty selections produce tables but skip selection-specific plots.

## Optional full workflow

The repository can prepare MuLoC inputs from VCF files:

```text
VCF → regional HapMap → GAPIT association analysis → AccuCalc → MuLoC
```

Configure regions, phenotype files, accession mapping, GAPIT models and AccuCalc settings using [the full-workflow example](configs/example_pubescence_color.yaml). In addition to Python dependencies, this requires a working R/GAPIT installation compatible with the bundled wrapper.

```bash
python -m muloc.cli validate-config --config my_pipeline.yaml

python -m muloc.cli run \
  --config my_pipeline.yaml \
  --output-base results/full_workflow
```

Full-workflow outputs are placed under `MuLoC_results/<project name>/`, including a saved configuration and region-specific results. `validate-config` validates the full-workflow configuration; standalone settings are checked when `run-muloc` starts.

**Sample mapping matters:** the VCF-to-HapMap converter excludes blank or unmapped IDs and target accession IDs marked as duplicated in the mapping table. It does not merge multiple VCF samples belonging to one accession. Review these mappings before interpreting differences between panel sizes and the final MuLoC sample count.

## Scope and limitations

- MuLoC identifies explanatory combinations among the **provided candidates**; it cannot select a missing candidate.
- Its OR model represents alternative ways of covering the positive phenotype. It does not model every form of dominance, epistasis or quantitative effect.
- Several different combinations may explain the same accessions equally well. Exact recovery of one position is not guaranteed when equivalent alternatives exist.
- LD and population structure can influence selection. The core search does not perform LD pruning, PCA adjustment, causal inference or significance testing.
- Scores describe fit to the supplied accessions. Bootstrap support does not replace independent predictive validation.
- Runtime increases with the number of accessions, candidates, retained paths, search depth and resampling replicates. Start with a single run before a large bootstrap analysis.

## Development and references

```text
muloc/muloc_core/    Beam/Greedy search, scoring, sample statuses and resampling
muloc/io/            Input readers
muloc/plotting/      Result and bootstrap plots
muloc/steps/         Standalone stage and optional upstream workflow
muloc/wrappers/      R/GAPIT wrapper
muloc/external/      Bundled AccuCalc code and its licence
configs/            Configuration examples
```

Run the tests from the repository directory:

```bash
python -m pip install pytest
python -m pytest -q
```

When reporting an analysis, record the repository revision, configuration, input versions, phenotype coding, penalty, search width/depth and resampling seed. Cite the external tools actually used:

- **GAPIT:** Lipka et al. (2012), *Genome association and prediction integrated tool*. [Publication](https://doi.org/10.1093/bioinformatics/bts444).
- **AccuCalc:** [Publication](https://doi.org/10.3390/genes14010123); see the [bundled documentation](muloc/external/accucalc/README.md) and original licence.
