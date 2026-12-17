# SenCat snRNA-seq analysis workflows

This repository contains generic code for single-nucleus RNA-seq (snRNA-seq) preprocessing, senescence classification, and downstream pathway/signature analysis inspired by the workflows used in the SenCat study.

The goal of this upload is to provide a reusable framework that can be adapted to other snRNA-seq datasets, rather than a dataset-locked reproduction of every preprocessing choice used in a specific study.

## Repository structure

- `snRNAseq/`: reusable workflows for preprocessing, senescence classification, and downstream pathway/signature analysis
- `resources/signatures/`: external signature files used by the workflows

## Workflow overview

The snRNA-seq workflow is organized into three scripts:

1. `01_preprocess_qc_doublets_integration.R`  
   Generic preprocessing workflow for Seurat-based snRNA-seq analysis. It reads count matrices from sample-specific directories, performs depth-aware QC, removes doublets with `scDblFinder`, merges samples, and runs normalization, dimensionality reduction, clustering, and UMAP generation.

2. `02_senescence_classification.R`  
   Refines a starting senescence signature using an elastic-net classifier, computes AUCell scores, adjusts for depth using per-cluster GAM residualization, and assigns senescent vs non-senescent calls relative to a user-defined reference condition.

3. `03_feature_set_delta_analysis.R`  
   Computes per-cell AUCell scores for pathway or signature collections and compares senescent and non-senescent cells using matched per-sample deltas and limma-based testing.

## Important note about generality

These scripts are intended as a **generic analysis framework**. Depending on the structure of a given dataset, users may wish to adapt upstream preprocessing steps such as:

- input import format
- metadata cleaning
- genotype or age filtering
- protein-coding filtering
- downsampling
- batch or covariate integration choices
- sex-specific or subgroup-specific downstream analyses

The example configuration files included here reflect use cases similar to those used in our analyses, but they should be considered **editable templates**, not fixed requirements.

## Inputs

### Sample sheet

The preprocessing script expects a CSV file with at least the following columns:

- `sample_id`
- `path`
- `condition`

Optional:

- `exclude`

A generic template is provided in `snRNAseq/sample_sheet_template.csv`.

### Config files

Two example YAML config files are included:

- `config_doxo_example.yaml`
- `config_aging_example.yaml`

These define analysis settings such as:

- reference condition
- condition ordering
- clustering parameters
- signature file paths
- feature-set analysis mode
- plotting preferences

Users should edit these files as needed for their own datasets.

## Example usage

### Generic preprocessing

```bash
Rscript snRNAseq/01_preprocess_qc_doublets_integration.R \
  snRNAseq/config_aging_example.yaml \
  path/to/my_sample_sheet.csv \
  results/example_preprocessing
```

### Generic senescence classification

```bash
Rscript snRNAseq/02_senescence_classification.R \
  snRNAseq/config_aging_example.yaml \
  results/example_preprocessing/all_samples_clustered_umap.rds \
  results/example_senescence
```

### Generic pathway or signature analysis

```bash
Rscript snRNAseq/03_feature_set_delta_analysis.R \
  snRNAseq/config_aging_example.yaml \
  results/example_senescence/object_with_senescence_calls.rds \
  results/example_feature_sets
```

## Pathway analysis vs signature benchmarking

The same `03_feature_set_delta_analysis.R` script supports both types of downstream analysis.

### Hallmark pathway analysis

```yaml
feature_set_mode: hallmark
```

### Signature benchmarking

Edit the config and use:

```yaml
feature_set_mode: custom
feature_set_file: ../resources/signatures/benchmark_signatures.gmt
feature_set_prefix: SIG
feature_set_collection_name: benchmark_signatures
```

## External resources

The workflows expect at least the following external files:

- `resources/signatures/senMLall_mouse.txt`
- `resources/signatures/benchmark_signatures.gmt`

### `senMLall_mouse.txt`

A plain text file with one gene symbol per line.

### `benchmark_signatures.gmt`

A GMT file with one signature per line:

- first column: signature name
- second column: description
- remaining columns: gene symbols

## Software requirements

The scripts require R and the following packages:

- Seurat
- SeuratObject
- Matrix
- dplyr
- tibble
- ggplot2
- SingleCellExperiment
- scDblFinder
- harmony
- glmnet
- AUCell
- mgcv
- limma
- msigdbr
- yaml
- tidyr
- purrr
- stringr
- forcats
- rlang

## Notes

- The workflows are dataset-agnostic and rely on the config file and sample sheet to define the reference condition, condition ordering, and selected group for plotting.
- Sample inclusion or exclusion decisions can be encoded in the sample sheet.
- The example configs mirror analysis settings similar to those used in our work, but users should adapt them to their own study design.
- The repository includes generic implementations of the senescence scoring, pathway analysis, and signature benchmarking logic used in the manuscript.