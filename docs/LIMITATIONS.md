# Limitations & Methodological Scope

## Non-detection of a score trend does not prove senescent cells are absent

Finding no consistent time-course increase in the published `SenCat_ML_all` signature does not establish that senescent cells are absent after doxorubicin treatment. The lung time course ends at Day 6 (`D6`), before late structural remodelling may mature, and nuclear RNA capture of several canonical senescence or SASP transcripts is sparse in 3' snRNA-seq (*Cdkn2a*, *Il6*, and *Ccl2* did not meet the pseudobulk expression prefilter in any lung cell type). Separating bona fide in vivo cellular senescence from acute DNA-damage stress requires later time points alongside label-independent orthogonal readouts such as SA-β-gal activity, EdU proliferation arrest, or *p16*/*p21* reporter lineage tracing. [Lung summary](../results/summary.json) · [Kidney report](../results_kidney/README.md)

## Sequencing runs are partially confounded with post-treatment day

In both tissues, sequencing run boundaries align with post-treatment time points:

- **Lung (`GSE302792`, 15 libraries):** `D0` and `D1` were sequenced in run `SE9192`, whereas `D2`, `D4`, and `D6` were sequenced in run `SE9193`. Median UMI per library spans `264–2,003` (`411–2,003` across the 14 retained libraries after excluding outlier `D1_r3`, where `35.8%` of barcodes had fewer than 200 detected genes). Only the `D1 vs D0` contrast is strictly within-run.
- **Kidney (`GSE302792`, 18 libraries):** `D0–D4` were sequenced in run `SE9191` (median `1,897–4,352` UMI per library), whereas `D6` and `D12` were sequenced in run `SE9192` (median `1,012–1,661` UMI per library). Every `D6 vs D0` and `D12 vs D0` comparison therefore crosses sequencing runs, and apparent shifts in proximal-tubule versus endothelial nuclear fractions between `D4` and `D6` coincide with the run transition and loading depth change. [Lung QC table](../results/qc/sample_qc_summary.tsv) · [Kidney QC table](../results_kidney/qc/sample_qc_summary.tsv)

## Library pooling and biological sample size

Each 10x Chromium GEM-X 3' v4 library pools nuclei from 3 male C57BL/6 mice (`n = 3` libraries per day, `n = 2` at lung `D1` after `D1_r3` exclusion). Treating the library as the unit of replication via pseudobulk `PyDESeq2` and library-mean trend tests avoids single-nucleus pseudoreplication, but `n = 2–3` libraries per time point limits statistical power for modest cell-type-specific changes. [Pipeline design](../code/README.md)

## Filtered-only public matrices and ambient RNA contamination

Public GEO records for `GSE302792` provide Cell Ranger filtered feature-barcode matrices rather than raw unfiltered droplet matrices, so empty-droplet decontamination tools (such as CellBender or SoupX) were not applied. Instead, every significant pseudobulk DEG (`BH padj < 0.05`, `|log2FC| >= 0.585`) that is a top-100 marker of another cell type (and not of the tested cell type) is explicitly flagged as indistinguishable from ambient background (`44.1%` of significant DEGs in lung; `29.6%` overall and `50.5%` of `D12`-upregulated DEGs in kidney, where abundant proximal-tubule and thick-ascending-limb transcripts appear across clusters). [Lung flagged DEGs](../results/deg/deg_significant_flagged.tsv.gz) · [Kidney flagged DEGs](../results_kidney/deg/deg_significant_flagged.tsv.gz)

## Scope of the original R workflow audit

Steps `90–95` execute the original `02_senescence_classification.R` script and `config_doxo_example.yaml` from Zenodo (`10.5281/zenodo.19203645`, verified by SHA-256 in `SHA256SUMS`) on this repository's QC-retained nuclei and frozen annotations, alongside a coarse `Leiden 0.3` sensitivity run. To run within standard server memory without altering statistical quantities, AUCell is evaluated in 5,000-nucleus chunks (an exact per-nucleus operation), `cv.glmnet` folds are evaluated in parallel after deterministic fold assignment, and intermediate `saveRDS` serialization of the full Seurat object is omitted. Numerical values therefore test the methodological specificity of label-supervised signature refinement on these data rather than reproducing the exact cell counts of the original manuscript's preprocessing pipeline. [Lung R audit](../results/r_check/summary.json) · [Kidney R audit](../results_kidney/r_check/summary.json)
