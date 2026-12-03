# Kidney time course (GSE302792, D0-D12)

Kidney arm of the same doxorubicin experiment, analysed with the same pipeline (`SC_TISSUE=kidney`). All numbers below come from `summary.json`
(written by `code/70_summary_numbers.py`) and `r_check/summary.json` (written by `code/95_r_check_summary.py`).
Figures are in `../figures_kidney/`.

## Data and QC

- 18 libraries: D0, D1, D2, D4, D6, D12 after one dose of doxorubicin, 3 libraries per day (GSM9111294-GSM9111311),
  GEO filtered matrices, downloaded with `code/01b_download_geo_kidney.sh` (receipt in `data/geo/download_receipt.tsv`).
- 216,423 barcodes -> 181,879 nuclei after per-library QC (same rules as lung: MAD-based depth limits, mito <= 1%,
  Scrublet) -> **161,832 nuclei, 22 cell types** after annotation. No library was removed: the shallowest, D6_r2
  (median 1,012 UMI), has almost no nuclei below 200 genes, unlike lung D1_r3; the paper also kept all kidney libraries.
- 30 Leiden clusters (resolution 1.0, frozen in `code/frozen/kidney/`). Four clusters were dropped: three multiplet
  clusters (11,035 nuclei; median UMI 6,600-8,692, top Scrublet scores, markers of two segments at once) and one
  low-information cluster (9,012 nuclei; median 670 UMI, highest mito fraction). The annotation and the evidence for every
  cluster are in `code/annotation_kidney.py`; 79/79 named marker genes are supported (`annotation/celltype_marker_evidence.tsv`).
- **Sequencing run is confounded with day.** D0-D4 were sequenced in run SE9191 (median 1,897-4,352 UMI per library,
  5,196-9,327 nuclei kept), D6-D12 in run SE9192 (median 1,012-1,661 UMI, 4,325-24,159 nuclei). Every D6 or D12 vs D0
  contrast therefore also compares two runs. Kidney ambient RNA is high: PT and TAL transcripts (Slc34a1, Slc12a1, Lrp2)
  are detected in 30-50% of nuclei of every cluster.

## Findings

1. **Composition.** PT S1/S2/S3 rise and endothelial, fibroblast, immune, podocyte and parietal cells fall over time
   (PT S2 14.4% -> 27.2% of nuclei at D12, FDR 0.023; endothelial 13.4% -> 6.0%, FDR 0.003; library-level trend test).
   Because the step happens exactly where the sequencing run changes (D4 -> D6), this may be partly technical (different
   capture of cell types at different loading and depth). It should not be read as tissue remodelling without
   orthogonal evidence.
2. **The p53 response is again the robust signal, and it fades by D12.** A 24-gene p53-target set is significantly
   positive in pseudobulk GSEA in 17/17 testable cell types at D1, 16/17 at D2, 15/17 at D4, 14/17 at D6 and 3/17 at D12,
   and never significantly negative. Cdkn1a (p21) is up in 11/11 testable cell types at D1-D6 (median log2FC 2.5)
   but only 0.5 at D12, with no significant cell type.
3. **No consistent rise of the published SenCat score.** In GSEA the SenCat ML all list is significantly positive in 1/103
   tests (2 negative). The depth-adjusted single-nucleus score calls D0 1.0% / D1 3.3% / D2 0.4% / D4 1.3% / D6 4.2% /
   D12 1.4% of nuclei (trend p = 0.82). The D1 and D6 means are driven by single libraries (D1_r1 7.1%, D6_r2 8.8%,
   the shallowest library), while the three D0 libraries already span 0.5-1.8%. Thinning every nucleus to 500 UMI gives
   1.0 / 1.9 / 0.6 / 1.4 / 3.4 / 1.2% (trend p = 0.64). Before adjustment the score correlates with depth
   (Spearman rho 0.44 overall, 0.04-0.83 by cell type); after adjustment rho is 0.0.
   Other senescence lists disagree with each other at D12 (SenePy 10/21 cell types positive, SenSig 6 positive / 4 negative,
   SenMayo 1/21), and half of the D12-up DEGs (1,542/3,051) are top markers of another cell type, i.e. indistinguishable
   from ambient RNA. The D12 contrast also crosses sequencing runs.
4. **The authors' label-supervised refinement is not specific to senescence (same conclusion as lung).** Running the
   authors' `02_senescence_classification.R` unchanged (config as published, reference D0):

   | % nuclei called "Senescent" | D0 | D1 | D2 | D4 | D6 | D12 | CV AUC |
   |---|---|---|---|---|---|---|---|
   | SenCat list, reference D0 (published setting) | 1.1 | 8.8 | 5.9 | 14.0 | 20.0 | 6.2 | 0.76 |
   | 5 detection-matched random lists, reference D0 (mean) | 1.1 | 6.2 | 8.4 | 14.0 | 15.8 | 6.9 | 0.75-0.77 |
   | SenCat list, reference D12 ("mirror") | 2.8 | 8.6 | 5.2 | 15.4 | 13.1 | 1.0 | 0.82 |
   | SenCat list, unrefined (AUCell + GAM, reference D0) | 1.0 | 3.5 | 0.4 | 1.4 | 4.6 | 1.7 | - |

   Random genes give the same rise and the same cross-validated AUC as the SenCat list. Declaring D12 the reference
   simply moves the "senescent" excess to the other days. With 3 libraries from 3 different days as the "reference"
   (3 permutations), the reference stays at about 1.1% while the other libraries reach a mean of 3.3 / 4.5 / 7.1%
   (maximum 7.7 / 15.6 / 20.4%). The refinement therefore learns whatever separates the reference libraries from the rest:
   day, sequencing run or depth. The independent Python re-implementation (`55_refinement_circularity_check.py`) gives the
   same pattern (reference D0: D6 9.0%; random: D6 13.4%; mirror: D1 9.5%, D4 12.7%). Bioconductor AUCell and the
   Python AUCell agree per nucleus (Pearson 0.96, 98.9% identical calls).

As with lung, none of this shows that senescent cells are absent. It shows that in these data a time trend of the
SenCat score cannot be separated from depth, sequencing run and library effects. Direct assays (SA-beta-gal, EdU,
p16/p21 reporters) would be needed to settle the question.

## Fixes made while running the kidney arm

- `code/93_run_authors_workflow.sh`: `TISSUE` was not exported to the parallel `xargs` workers, so every R run looked for
  `_seurat.rds` and failed (`export ROOT W TISSUE`).
- `code/92_build_seurat.R`: the condition factor levels were hard-coded to Day_0-Day_6, so every D12 nucleus got condition
  `NA`. The levels are now taken from the data, and the script stops if any condition is `NA`. All kidney R runs were
  repeated after this fix (the invalid first runs were discarded). Lung results are unchanged: its levels were already correct.
- `code/11_qc_plots.py`: the per-sample QC subplot grid (`qc2_umi_histograms.png`, `qc3_complexity.png`) was originally fixed at
  `3 x 5` (15 panels, truncating `D12_r1..D12_r3` in the committed kidney PNGs); it now computes `ceil(len(samples) / 5)` rows
  and hides unused trailing panels. Regenerating `figures_kidney/qc2_umi_histograms.png` and `figures_kidney/qc3_complexity.png`
  requires rerunning `SC_TISSUE=kidney bash code/run_steps.sh 10_qc.py 11_qc_plots.py` because `qc/cell_metrics_prefilter.tsv.gz`
  (> 5 MB) is not tracked in git (`NOT_TRACKED_large_files.tsv`).

## Files

Small tables are tracked here. Per-nucleus tables, `.h5ad` and `.rds` objects (about 17 GB) stay on the compute server
and are listed in `NOT_TRACKED_large_files.tsv`; rerun the pipeline to recreate them.
