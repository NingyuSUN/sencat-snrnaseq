# Step 94 - The published lists WITHOUT refinement, scored with the original tools: Bioconductor AUCell on the
# log-normalised matrix, then the authors' own helper add_perClusterGAM_allcells_fit_refq_call() (mgcv GAM on
# log10 depth within cluster, 99th percentile of Day 0 within cluster). Gives (i) the R counterpart of
# 50_senescence_scores.py and (ii) a per-nucleus comparison of AUCell with the Python implementation in scoring.py.
# Usage: Rscript 94_r_unrefined_aucell.R <lung_seurat.rds> <input_dir> <authors_code_dir> <senMLall_mouse.txt> <out.csv.gz>
suppressPackageStartupMessages({library(Seurat); library(AUCell); library(Matrix); library(mgcv); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[3], "00_helpers.R"))
obj <- readRDS(args[1])
expr <- GetAssayData(obj, assay = "RNA", layer = "data")
sets <- list(SenCat_ML_all = intersect(read_gene_list(args[4]), rownames(expr)))
n_random <- length(list.files(args[2], pattern = "^random_genes_[0-9]+\\.txt$"))   # the lists written by 91_export_for_r.py
for (k in seq_len(n_random)) sets[[paste0("random", k)]] <- intersect(readLines(file.path(args[2], paste0("random_genes_", k, ".txt"))), rownames(expr))
print(lengths(sets))
blocks <- split(seq_len(ncol(expr)), ceiling(seq_len(ncol(expr)) / 5000L))   # AUCell ranks every nucleus independently
set.seed(123)
auc <- do.call(cbind, lapply(blocks, function(ii) {
  r <- AUCell_buildRankings(expr[, ii, drop = FALSE], plotStats = FALSE, verbose = FALSE)
  getAUC(AUCell_calcAUC(sets, r, verbose = FALSE))
}))
stopifnot(identical(colnames(auc), colnames(obj)))
keep <- c("orig.ident", "condition", "seurat_clusters", "nCount_RNA", "nFeature_RNA")
for (nm in names(sets)) {   # q_ref / min_cells_for_fit / min_ref_for_thr below = the values of config_doxo_example.yaml
  sc <- paste0("auc_", nm)
  obj[[sc]] <- as.numeric(auc[nm, ])
  obj <- add_perClusterGAM_allcells_fit_refq_call(seu = obj, score_col = sc, condition_col = "condition", ref_cond = "Day_0",
                                                  cluster_col = "seurat_clusters", depth_col = "nCount_RNA", q_ref = 0.99,
                                                  min_cells_for_fit = 50, min_ref_for_thr = 200)
  keep <- c(keep, sc, paste0(sc, "_resid_cluster"), paste0(sc, "_sen_call_refq_cl"))
}
out <- as.data.table(obj@meta.data[, keep], keep.rownames = "cell_barcode")
fwrite(out, args[5])
print(out[, lapply(.SD, function(v) round(100 * mean(v), 2)), by = condition, .SDcols = patterns("_sen_call_refq_cl$")][order(condition)])
cat("UNREFINED_DONE\n")
