# ============================================================
# Generic senescence classification workflow
#
# Usage:
#   Rscript 02_senescence_classification.R config.yaml input_object.rds out_dir
# ============================================================

script_dir <- {
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(file_arg) > 0) {
    dirname(normalizePath(sub("^--file=", "", file_arg[1])))
  } else {
    getwd()
  }
}

source(file.path(script_dir, "00_helpers.R"))

require_packages(c(
  "yaml", "Seurat", "SeuratObject", "glmnet", "Matrix", "dplyr",
  "tibble", "purrr", "ggplot2", "AUCell", "mgcv"
))

suppressPackageStartupMessages({
  library(Seurat)
  library(glmnet)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(AUCell)
  library(mgcv)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 02_senescence_classification.R config.yaml input_object.rds out_dir", call. = FALSE)
}

config_file <- resolve_path(args[1], mustWork = TRUE)
input_rds <- resolve_path(args[2], mustWork = TRUE)
out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- read_config(config_file)
obj <- readRDS(input_rds)

write_session_info(file.path(out_dir, "sessionInfo_senescence_classification.txt"))

assay_use <- cfg_get(cfg, "assay_use", "RNA")
condition_col <- cfg_get(cfg, "condition_col", "condition")
cluster_col <- cfg_get(cfg, "cluster_col", "seurat_clusters")
ref_cond <- cfg_get(cfg, "ref_cond", required = TRUE)
cond_keep <- cfg_get(cfg, "cond_keep", NULL)
condition_order <- cfg_get(cfg, "condition_order", NULL)
signature_file <- resolve_path(cfg_get(cfg, "senescence_signature_file", required = TRUE), base_file = config_file, mustWork = TRUE)

FORCED_FRAC_REF <- cfg_get(cfg, "forced_frac_ref", 0.005)
REF_WEIGHT <- cfg_get(cfg, "ref_weight", 0.1)
N_FOLDS <- cfg_get(cfg, "glmnet_nfolds", 10)
ALPHA_EN <- cfg_get(cfg, "glmnet_alpha", 0.8)
PARALLEL_GLMNET <- cfg_get(cfg, "glmnet_parallel", FALSE)
TOP_K <- cfg_get(cfg, "top_k", 400)
MIN_DET <- cfg_get(cfg, "min_det", 0.02)
W_DET <- cfg_get(cfg, "w_det", 0.5)
q_ref <- cfg_get(cfg, "ref_q", 0.99)
depth_col <- cfg_get(cfg, "depth_col", "nCount_RNA")
min_cells_for_fit <- cfg_get(cfg, "min_cells_for_fit", 50)
min_ref_for_thr <- cfg_get(cfg, "min_ref_for_thr", 200)

DefaultAssay(obj) <- assay_use

if (!all(c(condition_col, cluster_col) %in% colnames(obj@meta.data))) {
  stop("Missing required metadata columns: ", paste(c(condition_col, cluster_col), collapse = ", "), call. = FALSE)
}

if (!is.null(cond_keep)) {
  cond_keep <- as.character(unlist(cond_keep))
  keep_cells <- rownames(obj@meta.data)[as.character(obj@meta.data[[condition_col]]) %in% cond_keep]
  obj_use <- subset(obj, cells = keep_cells)
} else {
  obj_use <- obj
}

DefaultAssay(obj_use) <- assay_use

expr_layer <- get_layer_safe(obj_use, assay_use, preferred = c("data"))
count_layer <- get_layer_safe(obj_use, assay_use, preferred = c("counts", "data"))

expr_matrix <- GetAssayData(obj_use, assay = assay_use, layer = expr_layer)
counts_matrix <- GetAssayData(obj_use, assay = assay_use, layer = count_layer)

senMLall <- read_gene_list(signature_file)
senMLall_i <- intersect(senMLall, rownames(expr_matrix))
if (length(senMLall_i) < 10) stop("Initial senescence signature too small after intersection.", call. = FALSE)

cat("Starting signature size after intersection:", length(senMLall_i), "\n")

meta_use <- obj_use@meta.data
meta_use$cl_tmp <- as.character(meta_use[[cluster_col]])
meta_use$cond_tmp <- as.character(meta_use[[condition_col]])
clusters <- sort(unique(meta_use$cl_tmp))

genes_up_in_ref_all_clusters <- vector("list", length(clusters))
names(genes_up_in_ref_all_clusters) <- clusters

for (cl in clusters) {
  message("Processing cluster ", cl)
  
  cells_cl <- rownames(meta_use)[meta_use$cl_tmp == cl]
  if (length(cells_cl) < 50) next
  
  cl_subset <- subset(obj_use, cells = cells_cl)
  
  cl_subset$condition2 <- ifelse(
    as.character(cl_subset[[condition_col]][, 1]) == ref_cond,
    ref_cond,
    "Rest"
  )
  
  Idents(cl_subset) <- "condition2"
  
  if (sum(Idents(cl_subset) == ref_cond) < 20 || sum(Idents(cl_subset) == "Rest") < 20) next
  
  markers <- tryCatch(
    run_findmarkers_safe(cl_subset, ident.1 = ref_cond, ident.2 = "Rest", features = senMLall_i, assay_use = assay_use),
    error = function(e) {
      message("FindMarkers failed for cluster ", cl, ": ", conditionMessage(e))
      NULL
    }
  )
  
  if (!is.null(markers) && nrow(markers) > 0) {
    pcol <- if ("p_val_adj" %in% colnames(markers)) "p_val_adj" else "p_val"
    up_genes <- rownames(markers[markers[[pcol]] < 0.05 & markers$avg_log2FC > 0, , drop = FALSE])
    genes_up_in_ref_all_clusters[[cl]] <- up_genes
  }
}

genes_to_exclude <- unique(unlist(genes_up_in_ref_all_clusters, use.names = FALSE))
sen_filtered <- setdiff(senMLall_i, genes_to_exclude)

det_all <- Matrix::rowMeans(counts_matrix[sen_filtered, , drop = FALSE] > 0)
min_cells <- max(30, round(0.001 * ncol(counts_matrix)))
keep_det <- names(det_all)[(det_all * ncol(counts_matrix)) >= min_cells]
sen_filtered <- intersect(sen_filtered, keep_det)

cat("Excluded reference-up genes:", length(genes_to_exclude), "\n")
cat("After detectability prefilter:", length(sen_filtered), "\n")

meta <- obj_use@meta.data
cond_vec <- as.character(meta[[condition_col]])
meta$binary_label <- ifelse(cond_vec == ref_cond, 0L, 1L)

ref_cells <- rownames(meta)[cond_vec == ref_cond]
if (length(ref_cells) == 0) stop("No cells found for reference condition: ", ref_cond, call. = FALSE)

set.seed(42)
n_inject <- max(1, round(FORCED_FRAC_REF * length(ref_cells)))
forced_pos_cells <- sample(ref_cells, n_inject)
meta[forced_pos_cells, "binary_label"] <- 1L

expr_filtered <- expr_matrix[sen_filtered, , drop = FALSE]
x <- Matrix::t(expr_filtered)
x <- x[rownames(meta), , drop = FALSE]
y <- meta$binary_label

weights <- rep(1, length(y))
weights[cond_vec == ref_cond] <- REF_WEIGHT

cvfit <- cv.glmnet(
  x = x,
  y = y,
  alpha = ALPHA_EN,
  family = "binomial",
  weights = weights,
  type.measure = "auc",
  parallel = PARALLEL_GLMNET,
  nfolds = N_FOLDS
)

best_lambda <- cvfit$lambda.1se

coefs <- coef(cvfit, s = best_lambda)
coefs_df <- data.frame(
  gene = rownames(coefs),
  coef = as.numeric(coefs),
  stringsAsFactors = FALSE
)

coefs_df <- coefs_df[coefs_df$gene != "(Intercept)" & coefs_df$coef > 0, , drop = FALSE]
coefs_df <- coefs_df[coefs_df$gene %in% sen_filtered, , drop = FALSE]
coefs_df <- coefs_df[order(coefs_df$coef, decreasing = TRUE), , drop = FALSE]

det <- Matrix::rowMeans(expr_matrix[coefs_df$gene, , drop = FALSE] > 0)
coefs_df$det <- as.numeric(det)

coefs_df2 <- coefs_df[coefs_df$det >= MIN_DET, , drop = FALSE]
if (nrow(coefs_df2) < TOP_K) {
  MIN_DET2 <- max(0.01, MIN_DET / 2)
  coefs_df2 <- coefs_df[coefs_df$det >= MIN_DET2, , drop = FALSE]
}

coefs_df2$rank_score <- as.numeric(scale(coefs_df2$coef)) + W_DET * as.numeric(scale(coefs_df2$det))
coefs_df2 <- coefs_df2[order(coefs_df2$rank_score, decreasing = TRUE), , drop = FALSE]

keep_n <- min(TOP_K, nrow(coefs_df2))
sen_refined <- coefs_df2$gene[seq_len(keep_n)]

if (length(sen_refined) < 10) stop("Refined signature too small.", call. = FALSE)

write.csv(data.frame(gene = sen_refined), file.path(out_dir, "senescence_signature_refined.csv"), row.names = FALSE)
write.csv(coefs_df2, file.path(out_dir, "glmnet_refined_coefficients.csv"), row.names = FALSE)

rankings_all <- AUCell_buildRankings(expr_matrix, plotStats = FALSE)
auc_all <- AUCell_calcAUC(list(sen_refined = sen_refined), rankings_all)
obj_use$Senescence_AUCell_refined <- as.numeric(getAUC(auc_all)["sen_refined", ])

obj_use <- add_perClusterGAM_allcells_fit_refq_call(
  seu = obj_use,
  score_col = "Senescence_AUCell_refined",
  condition_col = condition_col,
  ref_cond = ref_cond,
  cluster_col = cluster_col,
  depth_col = depth_col,
  q_ref = q_ref,
  min_cells_for_fit = min_cells_for_fit,
  min_ref_for_thr = min_ref_for_thr
)

final_call_col <- "Senescence_AUCell_refined_sen_call_refq_cl"
obj_use$sen_final <- factor(
  ifelse(obj_use[[final_call_col]][, 1], "Senescent", "Non-senescent"),
  levels = c("Non-senescent", "Senescent")
)

obj_use@misc$senescence <- list(
  signature_initial_size = length(senMLall_i),
  genes_excluded_ref_up = genes_to_exclude,
  signature_filtered = sen_filtered,
  signature_refined = sen_refined,
  glmnet_settings = list(
    alpha = ALPHA_EN,
    nfolds = N_FOLDS,
    forced_frac_ref = FORCED_FRAC_REF,
    ref_weight = REF_WEIGHT,
    lambda_1se = best_lambda,
    parallel = PARALLEL_GLMNET,
    top_k = TOP_K,
    min_det = MIN_DET,
    w_det = W_DET
  )
)

summary_condition <- obj_use@meta.data %>%
  transmute(
    condition = as.character(.data[[condition_col]]),
    sen = (sen_final == "Senescent")
  ) %>%
  group_by(condition) %>%
  summarise(
    total_cells = n(),
    senescent_cells = sum(sen, na.rm = TRUE),
    percent_senescent = round(100 * senescent_cells / total_cells, 2),
    .groups = "drop"
  )

if (!is.null(condition_order)) {
  summary_condition$condition <- factor(summary_condition$condition, levels = condition_order)
}

summary_cluster_condition <- obj_use@meta.data %>%
  transmute(
    cluster = factor(.data[[cluster_col]]),
    condition = as.character(.data[[condition_col]]),
    sen = (sen_final == "Senescent")
  ) %>%
  group_by(cluster, condition) %>%
  summarise(
    total_cells = n(),
    senescent_cells = sum(sen, na.rm = TRUE),
    percent_senescent = round(100 * senescent_cells / total_cells, 2),
    .groups = "drop"
  )

if (!is.null(condition_order)) {
  summary_cluster_condition$condition <- factor(summary_cluster_condition$condition, levels = condition_order)
}

write.csv(summary_condition, file.path(out_dir, "senescence_summary_by_condition.csv"), row.names = FALSE)
write.csv(summary_cluster_condition, file.path(out_dir, "senescence_summary_by_cluster_condition.csv"), row.names = FALSE)

if ("umap" %in% names(obj_use@reductions)) {
  p1 <- FeaturePlot(
    obj_use,
    features = "Senescence_AUCell_refined_resid_cluster",
    split.by = condition_col,
    pt.size = 0.2
  )
  save_plot(p1, file.path(out_dir, "featureplot_residual_score_by_condition.pdf"), 14, 6)
  
  p2 <- DimPlot(
    obj_use,
    group.by = "sen_final",
    split.by = condition_col,
    cols = c("lightgrey", "red3"),
    pt.size = 0.2,
    raster = FALSE
  ) + ggtitle("Senescent cells by condition")
  save_plot(p2, file.path(out_dir, "umap_senescent_calls_by_condition.pdf"), 14, 6)
}

p_density <- ggplot(
  obj_use@meta.data,
  aes(x = .data[["Senescence_AUCell_refined_resid_cluster"]], fill = .data[[condition_col]])
) +
  geom_density(alpha = 0.3) +
  theme_minimal() +
  labs(
    title = "Refined senescence AUCell residual score by condition",
    x = "Residual AUCell score",
    y = "Density",
    fill = condition_col
  )
save_plot(p_density, file.path(out_dir, "density_residual_score_by_condition.pdf"), 8, 5)

p_bar <- ggplot(summary_cluster_condition, aes(x = cluster, y = percent_senescent, fill = condition)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(x = "Cluster", y = "% senescent", title = "Senescent cells per cluster and condition")
save_plot(p_bar, file.path(out_dir, "barplot_percent_senescent_by_cluster_condition.pdf"), 10, 6)

p_heat <- ggplot(summary_cluster_condition, aes(x = condition, y = cluster, fill = percent_senescent)) +
  geom_tile() +
  theme_minimal() +
  labs(
    x = "Condition",
    y = "Cluster",
    fill = "% senescent",
    title = "Senescence heatmap (cluster × condition)"
  )
save_plot(p_heat, file.path(out_dir, "heatmap_percent_senescent_by_cluster_condition.pdf"), 7, 6)

meta_out <- obj_use@meta.data
meta_out$cell_barcode <- rownames(meta_out)
write.csv(meta_out, file.path(out_dir, "cell_metadata_with_senescence_calls.csv"), row.names = FALSE)

saveRDS(obj_use, file.path(out_dir, "object_with_senescence_calls.rds"))

message("Done: senescence classification outputs written to ", normalizePath(out_dir, mustWork = TRUE))