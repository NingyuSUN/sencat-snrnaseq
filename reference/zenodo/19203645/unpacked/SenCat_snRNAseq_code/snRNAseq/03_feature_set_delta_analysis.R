# ============================================================
# Generic feature-set delta analysis
# Supports:
#   - hallmark pathway analysis via msigdbr
#   - custom signature benchmarking via GMT/RDS/CSV/TSV
#
# Usage:
#   Rscript 03_feature_set_delta_analysis.R config.yaml input_object.rds out_dir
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
  "yaml", "Seurat", "Matrix", "dplyr", "tibble", "purrr", "stringr",
  "tidyr", "ggplot2", "AUCell", "msigdbr", "limma", "forcats", "rlang"
))

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(purrr)
  library(stringr)
  library(tidyr)
  library(ggplot2)
  library(forcats)
  library(AUCell)
  library(msigdbr)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 03_feature_set_delta_analysis.R config.yaml input_object.rds out_dir", call. = FALSE)
}

config_file <- resolve_path(args[1], mustWork = TRUE)
input_rds <- resolve_path(args[2], mustWork = TRUE)
out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- read_config(config_file)
obj <- readRDS(input_rds)

write_session_info(file.path(out_dir, "sessionInfo_feature_set_delta.txt"))

assay_use <- cfg_get(cfg, "assay_use", "RNA")
layer_use <- cfg_get(cfg, "feature_set_layer", "data")
cluster_col <- cfg_get(cfg, "cluster_col", "seurat_clusters")
condition_col <- cfg_get(cfg, "condition_col", "condition")
sample_col <- cfg_get(cfg, "sample_col", "orig.ident")
sen_col <- cfg_get(cfg, "sen_col", "sen_final")
depth_col <- cfg_get(cfg, "depth_col", "nCount_RNA")
group_show <- cfg_get(cfg, "group_show", NULL)

min_cells_per_group_per_sample <- cfg_get(cfg, "min_cells_per_group_per_sample", 10)
min_samples_per_test <- cfg_get(cfg, "min_samples_per_test", 2)
adjust_depth_in_limma <- cfg_get(cfg, "adjust_depth_in_limma", FALSE)
match_caliper_log10 <- coerce_numeric_or_inf(cfg_get(cfg, "match_caliper_log10", Inf), default = Inf)

feature_set_mode <- tolower(cfg_get(cfg, "feature_set_mode", "hallmark"))
feature_set_prefix <- cfg_get(cfg, "feature_set_prefix", "FS")
feature_set_collection_name <- cfg_get(cfg, "feature_set_collection_name", feature_set_mode)

DefaultAssay(obj) <- assay_use
expr <- GetAssayData(obj, assay = assay_use, layer = get_layer_safe(obj, assay_use, preferred = c(layer_use, "data")))

if (feature_set_mode == "hallmark") {
  msig_species <- cfg_get(cfg, "msig_species", "Mus musculus")
  msig_db_species <- cfg_get(cfg, "msig_db_species", NULL)
  hallmark_sets <- cfg_get(cfg, "hallmark_sets", NULL)
  
  msig_all <- if (!is.null(msig_db_species)) {
    msigdbr(species = msig_species, db_species = msig_db_species)
  } else {
    msigdbr(species = msig_species)
  }
  
  col_collection <- intersect(c("gs_collection", "gs_cat", "category", "collection"), colnames(msig_all))[1]
  avail <- sort(unique(msig_all[[col_collection]]))
  hall_code <- if ("MH" %in% avail) "MH" else if ("H" %in% avail) "H" else NA_character_
  
  if (is.na(hall_code)) stop("Could not identify Hallmark collection in msigdbr output.", call. = FALSE)
  
  msig_H <- msig_all %>%
    filter(.data[[col_collection]] == hall_code) %>%
    select(gs_name, gene_symbol) %>%
    distinct()
  
  pathways <- split(msig_H$gene_symbol, msig_H$gs_name)
  
  if (!is.null(hallmark_sets)) {
    hallmark_map <- unlist(hallmark_sets)
    display_names <- names(hallmark_map)
    set_names <- as.character(hallmark_map)
    set_names <- set_names[set_names %in% names(pathways)]
    pathways <- pathways[set_names]
    names(pathways) <- display_names[match(set_names, as.character(hallmark_map))]
  }
} else {
  feature_set_file <- resolve_path(cfg_get(cfg, "feature_set_file", required = TRUE), base_file = config_file, mustWork = TRUE)
  pathways <- read_gene_sets(feature_set_file)
}

pathways <- lapply(pathways, function(gs) intersect(gs, rownames(expr)))
pathways <- pathways[lengths(pathways) >= 10]
if (length(pathways) == 0) stop("No feature sets remained after gene intersection.", call. = FALSE)

rankings <- AUCell_buildRankings(expr, plotStats = FALSE)
auc <- AUCell_calcAUC(pathways, rankings, verbose = FALSE)
auc_mat <- t(getAUC(auc))

score_cols <- paste0(feature_set_prefix, "_", make.names(colnames(auc_mat)))
names(score_cols) <- colnames(auc_mat)

for (nm in colnames(auc_mat)) {
  obj[[score_cols[[nm]]]] <- auc_mat[, nm]
}

md <- obj@meta.data %>%
  mutate(
    .cell = rownames(.),
    cluster = as.character(.data[[cluster_col]]),
    condition = as.character(.data[[condition_col]]),
    sample = as.character(.data[[sample_col]]),
    sen = as.character(.data[[sen_col]]),
    log10nCount = log10(as.numeric(.data[[depth_col]]) + 1)
  )

stopifnot(all(c("Senescent", "Non-senescent") %in% unique(md$sen)))

empty_delta_tbl <- tibble(
  feature = character(),
  feature_display = character(),
  n_sen = integer(),
  n_non = integer(),
  mean_sen = double(),
  mean_non = double(),
  d_log10nCount = double(),
  delta = double()
)

feature_display_vec <- names(score_cols)
feature_col_vec <- unname(score_cols)

delta_long <- md %>%
  select(.cell, cluster, condition, sample, sen, log10nCount, all_of(feature_col_vec)) %>%
  group_by(cluster, condition, sample) %>%
  group_modify(~{
    df <- .x
    
    m <- match_depth_opt1d(
      df,
      min_per_group = min_cells_per_group_per_sample,
      caliper = match_caliper_log10
    )
    
    if (is.null(m)) return(empty_delta_tbl[0, ])
    
    idx_s <- match(m$sen, df$.cell)
    idx_n <- match(m$non, df$.cell)
    
    if (length(idx_s) < min_cells_per_group_per_sample || length(idx_n) < min_cells_per_group_per_sample) {
      return(empty_delta_tbl[0, ])
    }
    
    sen_mat <- as.matrix(df[idx_s, feature_col_vec, drop = FALSE])
    non_mat <- as.matrix(df[idx_n, feature_col_vec, drop = FALSE])
    
    mean_sen <- colMeans(sen_mat, na.rm = TRUE)
    mean_non <- colMeans(non_mat, na.rm = TRUE)
    
    tibble(
      feature = feature_col_vec,
      feature_display = feature_display_vec,
      n_sen = length(idx_s),
      n_non = length(idx_n),
      mean_sen = as.numeric(mean_sen),
      mean_non = as.numeric(mean_non),
      d_log10nCount = m$d_log10nCount,
      delta = as.numeric(mean_sen - mean_non)
    )
  }) %>%
  ungroup()

write.csv(
  delta_long,
  file.path(out_dir, paste0(feature_set_collection_name, "_delta_long_by_sample_cluster_condition.csv")),
  row.names = FALSE
)

results <- delta_long %>%
  group_by(cluster, condition) %>%
  group_modify(~{
    out <- run_limma_delta(
      .x,
      feature_col = "feature_display",
      value_col = "delta",
      covar_col = "d_log10nCount",
      min_samples = min_samples_per_test,
      require_complete = FALSE,
      adjust_depth = adjust_depth_in_limma
    )
    if (nrow(out) == 0) return(tibble())
    out
  }) %>%
  ungroup()

write.csv(
  results,
  file.path(out_dir, paste0(feature_set_collection_name, "_limma_delta_by_cluster_condition.csv")),
  row.names = FALSE
)

if (is.null(group_show)) {
  group_show <- tail(sort(unique(results$condition)), 1)
}

res_show <- results %>%
  filter(condition == group_show) %>%
  mutate(feature_display = factor(feature_display, levels = unique(feature_display_vec)))

if (nrow(res_show) > 0) {
  cl_levels <- numeric_cluster_levels(res_show$cluster)
  res_show$cluster <- factor(res_show$cluster, levels = cl_levels)
  
  write.csv(
    res_show,
    file.path(out_dir, paste0(feature_set_collection_name, "_", group_show, "_long.csv")),
    row.names = FALSE
  )
  
  p_bar <- ggplot(res_show, aes(x = feature_display, y = mean_delta, fill = mean_delta)) +
    geom_col(width = 0.8) +
    coord_flip() +
    facet_wrap(~ cluster) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    theme_minimal() +
    labs(
      title = paste0(group_show, ": ", feature_set_collection_name, " mean Δ (Sen - Non)"),
      x = NULL,
      y = "Mean Δ AUCell score"
    )
  
  save_plot(
    p_bar,
    file.path(out_dir, paste0(feature_set_collection_name, "_", group_show, "_barplot.pdf")),
    12,
    8
  )
  
  p_heat <- ggplot(res_show, aes(x = cluster, y = feature_display, fill = mean_delta)) +
    geom_tile() +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    theme_minimal() +
    labs(
      title = paste0(group_show, ": ", feature_set_collection_name, " heatmap"),
      x = "Cluster",
      y = NULL
    )
  
  save_plot(
    p_heat,
    file.path(out_dir, paste0(feature_set_collection_name, "_", group_show, "_heatmap.pdf")),
    8,
    6
  )
}

message("Done: feature-set delta outputs written to ", normalizePath(out_dir, mustWork = TRUE))