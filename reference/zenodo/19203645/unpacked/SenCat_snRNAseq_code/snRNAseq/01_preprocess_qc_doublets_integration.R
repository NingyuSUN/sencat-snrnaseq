# ============================================================
# Generic snRNA-seq preprocessing:
# import, QC, scDblFinder, merge, normalization, PCA, Harmony,
# clustering, and UMAP
#
# Usage:
#   Rscript 01_preprocess_qc_doublets_integration.R config.yaml my_sample_sheet.csv out_dir
#
# Input expectations:
#   - The sample sheet is a user-provided CSV with at least:
#       sample_id, path, condition
#     and optionally:
#       exclude
#   - This generic implementation assumes sample-specific count
#     directories readable by Seurat::Read10X().
#   - Users working with other raw formats may adapt the import step
#     while retaining the downstream analysis logic.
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
  "yaml", "Seurat", "SeuratObject", "Matrix", "dplyr",
  "SingleCellExperiment", "scDblFinder", "ggplot2", "harmony"
))

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(ggplot2)
  library(harmony)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 01_preprocess_qc_doublets_integration.R config.yaml my_sample_sheet.csv out_dir", call. = FALSE)
}

config_file <- resolve_path(args[1], mustWork = TRUE)
sample_sheet_file <- resolve_path(args[2], mustWork = TRUE)
out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- read_config(config_file)
samples_tbl <- read_sample_sheet(sample_sheet_file)

write.csv(samples_tbl, file.path(out_dir, "sample_sheet_resolved.csv"), row.names = FALSE)
write_session_info(file.path(out_dir, "sessionInfo_preprocess.txt"))

assay_use <- cfg_get(cfg, "assay_use", "RNA")
min_cells_gene <- cfg_get(cfg, "min_cells_gene", 3)
min_features_cell <- cfg_get(cfg, "min_features_cell", 50)
qc_min_features <- cfg_get(cfg, "qc_min_features", 200)
qc_nmads_hi <- cfg_get(cfg, "qc_nmads_hi", 5)
qc_nmads_lo <- cfg_get(cfg, "qc_nmads_lo", 4)
n_pcs <- cfg_get(cfg, "n_pcs", 30)
dims_use <- cfg_get(cfg, "dims_use", as.list(seq_len(30)))
dims_use <- as.integer(unlist(dims_use))
cluster_resolution <- cfg_get(cfg, "cluster_resolution", 0.2)
cluster_algorithm <- cfg_get(cfg, "cluster_algorithm", 4)
umap_neighbors <- cfg_get(cfg, "umap_neighbors", 15)
umap_min_dist <- cfg_get(cfg, "umap_min_dist", 0.3)
do_harmony <- cfg_get(cfg, "do_harmony", TRUE)
integration_group_by <- cfg_get(cfg, "integration_group_by", "orig.ident")
condition_order <- cfg_get(cfg, "condition_order", NULL)

objs <- list()
qc_summary_list <- vector("list", nrow(samples_tbl))

for (i in seq_len(nrow(samples_tbl))) {
  sid <- samples_tbl$sample_id[i]
  pth <- samples_tbl$path[i]
  cond <- samples_tbl$condition[i]
  excluded <- samples_tbl$exclude[i]
  
  message("\n==============================")
  message("Processing: ", sid, " (", cond, ")")
  message("==============================")
  
  if (excluded) {
    qc_summary_list[[i]] <- data.frame(
      sample_id = sid,
      condition = cond,
      excluded = TRUE,
      n_cells_raw = NA_integer_,
      n_cells_post_qc = NA_integer_,
      n_cells_singlet = NA_integer_,
      n_doublets_removed = NA_integer_,
      stringsAsFactors = FALSE
    )
    next
  }
  
  mat <- read_10x_matrix(pth)
  
  seu <- CreateSeuratObject(
    counts = mat,
    project = sid,
    min.cells = min_cells_gene,
    min.features = min_features_cell
  )
  
  DefaultAssay(seu) <- assay_use
  seu$orig.ident <- sid
  seu$condition <- cond
  
  n_cells_raw <- ncol(seu)
  
  seu <- qc_filter_snRNA(
    seu,
    min_features = qc_min_features,
    nmads_hi = qc_nmads_hi,
    nmads_lo = qc_nmads_lo,
    verbose = TRUE
  )
  
  n_cells_post_qc <- ncol(seu)
  
  set.seed(1000 + i)
  sce <- as.SingleCellExperiment(seu)
  sce <- scDblFinder(sce)
  
  seu$doublet_class <- sce$scDblFinder.class
  if ("scDblFinder.score" %in% colnames(colData(sce))) {
    seu$scDblFinder.score <- sce$scDblFinder.score
  }
  
  seu <- subset(seu, subset = doublet_class == "singlet")
  n_cells_singlet <- ncol(seu)
  
  qc_summary_list[[i]] <- data.frame(
    sample_id = sid,
    condition = cond,
    excluded = FALSE,
    n_cells_raw = n_cells_raw,
    n_cells_post_qc = n_cells_post_qc,
    n_cells_singlet = n_cells_singlet,
    n_doublets_removed = n_cells_post_qc - n_cells_singlet,
    stringsAsFactors = FALSE
  )
  
  objs[[sid]] <- seu
}

qc_summary <- do.call(rbind, qc_summary_list)
write.csv(qc_summary, file.path(out_dir, "qc_summary_per_sample.csv"), row.names = FALSE)

objs_use <- objs[!vapply(objs, is.null, logical(1))]
if (length(objs_use) < 2) stop("Fewer than 2 non-excluded samples remained.", call. = FALSE)

all.samples <- merge(
  x = objs_use[[1]],
  y = objs_use[-1],
  add.cell.ids = names(objs_use),
  project = "SenCat_snRNAseq_preprocessed"
)

all.samples <- join_layers_safe(all.samples)

orig.ident_order <- samples_tbl$sample_id[!samples_tbl$exclude]
if (is.null(condition_order)) {
  condition_order <- unique(samples_tbl$condition[!samples_tbl$exclude])
}

all.samples$orig.ident <- factor(all.samples$orig.ident, levels = orig.ident_order)
all.samples$condition <- factor(all.samples$condition, levels = condition_order)

saveRDS(all.samples, file.path(out_dir, "all_samples_filtered_merged.rds"))

p_qc <- VlnPlot(
  all.samples,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),
  group.by = "orig.ident",
  pt.size = 0.1,
  ncol = 4,
  raster = FALSE
)
save_plot(p_qc, file.path(out_dir, "qc_violinplots_by_sample.pdf"), 16, 5)

DefaultAssay(all.samples) <- assay_use
all.samples <- NormalizeData(all.samples)
all.samples <- FindVariableFeatures(all.samples, selection.method = "vst", nfeatures = 2000)
all.samples <- ScaleData(all.samples)
all.samples <- RunPCA(all.samples, npcs = n_pcs, verbose = FALSE)

p_elbow_pca <- ElbowPlot(all.samples, ndims = n_pcs)
save_plot(p_elbow_pca, file.path(out_dir, "elbowplot_pca.pdf"), 6, 4)

if (isTRUE(do_harmony)) {
  all.integrated <- RunHarmony(all.samples, group.by.vars = integration_group_by)
  reduction_use <- "harmony"
  saveRDS(all.integrated, file.path(out_dir, "all_samples_harmony.rds"))
  
  p_elbow_harmony <- ElbowPlot(all.integrated, ndims = n_pcs, reduction = "harmony")
  save_plot(p_elbow_harmony, file.path(out_dir, "elbowplot_harmony.pdf"), 6, 4)
} else {
  all.integrated <- all.samples
  reduction_use <- "pca"
}

all.integrated <- FindNeighbors(all.integrated, reduction = reduction_use, dims = dims_use)

set.seed(123)
all.integrated <- FindClusters(
  all.integrated,
  resolution = cluster_resolution,
  algorithm = cluster_algorithm,
  random.seed = 123
)

set.seed(123)
all.integrated <- RunUMAP(
  all.integrated,
  reduction = reduction_use,
  dims = dims_use,
  n.neighbors = umap_neighbors,
  min.dist = umap_min_dist
)

all.integrated <- join_layers_safe(all.integrated)
saveRDS(all.integrated, file.path(out_dir, "all_samples_clustered_umap.rds"))

p_umap1 <- DimPlot(all.integrated, reduction = "umap", label = TRUE, raster = FALSE)
save_plot(p_umap1, file.path(out_dir, "umap_clusters.pdf"), 7, 6)

p_umap2 <- DimPlot(all.integrated, reduction = "umap", group.by = "condition", raster = FALSE)
save_plot(p_umap2, file.path(out_dir, "umap_by_condition.pdf"), 7, 6)

p_umap3 <- DimPlot(all.integrated, reduction = "umap", split.by = "condition", label = TRUE, raster = FALSE)
save_plot(p_umap3, file.path(out_dir, "umap_split_by_condition.pdf"), 14, 6)

meta_out <- all.integrated@meta.data
meta_out$cell_barcode <- rownames(meta_out)
write.csv(meta_out, file.path(out_dir, "cell_metadata_post_integration.csv"), row.names = FALSE)

sink(file.path(out_dir, "object_summary.txt"))
cat("Dimensions:\n"); print(dim(all.integrated))
cat("\nCells per cluster:\n"); print(table(Idents(all.integrated)))
cat("\nCells per sample:\n"); print(table(all.integrated$orig.ident))
cat("\nCells per condition:\n"); print(table(all.integrated$condition))
sink()

message("Done: preprocessing outputs written to ", normalizePath(out_dir, mustWork = TRUE))