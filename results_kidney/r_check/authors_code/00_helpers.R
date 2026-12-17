# ============================================================
# Shared helper functions for SenCat snRNA-seq workflows
# ============================================================

get_script_dir <- function() {
  ca <- commandArgs()
  file_arg <- grep("^--file=", ca, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  getwd()
}

require_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing required packages: ",
      paste(missing, collapse = ", "),
      "\nPlease install them before running this script.",
      call. = FALSE
    )
  }
}

read_config <- function(file) {
  cfg <- yaml::read_yaml(file)
  if (is.null(cfg)) cfg <- list()
  cfg
}

cfg_get <- function(cfg, key, default = NULL, required = FALSE) {
  if (!is.null(cfg[[key]])) return(cfg[[key]])
  if (required) stop("Missing required config entry: ", key, call. = FALSE)
  default
}

coerce_logical <- function(x) {
  if (is.logical(x)) return(ifelse(is.na(x), FALSE, x))
  x <- trimws(tolower(as.character(x)))
  x %in% c("true", "t", "1", "yes", "y")
}

coerce_numeric_or_inf <- function(x, default = Inf) {
  if (is.null(x)) return(default)
  if (length(x) == 0) return(default)
  if (is.numeric(x)) return(as.numeric(x)[1])
  x <- trimws(as.character(x)[1])
  if (tolower(x) %in% c("inf", "infinity")) return(Inf)
  as.numeric(x)
}

resolve_path <- function(path, base_file = NULL, mustWork = FALSE) {
  if (is.null(path) || is.na(path) || path == "") return(path)
  is_abs <- grepl("^(/|[A-Za-z]:[/\\\\])", path)
  if (!is_abs && !is.null(base_file)) {
    path <- file.path(dirname(normalizePath(base_file, mustWork = TRUE)), path)
  }
  normalizePath(path, winslash = "/", mustWork = mustWork)
}

write_session_info <- function(file) {
  writeLines(capture.output(sessionInfo()), con = file)
}

save_plot <- function(plot_obj, filename, width = 7, height = 6) {
  ggplot2::ggsave(filename = filename, plot = plot_obj, width = width, height = height)
}

numeric_cluster_levels <- function(x) {
  ux <- unique(as.character(x))
  ord <- suppressWarnings(as.integer(ux))
  ux[order(is.na(ord), ord, ux)]
}

join_layers_safe <- function(seu) {
  if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
    return(Seurat::JoinLayers(seu))
  }
  seu
}

get_layer_safe <- function(seu, assay = NULL, preferred = c("data", "counts")) {
  if (is.null(assay)) assay <- Seurat::DefaultAssay(seu)
  assay_obj <- seu[[assay]]
  layer_names <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))
  if (length(layer_names) == 0) stop("No layers found in assay: ", assay, call. = FALSE)
  hit <- preferred[preferred %in% layer_names]
  if (length(hit) > 0) return(hit[1])
  layer_names[1]
}

read_10x_matrix <- function(data_dir) {
  if (!dir.exists(data_dir)) stop("Input directory does not exist: ", data_dir, call. = FALSE)
  mat <- Seurat::Read10X(data.dir = data_dir)
  if (is.list(mat)) {
    if ("Gene Expression" %in% names(mat)) {
      mat <- mat[["Gene Expression"]]
    } else {
      mat <- mat[[1]]
      warning("Read10X returned multiple matrices; using the first one from: ", data_dir)
    }
  }
  if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "dgCMatrix")
  mat
}

# Read a user-provided sample sheet with required columns:
# sample_id, path, condition
# and optional column:
# exclude

read_sample_sheet <- function(file) {
  tbl <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  
  req <- c("sample_id", "path", "condition")
  miss <- setdiff(req, colnames(tbl))
  if (length(miss) > 0) {
    stop("Sample sheet is missing required columns: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  
  if (!"exclude" %in% colnames(tbl)) tbl$exclude <- FALSE
  
  tbl$sample_id <- trimws(tbl$sample_id)
  tbl$path <- trimws(tbl$path)
  tbl$condition <- trimws(tbl$condition)
  tbl$exclude <- coerce_logical(tbl$exclude)
  
  if (any(tbl$sample_id == "")) stop("Empty sample_id values found.", call. = FALSE)
  if (anyDuplicated(tbl$sample_id) > 0) {
    dup <- unique(tbl$sample_id[duplicated(tbl$sample_id)])
    stop("Duplicated sample_id values: ", paste(dup, collapse = ", "), call. = FALSE)
  }
  
  tbl$path <- vapply(tbl$path, resolve_path, character(1), base_file = file, mustWork = FALSE)
  
  missing_paths <- tbl$path[!dir.exists(tbl$path)]
  if (length(missing_paths) > 0) {
    stop("These sample directories do not exist:\n", paste(missing_paths, collapse = "\n"), call. = FALSE)
  }
  
  tbl
}

read_gene_list <- function(file) {
  file <- resolve_path(file, mustWork = TRUE)
  ext <- tolower(tools::file_ext(file))
  
  if (ext == "rds") {
    x <- readRDS(file)
    if (is.list(x)) x <- unlist(x, use.names = FALSE)
    return(unique(as.character(x[!is.na(x) & x != ""])))
  }
  
  if (ext %in% c("txt", "tsv")) {
    x <- readLines(file, warn = FALSE)
    x <- trimws(x)
    x <- x[nzchar(x)]
    x <- x[!grepl("^#", x)]
    return(unique(x))
  }
  
  if (ext == "csv") {
    df <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    df <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  }
  
  candidate_cols <- c("gene", "gene_symbol", "symbol", colnames(df)[1])
  candidate_cols <- unique(candidate_cols[candidate_cols %in% colnames(df)])
  if (length(candidate_cols) == 0) stop("Could not infer gene column from: ", file, call. = FALSE)
  
  x <- df[[candidate_cols[1]]]
  unique(as.character(x[!is.na(x) & x != ""]))
}

read_gmt <- function(file) {
  lines <- readLines(file, warn = FALSE)
  out <- vector("list", length(lines))
  nm <- character(length(lines))
  
  for (i in seq_along(lines)) {
    if (!nzchar(lines[i])) next
    parts <- strsplit(lines[i], "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3) next
    nm[i] <- parts[1]
    out[[i]] <- unique(parts[-c(1, 2)])
  }
  
  names(out) <- nm
  out <- out[nzchar(names(out))]
  out[lengths(out) > 0]
}

read_gene_sets <- function(file) {
  file <- resolve_path(file, mustWork = TRUE)
  ext <- tolower(tools::file_ext(file))
  
  if (ext == "rds") {
    gs <- readRDS(file)
    if (!is.list(gs) || is.null(names(gs))) {
      stop("RDS gene-set file must contain a named list.", call. = FALSE)
    }
    gs <- lapply(gs, function(x) unique(as.character(x[!is.na(x) & x != ""])))
    return(gs[lengths(gs) > 0])
  }
  
  if (ext == "gmt") return(read_gmt(file))
  
  if (ext == "csv") {
    df <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    df <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  }
  
  set_col <- intersect(c("set", "gene_set", "signature", "pathway"), colnames(df))[1]
  gene_col <- intersect(c("gene", "gene_symbol", "symbol"), colnames(df))[1]
  
  if (is.na(set_col) || is.na(gene_col)) {
    stop("Gene-set table must contain set/pathway and gene columns.", call. = FALSE)
  }
  
  gs <- split(df[[gene_col]], df[[set_col]])
  gs <- lapply(gs, function(x) unique(as.character(x[!is.na(x) & x != ""])))
  gs[lengths(gs) > 0]
}

qc_filter_snRNA <- function(seu,
                            min_features = 200,
                            nmads_hi = 5,
                            nmads_lo = 4,
                            verbose = TRUE) {
  assay_use <- Seurat::DefaultAssay(seu)
  layer_use <- get_layer_safe(seu, assay = assay_use, preferred = c("counts"))
  counts <- Seurat::GetAssayData(seu, assay = assay_use, layer = layer_use)
  genes <- rownames(counts)
  
  mito_genes <- grep("^mt-", genes, value = TRUE, ignore.case = TRUE)
  ribo_genes <- grep("^Rp[sl]", genes, value = TRUE, ignore.case = TRUE)
  
  mt_counts <- if (length(mito_genes) > 0) Matrix::colSums(counts[mito_genes, , drop = FALSE]) else rep(0, ncol(seu))
  ribo_counts <- if (length(ribo_genes) > 0) Matrix::colSums(counts[ribo_genes, , drop = FALSE]) else rep(0, ncol(seu))
  total_counts <- Matrix::colSums(counts)
  
  seu$mt_counts <- mt_counts
  seu$ribo_counts <- ribo_counts
  seu$percent.mt <- 100 * mt_counts / pmax(total_counts, 1)
  seu$percent.ribo <- 100 * ribo_counts / pmax(total_counts, 1)
  
  md <- seu@meta.data
  
  hi_cut <- function(x, nmads = 5) median(x, na.rm = TRUE) + nmads * stats::mad(x, constant = 1, na.rm = TRUE)
  lo_cut <- function(x, nmads = 4) median(x, na.rm = TRUE) - nmads * stats::mad(x, constant = 1, na.rm = TRUE)
  
  keep <- md$nFeature_RNA >= min_features
  
  log10nCount <- log10(md$nCount_RNA + 1)
  log10nFeature <- log10(md$nFeature_RNA + 1)
  log1p_mt <- log1p(md$mt_counts)
  log1p_ribo <- log1p(md$ribo_counts)
  
  keep <- keep & (log10nCount <= hi_cut(log10nCount, nmads_hi))
  keep <- keep & (log10nFeature <= hi_cut(log10nFeature, nmads_hi))
  
  fit_cplx <- stats::lm(log10nFeature ~ log10nCount)
  resid_cplx <- stats::resid(fit_cplx)
  keep <- keep & (resid_cplx >= lo_cut(resid_cplx, nmads_lo))
  
  fit_mt <- stats::lm(log1p_mt ~ log10nCount)
  resid_mt <- stats::resid(fit_mt)
  keep <- keep & (resid_mt <= hi_cut(resid_mt, nmads_hi))
  
  fit_ribo <- stats::lm(log1p_ribo ~ log10nCount)
  resid_ribo <- stats::resid(fit_ribo)
  keep <- keep & (resid_ribo <= hi_cut(resid_ribo, nmads_hi))
  
  if (verbose) {
    cat("QC keep:", sum(keep), "/", length(keep), "| removed:", length(keep) - sum(keep), "\n")
  }
  
  Seurat::subset(seu, cells = rownames(md)[keep])
}

run_findmarkers_safe <- function(object, ident.1, ident.2, features, assay_use = "RNA") {
  tryCatch(
    Seurat::FindMarkers(
      object = object,
      ident.1 = ident.1,
      ident.2 = ident.2,
      features = features,
      logfc.threshold = 0.1,
      min.pct = 0.1,
      only.pos = TRUE,
      assay = assay_use,
      layer = "data"
    ),
    error = function(e) {
      Seurat::FindMarkers(
        object = object,
        ident.1 = ident.1,
        ident.2 = ident.2,
        features = features,
        logfc.threshold = 0.1,
        min.pct = 0.1,
        only.pos = TRUE,
        assay = assay_use,
        slot = "data"
      )
    }
  )
}

add_perClusterGAM_allcells_fit_refq_call <- function(seu,
                                                     score_col,
                                                     condition_col,
                                                     ref_cond,
                                                     cluster_col,
                                                     depth_col = "nCount_RNA",
                                                     k_smooth = 10,
                                                     q_ref = 0.99,
                                                     min_cells_for_fit = 50,
                                                     min_ref_for_thr = 200) {
  md <- seu@meta.data
  stopifnot(score_col %in% colnames(md))
  stopifnot(all(c(condition_col, cluster_col, depth_col) %in% colnames(md)))
  
  md$.cell <- rownames(md)
  md$.score <- as.numeric(md[[score_col]])
  md$.cond <- as.character(md[[condition_col]])
  md$.cl <- as.character(md[[cluster_col]])
  md$.log10nCount <- log10(as.numeric(md[[depth_col]]) + 1)
  
  md$.resid <- NA_real_
  cls <- sort(unique(md$.cl))
  
  for (cl in cls) {
    idx_all <- which(md$.cl == cl)
    df_all <- md[idx_all, , drop = FALSE]
    
    if (nrow(df_all) < min_cells_for_fit) {
      md$.resid[idx_all] <- df_all$.score - median(df_all$.score, na.rm = TRUE)
      next
    }
    
    k_use <- min(k_smooth, max(4, floor(nrow(df_all) / 25)))
    
    fit <- tryCatch(
      mgcv::gam(.score ~ s(.log10nCount, k = k_use), data = df_all, method = "REML"),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      fit <- stats::lm(.score ~ .log10nCount, data = df_all)
    }
    
    pred <- as.numeric(stats::predict(fit, newdata = df_all))
    md$.resid[idx_all] <- df_all$.score - pred
  }
  
  thr_global <- as.numeric(stats::quantile(md$.resid[md$.cond == ref_cond], probs = q_ref, na.rm = TRUE))
  
  md$.thr <- NA_real_
  for (cl in cls) {
    idx_all <- which(md$.cl == cl)
    idx_ref <- idx_all[md$.cond[idx_all] == ref_cond]
    md$.thr[idx_all] <- if (length(idx_ref) >= min_ref_for_thr) {
      as.numeric(stats::quantile(md$.resid[idx_ref], probs = q_ref, na.rm = TRUE))
    } else {
      thr_global
    }
  }
  
  md$.call <- md$.resid >= md$.thr
  
  ord <- match(rownames(seu@meta.data), md$.cell)
  
  resid_col <- paste0(score_col, "_resid_cluster")
  thr_col <- paste0(score_col, "_thr_ref_cl")
  call_col <- paste0(score_col, "_sen_call_refq_cl")
  
  seu[[resid_col]] <- md$.resid[ord]
  seu[[thr_col]] <- md$.thr[ord]
  seu[[call_col]] <- md$.call[ord]
  
  seu
}

match_depth_opt1d <- function(df, min_per_group = 10, caliper = Inf) {
  df <- df %>%
    dplyr::filter(sen %in% c("Senescent", "Non-senescent"),
                  is.finite(log10nCount))
  
  s <- df %>% dplyr::filter(sen == "Senescent") %>% dplyr::arrange(log10nCount)
  n <- df %>% dplyr::filter(sen == "Non-senescent") %>% dplyr::arrange(log10nCount)
  
  m <- min(nrow(s), nrow(n))
  if (m < min_per_group) return(NULL)
  
  pairs <- tibble::tibble(
    cell_s = s$.cell[seq_len(m)],
    cell_n = n$.cell[seq_len(m)],
    diff = s$log10nCount[seq_len(m)] - n$log10nCount[seq_len(m)]
  )
  
  if (is.finite(caliper)) {
    pairs <- pairs %>% dplyr::filter(abs(diff) <= caliper)
  }
  if (nrow(pairs) < min_per_group) return(NULL)
  
  list(
    sen = pairs$cell_s,
    non = pairs$cell_n,
    n_pairs = nrow(pairs),
    mean_abs_diff = mean(abs(pairs$diff)),
    d_log10nCount = mean(pairs$diff)
  )
}

pick_first_present <- function(cols, candidates) {
  hit <- candidates[candidates %in% cols][1]
  if (is.na(hit)) NA_character_ else hit
}

run_limma_delta <- function(df_cd,
                            feature_col = "feature",
                            value_col = "delta",
                            covar_col = "d_log10nCount",
                            min_samples = 2,
                            require_complete = FALSE,
                            adjust_depth = FALSE) {
  wide <- df_cd %>%
    dplyr::select(sample, !!rlang::sym(feature_col), !!rlang::sym(value_col)) %>%
    dplyr::distinct() %>%
    tidyr::pivot_wider(names_from = sample, values_from = !!rlang::sym(value_col))
  
  rn <- wide[[feature_col]]
  wide[[feature_col]] <- NULL
  m <- as.matrix(wide)
  rownames(m) <- rn
  
  cov_df <- df_cd %>%
    dplyr::select(sample, !!rlang::sym(covar_col)) %>%
    dplyr::distinct()
  
  if (require_complete) {
    keep_samp <- colSums(is.finite(m)) == nrow(m)
    m <- m[, keep_samp, drop = FALSE]
    cov_df <- cov_df %>% dplyr::filter(sample %in% colnames(m))
  } else {
    keep_samp <- colSums(is.finite(m)) > 0
    m <- m[, keep_samp, drop = FALSE]
    cov_df <- cov_df %>% dplyr::filter(sample %in% colnames(m))
    keep_feat <- rowSums(is.finite(m)) >= min_samples
    m <- m[keep_feat, , drop = FALSE]
  }
  
  if (nrow(m) == 0 || ncol(m) < min_samples) return(tibble::tibble())
  
  if (any(!is.finite(m))) {
    keep_feat <- rowSums(is.finite(m)) == ncol(m)
    m <- m[keep_feat, , drop = FALSE]
  }
  if (nrow(m) == 0 || ncol(m) < min_samples) return(tibble::tibble())
  
  cov_df <- cov_df %>% dplyr::filter(sample %in% colnames(m))
  cov_df <- cov_df[match(colnames(m), cov_df$sample), , drop = FALSE]
  
  if (!adjust_depth) {
    design <- matrix(1, nrow = ncol(m), ncol = 1)
    rownames(design) <- colnames(m)
    colnames(design) <- "Intercept"
    coef_to_test <- "Intercept"
  } else {
    design_df <- data.frame(depth_cov = cov_df[[covar_col]])
    design <- stats::model.matrix(~ depth_cov, data = design_df)
    rownames(design) <- cov_df$sample
    coef_to_test <- "(Intercept)"
  }
  
  fit <- limma::lmFit(m, design)
  fit <- limma::eBayes(fit)
  tt <- limma::topTable(fit, coef = coef_to_test, number = Inf, sort.by = "none")
  tt <- tt %>% as.data.frame() %>% tibble::rownames_to_column(feature_col) %>% tibble::as_tibble()
  
  pcol <- pick_first_present(names(tt), c("P.Value", "PValue", "p.value", "pvalue"))
  fdrcol <- pick_first_present(names(tt), c("adj.P.Val", "FDR", "fdr", "padj"))
  lfccol <- pick_first_present(names(tt), c("logFC", "estimate"))
  
  if (is.na(pcol) || is.na(fdrcol) || is.na(lfccol)) {
    stop("Unexpected limma output columns: ", paste(names(tt), collapse = ", "), call. = FALSE)
  }
  
  tt %>%
    dplyr::transmute(
      !!feature_col := .data[[feature_col]],
      mean_delta = as.numeric(.data[[lfccol]]),
      t_stat = if ("t" %in% names(tt)) as.numeric(t) else NA_real_,
      p_value = as.numeric(.data[[pcol]]),
      fdr = as.numeric(.data[[fdrcol]]),
      n_samples = ncol(m)
    )
}