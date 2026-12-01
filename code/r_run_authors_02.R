# Runs the authors' 02_senescence_classification.R UNMODIFIED (it is source()d from the copy next to this file).
# Usage: Rscript r_run_authors_02.R config.yaml input_object.rds out_dir      (same arguments as the original script)
#
# Three things differ from calling the script directly, all for memory, disk or run time; none changes a number
# other than through the random tie-breaking that AUCell applies anyway:
#   1. AUCell runs per block of 5,000 nuclei instead of on all nuclei at once (masked: AUCell_buildRankings,
#      AUCell_calcAUC, getAUC). AUCell ranks the genes within each nucleus independently and the AUC window (top 5 %
#      of the genes) is the same in every block, so the per-nucleus AUC is the same quantity; the dense ranking matrix
#      of all nuclei at once would not fit into 31 GB. The script calls these functions with their default arguments
#      only (plotStats = FALSE aside), and no step after AUCell draws random numbers, so the seed set here has no
#      further effect.
#   2. saveRDS() of the full Seurat object at the end of the script is skipped (masked: saveRDS); the per-nucleus
#      calls are written as CSV by the script itself.
#   3. Optionally cv.glmnet fits its folds in parallel (GLMNET_WORKERS, see below).
suppressPackageStartupMessages(library(AUCell))
.block <- 5000L
AUCell_buildRankings <- function(exprMat, ...) structure(list(expr = exprMat), class = "deferred_rankings")
AUCell_calcAUC <- function(geneSets, rankings, ...) {
  expr <- rankings$expr
  blocks <- split(seq_len(ncol(expr)), ceiling(seq_len(ncol(expr)) / .block))
  set.seed(123)
  res <- lapply(blocks, function(ii) {
    r <- AUCell::AUCell_buildRankings(expr[, ii, drop = FALSE], plotStats = FALSE, verbose = FALSE)
    AUCell::getAUC(AUCell::AUCell_calcAUC(geneSets, r, verbose = FALSE))
  })
  structure(list(auc = do.call(cbind, res)), class = "deferred_auc")
}
getAUC <- function(object) if (inherits(object, "deferred_auc")) object$auc else AUCell::getAUC(object)
saveRDS <- function(object, file = "", ...) {
  if (inherits(object, "Seurat")) { message("(saveRDS of the Seurat object skipped)"); return(invisible(NULL)) }
  base::saveRDS(object, file = file, ...)
}
# Optional: let cv.glmnet fit its folds in parallel (config glmnet_parallel: true needs a registered backend, which
# the script itself does not set up). Fold assignment happens before the parallel loop, so the result is unchanged.
.workers <- suppressWarnings(as.integer(Sys.getenv("GLMNET_WORKERS", "0")))
if (!is.na(.workers) && .workers > 1) doParallel::registerDoParallel(cores = .workers)
.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
.t0 <- Sys.time()
source(file.path(.here, "02_senescence_classification.R"))
cat("lambda.1se:", best_lambda, "| cv AUC at lambda.1se:", cvfit$cvm[which(cvfit$lambda == best_lambda)],
    "| positive coefficients:", nrow(coefs_df), "| refined genes:", length(sen_refined), "\n")
cat("elapsed minutes:", round(as.numeric(difftime(Sys.time(), .t0, units = "mins")), 1), "\n")
cat("AUTHORS_02_DONE\n")
