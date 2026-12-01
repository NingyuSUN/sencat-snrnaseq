#!/usr/bin/env bash
# Step 90 - R environment for running the original authors' senescence-classification script
# (Zenodo 10.5281/zenodo.19203645, snRNAseq/02_senescence_classification.R) on this analysis' object.
# Creates ~/envs/sencat_r (override with R_ENV): the packages that script loads, plus data.table / R.utils (CSV
# output of step 94), presto (fast Wilcoxon test for Seurat FindMarkers) and doParallel (parallel cv.glmnet folds).
# The versions that were actually used are listed in code/environment.r.txt; only r-base is pinned here.
set -uo pipefail
ENV="${R_ENV:-$HOME/envs/sencat_r}"
CONDA="${CONDA_EXE:-$HOME/miniconda3/bin/conda}"
PKGS="r-base=4.4 r-seurat r-seuratobject r-matrix r-glmnet r-mgcv r-yaml r-dplyr r-tibble r-purrr r-ggplot2 r-data.table r-r.utils r-presto r-doparallel bioconductor-aucell"
if [ ! -x "$ENV/bin/Rscript" ]; then
  # shellcheck disable=SC2086
  "$CONDA" create -y -q -p "$ENV" -c conda-forge -c bioconda --override-channels $PKGS || exit 1
fi
"$ENV/bin/Rscript" -e 'for (p in c("Seurat","SeuratObject","glmnet","Matrix","dplyr","tibble","purrr","ggplot2","AUCell","mgcv","yaml","data.table","presto","doParallel")) cat(p, as.character(packageVersion(p)), "\n"); cat(R.version.string, "\n")' || exit 1
LOCK="$(cd "$(dirname "$0")" && pwd)/environment.r.txt"
[ -s "$LOCK" ] || "$CONDA" list -p "$ENV" --export > "$LOCK"    # the shipped record of the environment is not overwritten
echo R_ENV_DONE
