#!/usr/bin/env bash
# Step 93 - Run the original authors' senescence classification (Zenodo 10.5281/zenodo.19203645,
# snRNAseq/02_senescence_classification.R, unmodified) on this analysis' object, for
#   sencat_refD0            SenCat 'ML all' list, reference Day 0            (the published setting)
#   random<k>_refD0         the random gene lists written by step 91 (five), same procedure
#   sencat_refD6_mirror     SenCat list, Day 6 as the 'reference'
#   sencat_perm<k>          SenCat list, three libraries from three different days as the 'reference' (the
#                           labellings written by step 91: three)
#   sencat_refD0_leiden03   as the first run, but with the coarse Leiden clusters (resolution 0.3 of the current
#                           run of step 20; unlike resolution 1.0 these are not frozen) instead of cell types
# Parameters are the authors' config_doxo_example.yaml; only reference / signature / column names change.
# This script also builds the Seurat object (92_build_seurat.R) and, after the runs, scores the unrefined lists
# (94_r_unrefined_aucell.R). Needs GNU time (/usr/bin/time), as does run.sh.
# Finished runs are skipped. RUNS="name name" restricts the list, JOBS sets the number of parallel runs (default 2),
# GLMNET_WORKERS > 1 lets cv.glmnet fit its folds in parallel (glmnet_parallel: true).
# One run on 98,852 nuclei took about 24 min with sequential cv.glmnet and about 11 min with 10 workers, and needs
# about 10 GB of memory. sencat_refD0 and random1_refD0 were run sequentially, the other nine with 10 workers.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ENV="${R_ENV:-$HOME/envs/sencat_r}"
export PATH="$ENV/bin:$PATH" OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
AUTH="$ROOT/reference/zenodo/19203645/unpacked/SenCat_snRNAseq_code"
TISSUE="${SC_TISSUE:-lung}"                       # lung (default) or kidney
SUFFIX=""; [ "$TISSUE" = lung ] || SUFFIX="_$TISSUE"
W="$ROOT/results$SUFFIX/r_check"
IN="$W/input"
LOGDIR="$ROOT/logs"; [ "${SC_TISSUE:-lung}" = lung ] || LOGDIR="$ROOT/logs_${SC_TISSUE}"
mkdir -p "$W/authors_code" "$W/runs" "$LOGDIR"
cp "$AUTH"/snRNAseq/00_helpers.R "$AUTH"/snRNAseq/02_senescence_classification.R "$AUTH"/snRNAseq/config_doxo_example.yaml "$W/authors_code/"
cp "$ROOT/code/r_run_authors_02.R" "$W/authors_code/"
( cd "$W/authors_code" && sha256sum 00_helpers.R 02_senescence_classification.R config_doxo_example.yaml > SHA256SUMS )
SEN="$AUTH/resources/signatures/senMLall_mouse.txt"
if [ ! -s "$W/${TISSUE}_seurat.rds" ]; then
  Rscript "$ROOT/code/92_build_seurat.R" "$IN" "$W/${TISSUE}_seurat.rds" > "$LOGDIR/92_build_seurat.log" 2>&1 || { tail -5 "$LOGDIR/92_build_seurat.log"; exit 1; }
fi
DAYS="Day_0,Day_1,Day_2,Day_4,Day_6"; LATE="Day_6"
if [ "$TISSUE" = kidney ]; then DAYS="$DAYS,Day_12"; LATE="Day_12"; fi
SPEC="$W/runs/run_specs.tsv"
{
  printf 'sencat_refD0\t%s\tcondition\tDay_0\t%s\tseurat_clusters\n' "$SEN" "$DAYS"
  # one run per random gene list and per permuted-reference labelling written by 91_export_for_r.py
  for f in $(ls "$IN"/random_genes_*.txt | sort -V); do
    k="${f##*random_genes_}"; k="${k%.txt}"
    printf 'random%s_refD0\t%s\tcondition\tDay_0\t%s\tseurat_clusters\n' "$k" "$f" "$DAYS"
  done
  printf 'sencat_ref%s_mirror\t%s\tcondition\t%s\t%s\tseurat_clusters\n' "D${LATE#Day_}" "$SEN" "$LATE" "$DAYS"
  for c in $(head -1 "$IN/meta.csv" | tr ',' '\n' | grep -o 'cond_perm[0-9]*' | sort -V); do
    printf 'sencat_perm%s\t%s\t%s\tRef\tRef,Other\tseurat_clusters\n' "${c#cond_perm}" "$SEN" "$c"
  done
  if head -1 "$IN/meta.csv" | grep -q 'leiden_0.3'; then printf 'sencat_refD0_leiden03\t%s\tcondition\tDay_0\t%s\tleiden_0.3\n' "$SEN" "$DAYS"; fi
} > "$SPEC"

run_one() {
  IFS=$'\t' read -r name sig ccol ref keep clcol <<< "$1"
  out="$W/runs/$name"
  [ -s "$out/senescence_summary_by_condition.csv" ] && { echo "skip $name (done)"; return 0; }
  mkdir -p "$out"
  Rscript "$ROOT/code/r_make_config.R" "$W/authors_code/config_doxo_example.yaml" "$out/config.yaml" \
    "senescence_signature_file=$sig" "condition_col=$ccol" "ref_cond=$ref" "cond_keep=$keep" "condition_order=$keep" "cluster_col=$clcol" \
    "glmnet_parallel=$([ "${GLMNET_WORKERS:-0}" -gt 1 ] && echo true || echo false)" > "$out/run.log" 2>&1
  /usr/bin/time -v -o "$out/time.txt" Rscript "$W/authors_code/r_run_authors_02.R" "$out/config.yaml" "$W/${TISSUE}_seurat.rds" "$out" >> "$out/run.log" 2>&1
  rc=$?
  echo "$(date -u +%FT%TZ) $name rc=$rc $(grep -E 'Elapsed' "$out/time.txt" | sed 's/^\s*//') $(grep -E 'Maximum resident' "$out/time.txt" | sed 's/^\s*//')" | tee -a "$W/runs/progress.txt"
  return $rc
}
export -f run_one
export ROOT W TISSUE
if [ -n "${RUNS:-}" ]; then awk -F'\t' -v r=" $RUNS " 'index(r, " " $1 " ")' "$SPEC" > "$SPEC.sel"; else cp "$SPEC" "$SPEC.sel"; fi
xargs -a "$SPEC.sel" -d '\n' -P "${JOBS:-2}" -I{} bash -c 'run_one "$1"' _ {}
rc=$?
cat "$W/runs/progress.txt"
if [ $rc -eq 0 ] && [ -z "${RUNS:-}" ] && [ ! -s "$W/unrefined_aucell_r.csv.gz" ]; then
  Rscript "$ROOT/code/94_r_unrefined_aucell.R" "$W/${TISSUE}_seurat.rds" "$IN" "$W/authors_code" "$SEN" "$W/unrefined_aucell_r.csv.gz" \
    > "$LOGDIR/94_r_unrefined_aucell.log" 2>&1 || { tail -5 "$LOGDIR/94_r_unrefined_aucell.log"; exit 1; }
  tail -8 "$LOGDIR/94_r_unrefined_aucell.log"
fi
[ $rc -eq 0 ] && echo AUTHORS_RUNS_DONE
exit $rc
