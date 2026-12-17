#!/usr/bin/env python3
"""Step 50 - Per-nucleus senescence / pathway scoring with an AUCell-style rank statistic, depth
correction, senescent-like calls, and a depth-matched down-sampling sensitivity analysis.

Scoring follows the logic of Anerillas et al. (AUCell -> depth residualisation within cluster ->
99th percentile of the Day-0 reference within cluster), with two deliberate differences:
  * the published 'SenCat ML all' list is used AS IS. The authors additionally refine the list with an
    elastic net trained on "Day 0 = non-senescent / every other day = senescent"; that step uses the
    condition label itself and is therefore left out here to keep the score independent of the contrast
    that is being tested (the refinement is examined separately in 55_refinement_circularity_check.py).
  * depth dependence is additionally checked by thinning: nuclei with >= 500 UMI are down-sampled to exactly
    500 UMI (nuclei below 500 UMI are left out of that analysis).

Input   results/lung_annotated.h5ad, results/signatures.json
Outputs results/senescence/cell_scores.tsv.gz         per nucleus: raw AUC, depth-corrected score, call
        results/senescence/sample_celltype_scores.tsv  per library x cell type summary
        results/senescence/sample_all_scores.tsv       per library summary (all nuclei)
        results/senescence/trend_stats.tsv             library-level statistics
        results/senescence/thinned_scores.tsv, thinned_stats.tsv   depth-matched sensitivity analysis
        results/senescence/signature_coverage.tsv, depth_dependence.tsv, aucell_window.tsv
        results/senescence/d0_leave_one_out.tsv        call rate of a D0 library left out of the threshold
"""
from __future__ import annotations

import json
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

from common import MIN_NUCLEI, P53_SET, RES, SEED, SENESCENCE_SIGNATURES, THIN_UMI
from common import LATE_DAY
from common import TISSUE
from scoring import auc_window, aucell, reference_calls, residualize, thin

warnings.filterwarnings("ignore")
OUT = RES / "senescence"
OUT.mkdir(exist_ok=True)

GROUP = "cell_type"
SETS = SENESCENCE_SIGNATURES + [
    P53_SET, "HALLMARK_P53_PATHWAY", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_APOPTOSIS", "HALLMARK_HYPOXIA", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
    "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INFLAMMATORY_RESPONSE"]
MAIN = "SenCat_ML_all"
REF_DAY, REF_Q = "D0", 0.99  # senescent-like = above the 99th percentile of D0 nuclei of the same cell type
MIN_REF = 200                # otherwise fall back to the global D0 threshold
THIN_SETS = [MAIN, P53_SET, "HALLMARK_P53_PATHWAY", "HALLMARK_E2F_TARGETS", "SenMayo"]


def main():
    adata = sc.read_h5ad(RES / f"{TISSUE}_annotated.h5ad")
    sigs = json.loads((RES / "signatures.json").read_text())
    gene_sets = {k: sigs[k] for k in SETS}
    C = adata.layers["counts"].tocsr()
    obs = adata.obs[["sample", "day", "day_label", GROUP, "total_counts", "n_genes_by_counts"]].copy()
    obs["log10_umi"] = np.log10(obs.total_counts)

    detected = np.asarray((C > 0).mean(axis=0)).ravel()
    cov = pd.DataFrame([dict(signature=k, n_genes=len(v), n_in_matrix=int(np.isin(v, adata.var_names).sum()),
                             n_detected_ge1pct=int((detected[adata.var_names.get_indexer([g for g in v if g in adata.var_names])] >= 0.01).sum()))
                        for k, v in gene_sets.items()])
    cov.to_csv(OUT / "signature_coverage.tsv", sep="\t", index=False)
    print(cov.to_string(), flush=True)

    auc = aucell(C, adata.var_names, gene_sets, seed=SEED)
    for k in SETS:
        obs[f"auc_{k}"] = auc[k].values
        obs[f"adj_{k}"] = residualize(auc[k].values.astype(float), obs.log10_umi.values, obs[GROUP])
        # sensitivity: depth curve estimated within libraries (library intercepts), so that a real difference
        # between shallow and deep libraries is not absorbed by the curve
        obs[f"adjlib_{k}"] = residualize(auc[k].values.astype(float), obs.log10_umi.values, obs[GROUP], fixed=obs["sample"].values)
    # The same score without the zero-count part (only detected genes ranked), to show how much of the depth
    # dependence comes from the treatment of undetected genes.
    obs[f"auc_ignore0_{MAIN}"] = aucell(C, adata.var_names, {MAIN: gene_sets[MAIN]}, seed=SEED, zeros="ignore")[MAIN].values
    # depth dependence of the main score before / after correction (Spearman within cell type)
    dep = obs.groupby(GROUP, observed=True).apply(lambda d: pd.Series(dict(
        rho_raw=stats.spearmanr(d.log10_umi, d[f"auc_{MAIN}"])[0], rho_raw_ignore_zeros=stats.spearmanr(d.log10_umi, d[f"auc_ignore0_{MAIN}"])[0],
        rho_adj=stats.spearmanr(d.log10_umi, d[f"adj_{MAIN}"])[0], n=len(d))))
    dep.to_csv(OUT / "depth_dependence.tsv", sep="\t")
    print(dep.to_string(), flush=True)
    # how many nuclei detect fewer genes than the AUCell window (so that zero-count genes enter the window)
    win = auc_window(C.shape[1])
    below = pd.Series(obs.n_genes_by_counts.values < win, index=obs.index)
    aw = below.groupby(obs["sample"].values).mean().mul(100).rename("pct_nuclei_below_window").reset_index().rename(columns={"index": "sample"})
    aw.loc[len(aw)] = ["ALL", 100 * below.mean()]
    aw.insert(1, "window_genes", win)
    aw.to_csv(OUT / "aucell_window.tsv", sep="\t", index=False)

    # senescent-like calls: cell-type aware D0 reference threshold
    is_ref = (obs.day_label == REF_DAY).values
    call, thr = reference_calls(obs[f"adj_{MAIN}"].values, obs[GROUP], is_ref, REF_Q, MIN_REF)
    obs["sen_thr"], obs["sen_like"] = thr, call
    # sensitivity: within-library depth curve + every D0 library weighted equally in the threshold
    call_lib, _ = reference_calls(obs[f"adjlib_{MAIN}"].values, obs[GROUP], is_ref, REF_Q, MIN_REF, balance=obs["sample"].values)
    obs["sen_like_lib"] = call_lib
    obs.to_csv(OUT / "cell_scores.tsv.gz", sep="\t")

    # Leave-one-D0-library-out: the ~1 % call rate at D0 is a consequence of the threshold definition. Calibrating
    # the threshold on the other D0 libraries gives the call rate of a D0 library that did not set its own threshold,
    # i.e. the baseline against which treated libraries should be read.
    loo = []
    for lib in sorted(obs["sample"][is_ref].unique()):
        held = (obs["sample"] == lib).values
        c2, _ = reference_calls(obs[f"adj_{MAIN}"].values, obs[GROUP], is_ref & ~held, REF_Q, MIN_REF)
        loo.append(dict(sample=lib, n=int(held.sum()), pct_called_in_sample_threshold=100 * call[held].mean(),
                        pct_called_held_out=100 * c2[held].mean(),
                        pct_called_other_days_with_this_threshold=100 * c2[~is_ref].mean()))
    pd.DataFrame(loo).to_csv(OUT / "d0_leave_one_out.tsv", sep="\t", index=False)
    print(pd.DataFrame(loo).round(2).to_string(), flush=True)

    agg = {"n": ("sen_like", "size"), "frac_sen_like": ("sen_like", "mean"), "frac_sen_like_lib": ("sen_like_lib", "mean"),
           "median_umi": ("total_counts", "median")}
    for k in SETS:
        agg[f"mean_auc_{k}"] = (f"auc_{k}", "mean")
        agg[f"mean_adj_{k}"] = (f"adj_{k}", "mean")
        agg[f"mean_adjlib_{k}"] = (f"adjlib_{k}", "mean")
    summ = obs.groupby([GROUP, "sample", "day", "day_label"], observed=True).agg(**agg).reset_index()
    summ.to_csv(OUT / "sample_celltype_scores.tsv", sep="\t", index=False)
    allc = obs.groupby(["sample", "day", "day_label"], observed=True).agg(**agg).reset_index()
    allc.insert(0, GROUP, "All nuclei")
    allc.to_csv(OUT / "sample_all_scores.tsv", sep="\t", index=False)

    # statistics on library-level values (n = 2-3 libraries per day): linear trend over days and D6 vs D0
    rows = []
    for ct, d in pd.concat([summ, allc]).groupby(GROUP, observed=True):
        d = d[d.n >= MIN_NUCLEI]
        if d.day_label.nunique() < 4:
            continue
        for k in ["frac_sen_like", "frac_sen_like_lib"] + [f"mean_adj_{s}" for s in SETS] + [f"mean_adjlib_{s}" for s in SETS]:
            y = d[k].values.astype(float)
            lr = stats.linregress(d.day.values.astype(float), y)
            a, b1, b = y[d.day_label == "D0"], y[d.day_label == "D1"], y[d.day_label == LATE_DAY]
            t = stats.ttest_ind(b, a, equal_var=False) if len(a) >= 2 and len(b) >= 2 else (np.nan, np.nan)
            t1 = stats.ttest_ind(b1, a, equal_var=False) if len(a) >= 2 and len(b1) >= 2 else (np.nan, np.nan)
            rows.append(dict(cell_type=ct, metric=k, slope_per_day=lr.slope, trend_r=lr.rvalue, trend_p=lr.pvalue,
                             mean_D0=a.mean() if len(a) else np.nan, mean_D1=b1.mean() if len(b1) else np.nan,
                             **{f"mean_{LATE_DAY}": b.mean() if len(b) else np.nan},
                             welch_p_D1_vs_D0=t1[1], **{f"welch_p_{LATE_DAY}_vs_D0": t[1]}, n_libraries=len(d)))
    pd.DataFrame(rows).to_csv(OUT / "trend_stats.tsv", sep="\t", index=False)

    # depth-matched sensitivity analysis: nuclei with >= THIN_UMI UMIs are thinned to exactly THIN_UMI UMIs
    rng = np.random.default_rng(SEED)
    T, keep = thin(C, THIN_UMI, rng)
    tauc = aucell(T, adata.var_names, {k: gene_sets[k] for k in THIN_SETS}, seed=SEED)
    to = obs.iloc[keep][["sample", "day", "day_label", GROUP]].reset_index(drop=True)
    to = pd.concat([to, tauc.add_prefix("thin_")], axis=1)
    to["thin_n_genes"] = np.diff(T.indptr)
    # calls at equal depth: no depth correction needed; threshold = 99th percentile of thinned D0 nuclei of the cell type
    tcall, _ = reference_calls(to[f"thin_{MAIN}"].values, to[GROUP], (to.day_label == REF_DAY).values, REF_Q, MIN_REF)
    to["thin_frac_called"] = tcall.astype(float)
    cols = {c: (c, "mean") for c in to.columns if c.startswith("thin_") and c != "thin_n_genes"}
    ts = to.groupby([GROUP, "sample", "day", "day_label"], observed=True).agg(
        n=("thin_n_genes", "size"), genes_at_equal_depth=("thin_n_genes", "mean"), **cols).reset_index()
    ta = to.groupby(["sample", "day", "day_label"], observed=True).agg(
        n=("thin_n_genes", "size"), genes_at_equal_depth=("thin_n_genes", "mean"), **cols).reset_index()
    ta.insert(0, GROUP, "All nuclei")
    pd.concat([ts, ta]).to_csv(OUT / "thinned_scores.tsv", sep="\t", index=False)
    rows = []
    for c in cols:
        lr = stats.linregress(ta.day.values.astype(float), ta[c].values)
        a, b1, b6 = ta[c][ta.day_label == "D0"], ta[c][ta.day_label == "D1"], ta[c][ta.day_label == LATE_DAY]
        rows.append(dict(metric=c, mean_D0=a.mean(), mean_D1=b1.mean(), **{f"mean_{LATE_DAY}": b6.mean()}, trend_p=lr.pvalue,
                         welch_p_D1_vs_D0=stats.ttest_ind(b1, a, equal_var=False).pvalue,
                         **{f"welch_p_{LATE_DAY}_vs_D0": stats.ttest_ind(b6, a, equal_var=False).pvalue}))
    pd.DataFrame(rows).to_csv(OUT / "thinned_stats.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string())
    print("kept for thinning:", len(keep), "of", C.shape[0])
    print("SEN_DONE")


if __name__ == "__main__":
    main()
