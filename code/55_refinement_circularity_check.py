#!/usr/bin/env python3
"""Step 55 - Does the label-supervised signature refinement of the original pipeline create the
time-dependent increase of "senescent" cells by construction?

The authors' workflow (Zenodo 10.5281/zenodo.19203645, snRNAseq/02_senescence_classification.R) refines the
starting gene list before scoring:
  1. drop genes that are higher in the reference condition (Day 0) than in the rest in any cluster;
  2. fit an elastic-net logistic regression "Day 0 = 0 / every other day = 1" on the remaining genes
     (0.5 % of Day-0 cells flipped to 1, Day-0 cells down-weighted to 0.1), keep positive coefficients;
  3. keep <= 400 genes ranked by z(coef) + 0.5 z(detection rate);
  4. AUCell on the refined list -> depth residualisation within cluster -> call cells above the 99th
     percentile of Day-0 cells of the same cluster.
Steps 1-3 use the condition label that the final read-out is compared across. This script re-implements the
LOGIC of the procedure in Python and applies it to
  (a) the SenCat 'ML all' list with Day 0 as reference (the published setting),
  (b) random gene lists of the same size and detection-rate distribution that contain no gene of any
      senescence signature, and
  (c) the SenCat list with Day 6 as the 'reference' (mirror control: are Day-0 cells then 'senescent'?).
If (b) and (c) also produce an apparent increase, a refined score that rises after treatment is not specific to
senescence genes: the refinement selects whatever differs between the reference day and the other days.
A fourth evaluation refines the list and sets the threshold on a subset of libraries and reads the result on
libraries that were used for neither (one per day), to separate nucleus-level over-fitting from differences
between days that generalise to new libraries. (The depth curve, which uses no label, is fitted on all nuclei.)

The original R script itself is run, unmodified, in steps 90-95 (93_run_authors_workflow.sh); the two give the
same picture (95_r_check_summary.py). This Python version is kept as an independent implementation and for the
held-out-library evaluation, which the R script cannot do.

This is NOT a numerical reproduction of the published analysis. Differences from the R workflow:
  * elastic net: scikit-learn SGDClassifier run for a fixed 30 epochs (convergence warnings are silenced) instead
    of glmnet coordinate descent; three fixed penalty values and 3-fold CV instead of a 100-value lambda path and
    10-fold CV; a 1-SE rule computed on 3 folds;
  * features scaled by an unweighted SD without centring (glmnet: weighted standardisation);
  * the elastic net is fitted on a random subset of 50,000 nuclei;
  * step 1 uses a Welch-type statistic with a normal approximation and BH correction among the candidate genes
    instead of Seurat FindMarkers (Wilcoxon, log2FC and detection thresholds, Bonferroni);
  * as in the R script, genes detected in too few nuclei are dropped before the fit, and the detection-rate
    threshold of the final ranking is relaxed when fewer than 400 genes pass it;
  * depth correction by a cubic regression spline instead of mgcv GAM, linear below 300 nuclei per cell type;
  * AUCell re-implemented (scoring.py), groups are annotated cell types instead of the authors' clusters;
  * the input object is this analysis (own QC, 14 libraries), not the authors' Seurat object.
Absolute percentages therefore cannot be compared with the paper; only the comparison between gene lists that
were processed identically inside this script is interpreted.

Outputs results/senescence/refinement_check_by_library.tsv, refinement_check_genes.tsv
        figures/sen_refinement_check.png
"""
from __future__ import annotations

import json
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

from common import N_RANDOM_LISTS as N_RANDOM
from common import EXCLUDED_LIBRARIES, LATE_DAY
from common import TISSUE
from common import DAY_COLORS, DAY_LABELS, P53_SET, RES, SEED, SENESCENCE_SIGNATURES, savefig

warnings.filterwarnings("ignore")
OUT = RES / "senescence"
GROUP = "cell_type"
FORCED_FRAC_REF, REF_WEIGHT, L1_RATIO, TOP_K, MIN_DET, W_DET, REF_Q, MIN_REF = 0.005, 0.1, 0.8, 400, 0.02, 0.5, 0.99, 200
ALPHAS = [3e-4, 1e-3, 3e-3]
FIT_CELLS = 50000   # nuclei used to fit the elastic net (simple random subset; scoring uses all nuclei)
# one library per day, used for neither refinement nor threshold (replicate 3, or 2 where 3 was excluded)
HELD_OUT = [f"{d}_r3" if f"{d}_r3" not in EXCLUDED_LIBRARIES else f"{d}_r2" for d in DAY_LABELS]


def ref_up_genes(X, groups, is_ref, min_cells=50, min_side=20) -> np.ndarray:
    """Boolean mask of genes significantly higher in the reference than in the rest in at least one group
    (Welch-type statistic on log-normalised values with a normal approximation - the groups have hundreds to
    thousands of nuclei -, BH < 0.05 within group; stands in for Seurat FindMarkers)."""
    bad = np.zeros(X.shape[1], dtype=bool)
    X64 = X.astype(np.float64)
    for _, idx in pd.Series(groups).groupby(np.asarray(groups)).indices.items():
        r = idx[is_ref[idx]]
        o = idx[~is_ref[idx]]
        if len(idx) < min_cells or len(r) < min_side or len(o) < min_side:
            continue
        A, B = X64[r], X64[o]
        n1, n2 = len(r), len(o)
        m1, m2 = np.asarray(A.mean(0)).ravel(), np.asarray(B.mean(0)).ravel()
        v1 = np.maximum(np.asarray(A.multiply(A).mean(0)).ravel() - m1 ** 2, 0.0) * (n1 / max(n1 - 1, 1))
        v2 = np.maximum(np.asarray(B.multiply(B).mean(0)).ravel() - m2 ** 2, 0.0) * (n2 / max(n2 - 1, 1))
        se = np.sqrt(v1 / n1 + v2 / n2)
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(se > 0, (m1 - m2) / se, np.sign(m1 - m2) * np.inf)
            t = np.where(np.isnan(t), 0.0, t)
        p = 2 * stats.norm.sf(np.abs(t))
        bad |= (stats.false_discovery_control(p) < 0.05) & (m1 > m2)
    return bad


def rank_refined_candidates(c2: pd.DataFrame, w_det: float = W_DET, top_k: int = TOP_K) -> pd.DataFrame:
    """Rank positive-coefficient candidate genes by z(coef) + w_det * z(det) without NaN collapse."""
    z_coef = np.nan_to_num(stats.zscore(c2["coef"].to_numpy(dtype=np.float64)), nan=0.0)
    z_det = np.nan_to_num(stats.zscore(c2["det"].to_numpy(dtype=np.float64)), nan=0.0)
    return c2.assign(rank_score=z_coef + w_det * z_det).sort_values("rank_score", ascending=False).head(top_k)


def refine(X, genes, groups, is_ref, rng) -> pd.DataFrame:
    """Steps 1-3 of the original workflow; returns the refined signature with coefficients."""
    from sklearn.linear_model import SGDClassifier
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import StratifiedKFold

    n = X.shape[0]
    keep = ~ref_up_genes(X, groups, is_ref)
    det = np.asarray((X > 0).mean(0)).ravel()
    keep &= det * n >= max(30, round(0.001 * n))
    y = (~is_ref).astype(int)
    ref_idx = np.where(is_ref)[0]
    y[rng.choice(ref_idx, max(1, round(FORCED_FRAC_REF * len(ref_idx))), replace=False)] = 1
    w = np.where(is_ref, REF_WEIGHT, 1.0)
    fit = rng.choice(n, min(FIT_CELLS, n), replace=False)
    Xf = X[fit][:, keep].tocsr()
    Xf64 = Xf.astype(np.float64)
    sd = np.sqrt(np.maximum(np.asarray(Xf64.multiply(Xf64).mean(0)).ravel() - np.asarray(Xf64.mean(0)).ravel() ** 2, 0.0))
    sd[sd == 0] = 1.0
    Xs = Xf @ sp.diags(1.0 / sd)
    yf, wf = y[fit], w[fit]
    cv = []
    for a in ALPHAS:   # 3-fold CV AUC, then the '1-SE' rule: strongest penalty within one SE of the best
        aucs = []
        for tr, te in StratifiedKFold(3, shuffle=True, random_state=SEED).split(Xs, yf):
            m = SGDClassifier(loss="log_loss", penalty="elasticnet", alpha=a, l1_ratio=L1_RATIO, max_iter=30, tol=1e-4, random_state=SEED)
            m.fit(Xs[tr], yf[tr], sample_weight=wf[tr])
            aucs.append(roc_auc_score(yf[te], m.decision_function(Xs[te]), sample_weight=wf[te]))
        cv.append((a, np.mean(aucs), np.std(aucs) / np.sqrt(3)))
    best = max(cv, key=lambda r: r[1])
    alpha = max(a for a, mu, _ in cv if mu >= best[1] - best[2])
    m = SGDClassifier(loss="log_loss", penalty="elasticnet", alpha=alpha, l1_ratio=L1_RATIO, max_iter=30, tol=1e-4, random_state=SEED)
    m.fit(Xs, yf, sample_weight=wf)
    co = pd.DataFrame(dict(gene=np.asarray(genes)[keep], coef=m.coef_.ravel() / sd, det=det[keep]))
    co = co[co.coef > 0]
    c2 = co[co.det >= MIN_DET]
    if len(c2) < TOP_K:
        c2 = co[co.det >= max(0.01, MIN_DET / 2)]
    c2 = rank_refined_candidates(c2, W_DET, TOP_K)
    c2.attrs.update(cv_auc=best[1], alpha=alpha, n_start=len(genes), n_after_filter=int(keep.sum()))
    return c2


def main():
    import scanpy as sc
    from scoring import aucell, matched_random_gene_lists, reference_calls, residualize

    adata = sc.read_h5ad(RES / f"{TISSUE}_annotated.h5ad")
    sigs = json.loads((RES / "signatures.json").read_text())
    obs = adata.obs
    groups = obs[GROUP].astype(str).values
    logd = np.log10(obs.total_counts.values)
    C = adata.layers["counts"].tocsr()
    rng = np.random.default_rng(SEED)

    sen = [g for g in sigs["SenCat_ML_all"] if g in adata.var_names]
    # random lists matched to the detection-rate distribution of the SenCat list; no gene of any senescence
    # signature or p53 set, no mitochondrial / ribosomal gene
    exclude = set().union(*[sigs[k] for k in SENESCENCE_SIGNATURES + [P53_SET, "HALLMARK_P53_PATHWAY"]])
    exclude |= set(adata.var_names[adata.var["mt"].values | adata.var["ribo"].values])
    det_all = pd.Series(np.asarray((C > 0).mean(0)).ravel(), index=adata.var_names)
    runs = [("SenCat ML all (ref = D0)", sen, "D0")]
    for i, pick in enumerate(matched_random_gene_lists(det_all, sen, exclude, N_RANDOM, rng)):
        runs.append((f"random genes #{i + 1} (ref = D0)", pick, "D0"))
    runs.append((f"SenCat ML all (ref = {LATE_DAY}, mirror)", sen, LATE_DAY))

    lib_rows, gene_rows = [], []
    held = obs["sample"].astype(str).isin(HELD_OUT).values
    assert set(HELD_OUT) <= set(obs["sample"].astype(str)), "held-out library names not found"
    train = np.where(~held)[0]
    for name, genes, ref in runs:
        is_ref = (obs.day_label == ref).values
        X = adata[:, genes].X.tocsr()
        sig = refine(X, genes, groups, is_ref, rng)
        # held-out evaluation: refinement and threshold from the training libraries only
        sig_ho = refine(X[train], genes, groups[train], is_ref[train], rng)
        auc = aucell(C, adata.var_names, {"s": list(sig_ho.gene)}, seed=SEED)["s"].values.astype(float)
        adj = residualize(auc, logd, obs[GROUP])
        call, _ = reference_calls(adj, obs[GROUP], is_ref & ~held, REF_Q, MIN_REF)
        d = pd.DataFrame(dict(sample=obs["sample"].values, day=obs["day"].values, day_label=obs["day_label"].astype(str).values, call=call, adj=adj))
        lib = d.groupby(["sample", "day", "day_label"], observed=True).agg(pct_called=("call", lambda v: 100 * v.mean()), mean_adj=("adj", "mean")).reset_index()
        lib.insert(0, "scoring", "refined on training libraries")
        lib.insert(0, "run", name)
        lib_rows.append(lib)
        ho = lib[lib["sample"].astype(str).isin(HELD_OUT)].set_index("day_label").pct_called.reindex(DAY_LABELS).round(2).to_dict()
        print(f"{name}: held-out libraries % called {ho} | refined genes {len(sig_ho)}", flush=True)
        # unrefined list scored the same way, for comparison
        for label, gl in (("refined (label-supervised)", list(sig.gene)), ("unrefined (as published)", list(genes))):
            auc = aucell(C, adata.var_names, {"s": gl}, seed=SEED)["s"].values.astype(float)
            adj = residualize(auc, logd, obs[GROUP])
            call, _ = reference_calls(adj, obs[GROUP], is_ref, REF_Q, MIN_REF)
            d = pd.DataFrame(dict(sample=obs["sample"].values, day=obs["day"].values, day_label=obs["day_label"].astype(str).values, call=call, adj=adj))
            lib = d.groupby(["sample", "day", "day_label"], observed=True).agg(pct_called=("call", lambda v: 100 * v.mean()), mean_adj=("adj", "mean")).reset_index()
            lib.insert(0, "scoring", label)
            lib.insert(0, "run", name)
            lib_rows.append(lib)
        s = sig.copy()
        s.insert(0, "run", name)
        gene_rows.append(s)
        pc = lib_rows[-2].groupby("day_label").pct_called.mean().reindex(DAY_LABELS).round(2).to_dict()
        print(f"{name}: start {sig.attrs['n_start']} -> filter {sig.attrs['n_after_filter']} -> refined {len(sig)} | cv AUC {sig.attrs['cv_auc']:.3f} | % called (refined) {pc}", flush=True)
    lib = pd.concat(lib_rows)
    lib["held_out_library"] = lib["sample"].astype(str).isin(HELD_OUT)
    lib.to_csv(OUT / "refinement_check_by_library.tsv", sep="\t", index=False)
    genes_out = pd.concat(gene_rows)
    genes_out.to_csv(OUT / "refinement_check_genes.tsv", sep="\t", index=False)

    # ---- figure ----
    xs = {d: i for i, d in enumerate(DAY_LABELS)}
    panels = [("SenCat ML all (ref = D0)", "unrefined (as published)", "SenCat ML all, unrefined\n(reference D0)"),
              ("SenCat ML all (ref = D0)", "refined (label-supervised)", "SenCat ML all, refined on\n'D0 vs other days' (original workflow)"),
              ("RANDOM", "refined (label-supervised)", f"{N_RANDOM} random non-senescence gene lists,\nsame refinement (reference D0)"),
              (f"SenCat ML all (ref = {LATE_DAY}, mirror)", "refined (label-supervised)", f"SenCat ML all, refined with\n{LATE_DAY} as 'reference' (mirror control)")]
    fig, axes = plt.subplots(1, 4, figsize=(18, 4.4), sharey=True)
    jit = np.random.default_rng(1)
    for ax, (run, scoring, title) in zip(axes, panels):
        d = lib[(lib.scoring == scoring) & (lib.run.str.startswith("random") if run == "RANDOM" else lib.run == run)]
        ax.scatter(d.day_label.map(xs) + jit.uniform(-0.12, 0.12, len(d)), d.pct_called, c=d.day_label.map(DAY_COLORS), s=30, ec="k", lw=0.4, zorder=3)
        m = d.groupby("day_label").pct_called.mean().reindex(DAY_LABELS)
        ax.plot(range(len(DAY_LABELS)), m.values, color="k", lw=1.2)
        ax.axhline(1, color="grey", ls=":", lw=0.8)
        ax.set_xticks(range(len(DAY_LABELS)), DAY_LABELS)
        ax.set_title(title, fontsize=10)
    axes[0].set_ylabel("% nuclei called 'senescent' per library\n(> 99th percentile of the reference day)")
    fig.tight_layout()
    savefig(fig, "sen_refinement_check.png")
    top = genes_out[genes_out.run == "SenCat ML all (ref = D0)"].head(40).gene.tolist()
    print("top refined SenCat genes:", " ".join(top))
    print("REFINE_DONE")


if __name__ == "__main__":
    main()
