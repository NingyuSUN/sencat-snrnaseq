#!/usr/bin/env python3
"""Step 62 - Figures for the senescence scoring (reads results/senescence/* and the annotated object)."""
from __future__ import annotations

import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from annotation import CELLTYPE_COLORS, CELLTYPE_ORDER
from common import DAY_COLORS, DAY_LABELS, MIN_NUCLEI, P53_SET, RES, SENESCENCE_SIGNATURES, THIN_UMI, savefig
from common import LATE_DAY
from common import TISSUE

warnings.filterwarnings("ignore")
S = RES / "senescence"
cell = pd.read_csv(S / "cell_scores.tsv.gz", sep="\t", index_col=0)
summ = pd.read_csv(S / "sample_celltype_scores.tsv", sep="\t")
allc = pd.read_csv(S / "sample_all_scores.tsv", sep="\t")
thin = pd.read_csv(S / "thinned_scores.tsv", sep="\t")
trend = pd.read_csv(S / "trend_stats.tsv", sep="\t")
MAIN = "SenCat_ML_all"
cts = [c for c in CELLTYPE_ORDER if c in set(cell.cell_type)]
rng = np.random.default_rng(0)
xs = {d: i for i, d in enumerate(DAY_LABELS)}


def dots(ax, d, col, title, ylabel=None):
    x = d.day_label.map(xs).values + rng.uniform(-0.09, 0.09, len(d))
    ax.scatter(x, d[col].values, c=d.day_label.map(DAY_COLORS).values, s=34, ec="k", lw=0.4, zorder=3)
    m = d.groupby("day_label")[col].mean().reindex(DAY_LABELS)
    ax.plot(range(len(DAY_LABELS)), m.values, color="k", lw=1.1)
    ax.set_xticks(range(len(DAY_LABELS)), DAY_LABELS, fontsize=8)
    ax.set_title(title, fontsize=9)
    if ylabel:
        ax.set_ylabel(ylabel)


# ---- depth dependence of the AUCell score and its correction ----
fig, axes = plt.subplots(1, 4, figsize=(18, 4.2))
sub = cell.iloc[rng.permutation(len(cell))[:60000]]
for ax, col, title in ((axes[0], f"auc_{MAIN}", "raw AUCell-type score (SenCat ML all)"), (axes[1], f"adj_{MAIN}", "depth-corrected (spline within cell type)")):
    ax.hexbin(sub.log10_umi, sub[col], gridsize=70, bins="log", cmap="magma_r", mincnt=1)
    r = np.corrcoef(cell.log10_umi.rank(), cell[col].rank())[0, 1]   # all nuclei (the hexbin shows a 60,000-nucleus subsample)
    ax.set_title(f"{title}\nSpearman rho = {r:.2f}", fontsize=10)
    ax.set_xlabel("log10 UMI per nucleus"); ax.set_ylabel("score")
dots(axes[2], allc, f"mean_auc_{MAIN}", "library mean, raw AUCell-type score\n(all nuclei)", "mean score")
ax = axes[2].twinx()
ax.plot(allc.day_label.map(xs).values, allc.median_umi.values, "x", color="#1f78b4", ms=7)
ax.set_ylabel("median UMI of library (x)", color="#1f78b4"); ax.spines["right"].set_visible(True)
dots(axes[3], allc, f"mean_adj_{MAIN}", "library mean, depth-corrected\n(all nuclei)", "mean corrected score")
axes[3].axhline(0, color="grey", lw=0.6, ls=":")
fig.tight_layout()
savefig(fig, "sen_depth_correction.png")

# ---- benchmark of signatures: library-level mean corrected score, standardised to the D0 libraries ----
SIGS = SENESCENCE_SIGNATURES + [P53_SET, "HALLMARK_P53_PATHWAY", "HALLMARK_E2F_TARGETS"]
fig, axes = plt.subplots(2, 5, figsize=(18, 7))
for ax, k in zip(axes.flat, SIGS):
    t = trend[(trend.cell_type == "All nuclei") & (trend.metric == f"mean_adj_{k}")]
    p = t.trend_p.iloc[0] if len(t) else np.nan
    w = t[f"welch_p_{LATE_DAY}_vs_D0"].iloc[0] if len(t) else np.nan
    dots(ax, allc, f"mean_adj_{k}", f"{k.replace('HALLMARK_', 'Hallmark ')}\ntrend p={p:.2g}; {LATE_DAY} vs D0 p={w:.2g}")
    ax.axhline(0, color="grey", lw=0.6, ls=":")
fig.supylabel("library mean of depth-corrected AUCell-type score (all nuclei)")
fig.tight_layout()
savefig(fig, "sen_signature_benchmark.png")

# ---- senescent-like fraction by cell type and day ----
big = summ[summ.n >= MIN_NUCLEI]
M = big.groupby(["cell_type", "day_label"]).frac_sen_like.mean().unstack().reindex(index=cts, columns=DAY_LABELS) * 100
fig = plt.figure(figsize=(18, 8))
gs = fig.add_gridspec(3, 7, width_ratios=[1.5, 0.15, 1, 1, 1, 1, 1])
ax = fig.add_subplot(gs[:, 0])
ax.imshow(M.values, cmap="YlOrRd", vmin=0, vmax=max(6, np.nanpercentile(M.values, 98)), aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if not np.isnan(M.values[i, j]):
            ax.text(j, i, f"{M.values[i, j]:.1f}", ha="center", va="center", fontsize=8)
ax.set_xticks(range(len(DAY_LABELS)), DAY_LABELS); ax.set_yticks(range(len(cts)), cts)
ax.set_title("% senescent-like nuclei\n(SenCat ML all, > 99th pct of D0, mean of libraries)", fontsize=10)
t = trend[trend.metric == "frac_sen_like"].set_index("cell_type")
top = [c for c in t.sort_values("trend_p").index if c != "All nuclei"][:14]
d = allc.copy(); d["pct"] = d.frac_sen_like * 100
a = fig.add_subplot(gs[0, 2])
dots(a, d, "pct", f"All nuclei\ntrend p={t.loc['All nuclei', 'trend_p']:.2g}", "% sen-like")
for k, ct in enumerate(top):
    a = fig.add_subplot(gs[(k + 1) // 5, 2 + (k + 1) % 5])
    d = big[big.cell_type == ct].copy(); d["pct"] = d.frac_sen_like * 100
    dots(a, d, "pct", f"{ct}\ntrend p={t.loc[ct, 'trend_p']:.2g}", "% sen-like" if (k + 1) % 5 == 0 else None)
    a.set_ylim(bottom=0)
fig.tight_layout()
savefig(fig, "sen_fraction_by_celltype.png")

# ---- depth-matched (thinned) sensitivity analysis ----
ta = thin[thin.cell_type == "All nuclei"]
cols = [c for c in thin.columns if c.startswith("thin_")]
fig, axes = plt.subplots(1, len(cols) + 1, figsize=(3.6 * (len(cols) + 1), 3.9))
how = f"(nuclei >= {THIN_UMI} UMI, thinned to {THIN_UMI})"
dots(axes[0], ta, "genes_at_equal_depth", f"genes detected per nucleus\nat equal depth ({THIN_UMI} UMI)", "genes")
for ax, c in zip(axes[1:], cols):
    if c == "thin_frac_called":   # fraction of nuclei above the 99th percentile of the thinned D0 nuclei of the same cell type
        dots(ax, ta, c, f"fraction called, SenCat_ML_all\n{how}", "fraction of nuclei")
    else:
        dots(ax, ta, c, c.replace("thin_", "").replace("HALLMARK_", "Hallmark ") + f"\n{how}",
             "mean AUCell-type score" if c == cols[0] else None)
fig.tight_layout()
savefig(fig, "sen_thinned_sensitivity.png")

# ---- where are the senescent-like nuclei? UMAP per day ----
adata = sc.read_h5ad(RES / f"{TISSUE}_annotated.h5ad", backed="r")
U = pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names, columns=["x", "y"]).reindex(cell.index)
fig, axes = plt.subplots(1, len(DAY_LABELS), figsize=(4 * len(DAY_LABELS), 4.3))
for ax, dl in zip(axes, DAY_LABELS):
    m = (cell.day_label == dl).values
    ax.scatter(U.x, U.y, c="#ececec", s=0.3, lw=0, rasterized=True)
    ax.scatter(U.x[m & ~cell.sen_like.values], U.y[m & ~cell.sen_like.values], c="#bdbdbd", s=0.5, lw=0, rasterized=True)
    mm = m & cell.sen_like.values
    ax.scatter(U.x[mm], U.y[mm], c=cell.cell_type[mm].map(CELLTYPE_COLORS).values, s=5, lw=0, rasterized=True)
    ax.set_title(f"{dl}: {mm.sum():,} / {m.sum():,} nuclei called ({100 * mm.sum() / m.sum():.1f} %)", fontsize=10)   # libraries pooled
    ax.set_xticks([]); ax.set_yticks([])
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
fig.tight_layout()
savefig(fig, "sen_umap_by_day.png")
print("SEN_FIG_DONE")
