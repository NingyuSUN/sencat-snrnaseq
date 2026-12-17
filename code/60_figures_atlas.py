#!/usr/bin/env python3
"""Step 60 - Figures for integration, annotation and composition (reads results/lung_annotated.h5ad)."""
from __future__ import annotations

import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from adjustText import adjust_text

from annotation import CELLTYPE_COLORS, DOTPLOT_MARKERS
from common import DAY_COLORS, DAY_LABELS, FIG, RES, savefig
from common import TISSUE

warnings.filterwarnings("ignore")
adata = sc.read_h5ad(RES / f"{TISSUE}_annotated.h5ad")
obs = adata.obs
rng = np.random.default_rng(0)
perm = rng.permutation(adata.n_obs)
U = adata.obsm["X_umap"]
U0 = adata.obsm["X_umap_unintegrated"]
cts = list(obs.cell_type.cat.categories)


def scatter(ax, xy, c, title, **kw):
    s = ax.scatter(xy[perm, 0], xy[perm, 1], c=c[perm] if not isinstance(c, str) else c, s=0.6, lw=0, rasterized=True, **kw)
    ax.set_title(title, fontsize=11)
    ax.set_xticks([]); ax.set_yticks([])
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    return s


# ---- integration: before / after Harmony ----
fig, axes = plt.subplots(2, 3, figsize=(15, 9.4))
daycol = obs.day_label.astype(str).map(DAY_COLORS).values
depth = np.log10(obs.total_counts.values)
ctcol = obs.cell_type.astype(str).map(CELLTYPE_COLORS).values
for row, (xy, name) in enumerate(((U0, "PCA (no integration)"), (U, "Harmony (by library)"))):
    scatter(axes[row, 0], xy, daycol, f"{name}: time point")
    s = scatter(axes[row, 1], xy, depth, f"{name}: log10 UMI", cmap="viridis", vmin=2.5, vmax=4)
    scatter(axes[row, 2], xy, ctcol, f"{name}: annotated cell type")
    fig.colorbar(s, ax=axes[row, 1], shrink=0.6, pad=0.01)
axes[0, 0].legend(handles=[plt.Line2D([], [], marker="o", ls="", color=DAY_COLORS[d], label=d) for d in DAY_LABELS],
                  loc="lower left", frameon=False, fontsize=9, markerscale=1.2)
fig.tight_layout()
savefig(fig, "umap_integration.png")

# ---- annotated UMAP ----
fig, ax = plt.subplots(figsize=(9.5, 8))
scatter(ax, U, ctcol, f"Mouse {TISSUE} snRNA-seq, {adata.n_obs:,} nuclei, {len(cts)} cell types")
texts = []
for ct in cts:
    m = (obs.cell_type == ct).values
    x, y = np.median(U[m], axis=0)
    texts.append(ax.text(x, y, f"{ct} ({m.sum():,})", fontsize=8.5, ha="center", va="center", weight="bold",
                         bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75)))
adjust_text(texts, ax=ax, expand=(1.05, 1.25), arrowprops=dict(arrowstyle="-", color="k", lw=0.5))
savefig(fig, "umap_celltype.png")

# ---- UMAP split by day ----
fig, axes = plt.subplots(1, len(DAY_LABELS), figsize=(4 * len(DAY_LABELS), 4.3))
for ax, d in zip(axes, DAY_LABELS):
    m = (obs.day_label == d).values
    ax.scatter(U[:, 0], U[:, 1], c="#e6e6e6", s=0.3, lw=0, rasterized=True)
    ax.scatter(U[m, 0], U[m, 1], c=ctcol[m], s=0.6, lw=0, rasterized=True)
    ax.set_title(f"{d}  (n={m.sum():,}; {obs['sample'][m].nunique()} libraries)")
    ax.set_xticks([]); ax.set_yticks([])
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
fig.tight_layout()
savefig(fig, "umap_by_day.png")

# ---- marker dot plot ----
genes = [g for grp in DOTPLOT_MARKERS.values() for g in grp if g in adata.var_names]
dp = sc.pl.dotplot(adata, {k: [g for g in v if g in adata.var_names] for k, v in DOTPLOT_MARKERS.items()},
                   groupby="cell_type", standard_scale="var", cmap="Reds", show=False, return_fig=True,
                   figsize=(max(14, 0.27 * len(genes)), 0.33 * len(cts) + 1.8))
dp.style(dot_edge_lw=0.2, largest_dot=120)
dp.savefig(FIG / "dotplot_markers.png", dpi=220, bbox_inches="tight")
plt.close("all")
print("saved figures/dotplot_markers.png")

# ---- composition ----
cnt = pd.read_csv(RES / "annotation" / "celltype_counts_by_sample.tsv", sep="\t", index_col=0)[cts]
prop = cnt.div(cnt.sum(axis=1), axis=0) * 100
cs = pd.read_csv(RES / "annotation" / "composition_stats.tsv", sep="\t").set_index("cell_type")
day_of = obs.groupby("sample", observed=True)["day_label"].first().astype(str)
fig = plt.figure(figsize=(20, 7.6))
gs = fig.add_gridspec(3, 6, width_ratios=[3.3, 1.5, 1, 1, 1, 1])
ax = fig.add_subplot(gs[:, 0])
bottom = np.zeros(len(prop))
for ct in cts:
    ax.bar(range(len(prop)), prop[ct].values, bottom=bottom, color=CELLTYPE_COLORS[ct], label=ct, width=0.85)
    bottom += prop[ct].values
ax.set_xticks(range(len(prop)), prop.index, rotation=90)
ax.set_ylabel("% of nuclei in library")
ax.set_title("Cell-type composition per library")
hd, lb = ax.get_legend_handles_labels()
ax.legend(hd[::-1], lb[::-1], fontsize=8, ncol=1, bbox_to_anchor=(1.01, 0.5), loc="center left", frameon=False)
show = cs.sort_values("trend_p").index[:12]
xs = {d: i for i, d in enumerate(DAY_LABELS)}
for k, ct in enumerate(show):
    a = fig.add_subplot(gs[k // 4, 2 + k % 4])
    x = np.array([xs[day_of[s]] for s in prop.index])
    a.scatter(x + rng.uniform(-0.08, 0.08, len(x)), prop[ct].values, c=[DAY_COLORS[day_of[s]] for s in prop.index], s=28, ec="k", lw=0.4, zorder=3)
    mean = prop[ct].groupby(day_of.reindex(prop.index).values).mean().reindex(DAY_LABELS)
    a.plot(range(len(DAY_LABELS)), mean.values, color="k", lw=1)
    a.set_xticks(range(len(DAY_LABELS)), DAY_LABELS, fontsize=8)
    a.set_title(f"{ct}\ntrend p={cs.loc[ct, 'trend_p']:.3g} (FDR {cs.loc[ct, 'trend_fdr']:.2g})", fontsize=8.5)
    a.set_ylim(bottom=0)
    if k % 4 == 0:
        a.set_ylabel("% of nuclei")
fig.tight_layout()
savefig(fig, "composition.png")
print("ATLAS_FIG_DONE")
