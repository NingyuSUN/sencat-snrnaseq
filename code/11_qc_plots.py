#!/usr/bin/env python3
"""Step 11 - QC figures from results/qc/cell_metrics_prefilter.tsv.gz and sample_qc_summary.tsv."""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import DAY_COLORS, RES, savefig

m = pd.read_csv(RES / "qc" / "cell_metrics_prefilter.tsv.gz", sep="\t", index_col=0)
s = pd.read_csv(RES / "qc" / "sample_qc_summary.tsv", sep="\t")
samples = list(s["sample"])
m["log10_umi"] = np.log10(m.total_counts + 1)
m["log10_genes"] = np.log10(m.n_genes_by_counts + 1)
col = {r["sample"]: DAY_COLORS[f"D{r.day}"] for _, r in s.iterrows()}

# ---- Fig QC1: per-sample overview (nuclei, UMI, genes, filter composition) ----
fig, axes = plt.subplots(1, 4, figsize=(17, 4.2), gridspec_kw=dict(width_ratios=[1, 1.25, 1.25, 1.3]))
x = np.arange(len(samples))
ax = axes[0]
ax.bar(x, s.n_cellranger, color=[col[k] for k in samples], alpha=0.35, label="Cell Ranger barcodes")
ax.bar(x, s.n_kept, color=[col[k] for k in samples], label="kept (QC pass, singlet)")
ax.set_xticks(x, samples, rotation=90)
ax.set_ylabel("nuclei")
ax.set_title("Nuclei per sample (light: called, dark: kept)")
for ax, key, lab in ((axes[1], "log10_umi", "UMI per nucleus"), (axes[2], "log10_genes", "genes per nucleus")):
    parts = ax.violinplot([m.loc[m["sample"] == k, key].values for k in samples], positions=x, widths=0.85,
                          showextrema=False, showmedians=True)
    for body, k in zip(parts["bodies"], samples):
        body.set_facecolor(col[k]); body.set_alpha(0.85); body.set_edgecolor("black"); body.set_linewidth(0.4)
    parts["cmedians"].set_color("black")
    ax.set_xticks(x, samples, rotation=90)
    ticks = [100, 300, 1000, 3000, 10000, 30000]
    ax.set_yticks(np.log10(ticks), [str(t) for t in ticks])
    ax.set_ylim(np.log10(40), np.log10(60000))
    ax.set_title(f"{lab} (all Cell Ranger barcodes)")
    if key == "log10_genes":
        ax.axhline(np.log10(200), color="k", ls=":", lw=0.8)
ax = axes[3]
bottom = np.zeros(len(samples))
def only(f):
    return m[f] & ~m[[c for c in ["f_min_genes", "f_high_depth", "f_low_complexity", "f_high_mt", "f_high_ribo"] if c != f]].any(axis=1)
cats = [("kept", m.keep, "#4daf4a"), ("doublet", m.predicted_doublet, "#984ea3"),
        ("<200 genes", m.f_min_genes, "#377eb8"), ("high depth only", only("f_high_depth"), "#ff7f00"),
        ("high %mt only", only("f_high_mt"), "#e41a1c"), ("high %ribo only", only("f_high_ribo"), "#a65628"),
        ("low complexity only", only("f_low_complexity"), "#f781bf")]
tot = m.groupby("sample").size().reindex(samples).values
acc = np.zeros(len(samples))
for name, mask, c in cats:
    v = mask.groupby(m["sample"]).sum().reindex(samples).values / tot
    ax.bar(x, v, bottom=bottom, label=name, color=c)
    bottom += v; acc += v
ax.bar(x, 1 - acc, bottom=bottom, label="multiple flags", color="#999999")
ax.set_xticks(x, samples, rotation=90)
ax.set_ylabel("fraction of barcodes")
ax.set_title("Filter outcome")
ax.legend(fontsize=7, loc="lower right", framealpha=0.9)
fig.tight_layout()
savefig(fig, "qc1_sample_overview.png")

# ---- Fig QC2: per-sample UMI histograms with thresholds ----
fig, axes = plt.subplots(3, 5, figsize=(17, 8), sharex=True)
bins = np.linspace(1.5, 5, 90)
for ax, k in zip(axes.flat, samples):
    d = m[m["sample"] == k]
    ax.hist(d.log10_umi, bins=bins, color="#cccccc", label="all")
    ax.hist(d.log10_umi[d.keep], bins=bins, color=col[k], label="kept")
    r = s[s["sample"] == k].iloc[0]
    ax.axvline(np.log10(r.thr_umi_hi), color="k", ls="--", lw=0.8)
    ax.set_title(f"{k}  n={r.n_cellranger:,}→{r.n_kept:,}  med UMI={r.median_umi_raw:.0f}", fontsize=9)
    ax.set_xticks(np.log10([100, 1000, 10000, 100000]), ["100", "1k", "10k", "100k"])
fig.supxlabel("UMI per nucleus (log scale)")
fig.supylabel("nuclei")
fig.tight_layout()
savefig(fig, "qc2_umi_histograms.png")

# ---- Fig QC3: genes vs UMI (complexity) for every sample ----
fig, axes = plt.subplots(3, 5, figsize=(17, 9), sharex=True, sharey=True)
rng = np.random.default_rng(0)
for ax, k in zip(axes.flat, samples):
    d = m[m["sample"] == k]
    d = d.iloc[rng.permutation(len(d))[:6000]]
    ax.scatter(d.log10_umi[~d.pass_qc], d.log10_genes[~d.pass_qc], s=2, c="#bbbbbb", rasterized=True)
    sc_ = ax.scatter(d.log10_umi[d.pass_qc], d.log10_genes[d.pass_qc], s=2, c=d.pct_counts_mt[d.pass_qc],
                     cmap="viridis", vmin=0, vmax=1, rasterized=True)
    ax.set_title(k, fontsize=9)
    ax.set_xticks(np.log10([100, 1000, 10000]), ["100", "1k", "10k"])
    ax.set_yticks(np.log10([100, 1000, 10000]), ["100", "1k", "10k"])
fig.supxlabel("UMI per nucleus"); fig.supylabel("genes per nucleus")
fig.colorbar(sc_, ax=axes, shrink=0.5, label="% mitochondrial UMI (QC-pass nuclei)")
savefig(fig, "qc3_complexity.png")

print(s[["sample", "seq_run", "n_cellranger", "n_kept", "frac_kept", "median_umi_raw", "median_genes_raw",
         "n_lt200_genes", "n_high_depth", "n_high_mt", "n_high_ribo", "n_doublet", "doublet_mode"]].to_string())
