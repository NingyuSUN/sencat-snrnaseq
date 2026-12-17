#!/usr/bin/env python3
"""Step 21 - Text report used for manual cluster annotation: for every Leiden cluster, size, depth,
per-day composition, top marker genes, and the best matching canonical marker panels.

Usage: python 21_cluster_report.py [leiden_key]      (default leiden_1.0)
Output: results/cluster/report_<key>.txt, panel_scores_<key>.tsv and panel_gene_fraction_<key>.tsv

The report describes the Leiden clusters of the current run of 20_integrate_cluster.py. The annotation in
annotation.py was written from the report of the run whose clustering is frozen in code/frozen/.
"""
from __future__ import annotations

import sys

import numpy as np
import pandas as pd
import scanpy as sc

from common import RES, rank_markers
from common import TISSUE
from markers import PANELS

key = sys.argv[1] if len(sys.argv) > 1 else "leiden_1.0"
OUT = RES / "cluster"
adata = sc.read_h5ad(RES / f"{TISSUE}_clustered.h5ad")
cl = adata.obs[key]
cats = sorted(cl.unique(), key=lambda x: int(x))

# fraction of nuclei expressing each panel gene per cluster -> panel score = mean over genes of
# (fraction in cluster - mean fraction across clusters); robust to depth differences between clusters
genes = sorted({g for v in PANELS.values() for g in v if g in adata.var_names})
X = adata[:, genes].X
frac = pd.DataFrame({c: np.asarray((X[(cl == c).values] > 0).mean(axis=0)).ravel() for c in cats}, index=genes)
spec = frac.sub(frac.mean(axis=1), axis=0)
panel = pd.DataFrame({p: spec.loc[[g for g in gs if g in spec.index]].mean() for p, gs in PANELS.items()}).T
panel.round(3).to_csv(OUT / f"panel_scores_{key}.tsv", sep="\t")
frac.round(3).to_csv(OUT / f"panel_gene_fraction_{key}.tsv", sep="\t")

cache = OUT / f"markers_all_{key}.tsv.gz"
mk = pd.read_csv(cache, sep="\t", dtype={"group": str}) if cache.exists() else rank_markers(adata, key)
mk["group"] = mk["group"].astype(str)
mk = mk[(mk.pvals_adj < 0.01) & (mk.logfoldchanges > 1) & (mk.pct_nz_group > 0.15)]
day_tab = pd.crosstab(cl, adata.obs["day_label"], normalize="columns") * 100
samp_tab = pd.crosstab(cl, adata.obs["sample"])
lines = []
for c in cats:
    o = adata.obs[cl == c]
    top = mk[mk.group == c].sort_values("scores", ascending=False).head(25).names.tolist()
    best = panel[c].sort_values(ascending=False).head(4)
    lines.append(f"== cluster {c}  n={len(o):,}  medUMI={o.total_counts.median():.0f}  "
                 f"dblScore={o.doublet_score.mean():.3f}  max-sample-share={samp_tab.loc[c].max() / len(o):.2f}")
    lines.append("   %of day: " + "  ".join(f"{d}={day_tab.loc[c, d]:.1f}" for d in day_tab.columns))
    lines.append("   panels : " + "  ".join(f"{p}({v:.2f})" for p, v in best.items()))
    lines.append("   markers: " + " ".join(top))
(OUT / f"report_{key}.txt").write_text("\n".join(lines))
print("\n".join(lines))
