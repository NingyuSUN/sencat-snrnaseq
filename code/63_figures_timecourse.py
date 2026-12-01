#!/usr/bin/env python3
"""Step 63 - Time-course line plots of selected genes (pseudobulk log2FC vs D0 per cell type)."""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from annotation import CELLTYPE_COLORS
from common import DAY_LABELS, RES, TISSUE, savefig

deg = pd.read_csv(RES / "deg" / "deg_all.tsv.gz", sep="\t")
deg["day"] = deg.contrast.str.extract(r"D(\d+)_vs").astype(int)
if TISSUE == "lung":
    CTS = ["AT1", "AT2", "Club", "Ciliated", "gCap EC", "aCap EC", "Alveolar fibroblast", "Adventitial fibroblast",
           "Pericyte", "Smooth muscle", "Alveolar macrophage", "T/NK cell"]
else:   # the most abundant kidney cell types (defined in annotation_kidney.py)
    from annotation_kidney import TIMECOURSE_CELLTYPES as CTS
PANELS = [("p53 / DNA-damage response", ["Cdkn1a", "Eda2r", "Mdm2", "Ccng1", "Aen", "Trp53inp1"]),
          ("Glucocorticoid / circadian-responsive", ["Fkbp5", "Tsc22d3", "Zbtb16", "Per1", "Hif3a", "Cdkn1c"])]
days = [int(d[1:]) for d in DAY_LABELS]
fig, axes = plt.subplots(2, 6, figsize=(19, 6.6), sharex=True)
for r, (title, genes) in enumerate(PANELS):
    for c, g in enumerate(genes):
        ax = axes[r, c]
        ax.axhline(0, color="grey", lw=0.6)
        for ct in CTS:
            d = deg[(deg.gene == g) & (deg.cell_type == ct)].set_index("day")
            if d.empty:
                continue
            y = [0.0] + [d.log2FoldChange.get(k, np.nan) for k in days[1:]]
            ax.plot(range(len(days)), y, color=CELLTYPE_COLORS[ct], lw=1.4, label=ct, zorder=2)
            sig = [k for k in days[1:] if (k in d.index) and d.padj.get(k, 1) < 0.05]
            ax.scatter([days.index(k) for k in sig], [d.log2FoldChange[k] for k in sig], color=CELLTYPE_COLORS[ct], s=34, ec="k", lw=0.5, zorder=3)
        ax.set_title(g, style="italic", fontsize=11)
        ax.set_xticks(range(len(days)), DAY_LABELS)
        if c == 0:
            ax.set_ylabel(f"{title}\nlog2FC vs D0 (pseudobulk)", fontsize=9)
h, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(h, labels, loc="center right", fontsize=8.5, frameon=False, title="cell type (dot: padj < 0.05)")
fig.tight_layout(rect=(0, 0, 0.87, 1))
savefig(fig, "timecourse_genes.png")
