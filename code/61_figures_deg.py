#!/usr/bin/env python3
"""Step 61 - Figures for the pseudobulk DE / GSEA results (reads results/deg/*).

Also writes the tables behind two figures: results/deg/recurrent_degs.tsv, gsea_nes_matrix.tsv, gsea_fdr_matrix.tsv.
"""
from __future__ import annotations

import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from annotation import CELLTYPE_ORDER
from common import DEG_LFC as LFC
from common import DAY_LABELS
from common import DEG_PADJ as PADJ
from common import P53_SET, RES, SENESCENCE_SIGNATURES, savefig

warnings.filterwarnings("ignore")
D = RES / "deg"
deg = pd.read_csv(D / "deg_all.tsv.gz", sep="\t")
summ = pd.read_csv(D / "deg_summary.tsv", sep="\t")
gsea = pd.read_csv(D / "gsea_all.tsv", sep="\t")
CON = [f"{d}_vs_D0" for d in DAY_LABELS[1:]]
cts = [c for c in CELLTYPE_ORDER if c in set(summ.cell_type)]

# ---- number of DEGs ----
fig, axes = plt.subplots(1, 2, figsize=(9.5, 0.36 * len(cts) + 1.6), sharey=True)
for ax, col, cmap, title in ((axes[0], "n_up", "Reds", "up-regulated vs D0"), (axes[1], "n_down", "Blues", "down-regulated vs D0")):
    M = summ.pivot(index="cell_type", columns="contrast", values=col).reindex(index=cts, columns=CON)
    ax.imshow(np.log10(M.fillna(0).values + 1), cmap=cmap, aspect="auto", vmin=0, vmax=3.2)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            ax.text(j, i, "n/a" if np.isnan(v) else f"{int(v)}", ha="center", va="center", fontsize=8,
                    color="white" if (not np.isnan(v) and v > 150) else "black")
    ax.set_xticks(range(len(CON)), [c.split("_")[0] for c in CON]); ax.set_yticks(range(len(cts)), cts)
    ax.set_title(f"DEGs {title}\n(padj<{PADJ}, |log2FC|>={LFC})", fontsize=10)
fig.tight_layout()
savefig(fig, "deg_counts.png")

# ---- curated gene x (cell type, day) log2FC heat map ----
GENES = {
    "p53 targets": ["Cdkn1a", "Mdm2", "Eda2r", "Phlda3", "Bax", "Ccng1", "Zmat3", "Trp53inp1", "Sesn2", "Aen", "Pmaip1",
                    "Bbc3", "Ei24", "Polk", "Plk2", "Gdf15", "Tnfrsf10b", "Pvt1"],
    "Cell cycle": ["Mki67", "Top2a", "Cenpf", "Knl1", "Diaph3", "Lmnb1", "Hells"],
    "CDK inhibitors": ["Cdkn2a", "Cdkn2b", "Cdkn1c", "Cdkn2d"],
    "SASP / remodelling": ["Serpine1", "Igfbp3", "Igfbp7", "Ccl2", "Il6", "Timp1", "Mmp3", "Tgfb2", "Angptl4", "Plaur"],
    "Interferon": ["Isg15", "Ifit1", "Ifit3", "Mx1", "Irf7", "Stat1", "Oasl2"],
    "Stress / other": ["Fkbp5", "Tsc22d3", "Per1", "Zbtb16", "Hif3a", "Txnip", "Mt1", "Mt2", "Hmox1", "Atf3"],
}
allg = [g for v in GENES.values() for g in v]
sub = deg[deg.gene.isin(allg)]
cols = [(ct, c) for ct in cts for c in CON if ((summ.cell_type == ct) & (summ.contrast == c)).any()]
L = pd.DataFrame(np.nan, index=allg, columns=pd.MultiIndex.from_tuples(cols))
P = L.copy()
for (ct, c), d in sub.groupby(["cell_type", "contrast"]):
    if (ct, c) in L.columns:
        d = d.set_index("gene")
        L.loc[d.index, (ct, c)] = d.log2FoldChange
        P.loc[d.index, (ct, c)] = d.padj
fig, ax = plt.subplots(figsize=(0.2 * len(cols) + 3.5, 0.2 * len(allg) + 2.6))
im = ax.imshow(L.values.astype(float), cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
ax.set_facecolor("#dddddd")
ys, xs = np.where((P.values.astype(float) < PADJ) & (np.abs(L.values.astype(float)) >= LFC))
ax.scatter(xs, ys, s=5, c="k", marker=".")
ax.set_yticks(range(len(allg)), allg, fontsize=7.5, style="italic")
ax.set_xticks(range(len(cols)), [c.split("_")[0] for _, c in cols], fontsize=6, rotation=90)
pos = 0
for ct in cts:
    n = sum(1 for a, _ in cols if a == ct)
    if n:
        ax.text(pos + n / 2 - 0.5, -1.2, ct, rotation=90, ha="center", va="bottom", fontsize=8)
        ax.axvline(pos - 0.5, color="k", lw=0.6)
        pos += n
y = 0
for name, v in GENES.items():
    ax.axhline(y - 0.5, color="k", lw=0.6)
    ax.text(len(cols) + 0.3, y + len(v) / 2 - 0.5, name, va="center", fontsize=8.5)
    y += len(v)
cb = fig.colorbar(im, ax=ax, shrink=0.35, pad=0.14)
cb.set_label(f"pseudobulk log2FC vs D0  (dot: padj<{PADJ} & |log2FC|>={LFC}; grey: not tested)")
savefig(fig, "deg_curated_genes.png")

# ---- recurrently regulated genes across cell types ----
sig = deg[(deg.padj < PADJ) & (deg.log2FoldChange.abs() >= LFC)].copy()
sig["dir"] = np.where(sig.log2FoldChange > 0, "up", "down")
rec = sig.groupby(["contrast", "dir", "gene"]).cell_type.nunique().rename("n_cell_types").reset_index()
rec.to_csv(D / "recurrent_degs.tsv", sep="\t", index=False)
fig, axes = plt.subplots(2, len(CON), figsize=(4.25 * len(CON), 9))
for j, c in enumerate(CON):
    for i, (dr, colr) in enumerate((("up", "#b2182b"), ("down", "#2166ac"))):
        r = rec[(rec.contrast == c) & (rec["dir"] == dr)].sort_values("n_cell_types", ascending=False).head(22)[::-1]
        axes[i, j].barh(r.gene, r.n_cell_types, color=colr)
        axes[i, j].set_title(f"{c.replace('_', ' ')}: {dr}", fontsize=10)
        axes[i, j].tick_params(axis="y", labelsize=8)
        axes[i, j].set_xlim(0, len(cts))
        if i == 1:
            axes[i, j].set_xlabel("number of cell types with significant change")
fig.tight_layout()
savefig(fig, "deg_recurrent_genes.png")

# ---- GSEA heat map ----
TERMS = ["HALLMARK_P53_PATHWAY", P53_SET, "HALLMARK_APOPTOSIS", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_HYPOXIA",
         "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE",
         "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MYC_TARGETS_V1",
         "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_MTORC1_SIGNALING", "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
         "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_XENOBIOTIC_METABOLISM", "HALLMARK_ADIPOGENESIS", "HALLMARK_FATTY_ACID_METABOLISM"] + SENESCENCE_SIGNATURES
gsea["NES"] = pd.to_numeric(gsea["NES"], errors="coerce")
gsea["FDR q-val"] = pd.to_numeric(gsea["FDR q-val"], errors="coerce")
N = pd.DataFrame(np.nan, index=TERMS, columns=pd.MultiIndex.from_tuples(cols))
Q = N.copy()
for (ct, c), d in gsea.groupby(["cell_type", "contrast"]):
    if (ct, c) in N.columns:
        d = d.set_index("Term")
        t = [x for x in TERMS if x in d.index]
        N.loc[t, (ct, c)] = d.loc[t, "NES"].values
        Q.loc[t, (ct, c)] = d.loc[t, "FDR q-val"].values
fig, ax = plt.subplots(figsize=(0.2 * len(cols) + 5.5, 0.27 * len(TERMS) + 2.6))
im = ax.imshow(N.values.astype(float), cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
ax.set_facecolor("#dddddd")
ys, xs = np.where(Q.values.astype(float) < 0.05)
ax.scatter(xs, ys, s=6, c="k", marker=".")
ax.set_yticks(range(len(TERMS)), [t.replace("HALLMARK_", "").replace("_", " ").title() if t.startswith("HALLMARK_") else t for t in TERMS], fontsize=8)
ax.set_xticks(range(len(cols)), [c.split("_")[0] for _, c in cols], fontsize=6, rotation=90)
pos = 0
for ct in cts:
    n = sum(1 for a, _ in cols if a == ct)
    if n:
        ax.text(pos + n / 2 - 0.5, -1.0, ct, rotation=90, ha="center", va="bottom", fontsize=8)
        ax.axvline(pos - 0.5, color="k", lw=0.6)
        pos += n
ax.axhline(TERMS.index("SenCat_ML_all") - 0.5, color="k", lw=1.2)
cb = fig.colorbar(im, ax=ax, shrink=0.4, pad=0.02)
cb.set_label("GSEA NES (pre-ranked by DESeq2 Wald statistic; dot: FDR<0.05)")
savefig(fig, "gsea_heatmap.png")
N.to_csv(D / "gsea_nes_matrix.tsv", sep="\t")
Q.to_csv(D / "gsea_fdr_matrix.tsv", sep="\t")
print("DEG_FIG_DONE")
