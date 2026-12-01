#!/usr/bin/env python3
"""Step 31 - Evidence table for the canonical markers cited for each cell-type label.

30_annotate.py keeps only the top 100 one-vs-rest markers per cell type. Several canonical markers that the
annotation relies on (e.g. Gpihbp1, Car4, Calca) are detected in few nuclei and never reach that list, so their
support could not be looked up. This step tests every cited gene in its own cell type against all other
annotated nuclei and records the full statistics.

Output  results/annotation/celltype_marker_evidence.tsv
          cell_type, gene, pct_in, pct_out, log2fc, padj, rank_in_cell_type, best_cell_type, supported
        supported = log2FC > 1 and BH-adjusted p < 0.01 (Welch t on log-normalised values, all nuclei)
        results/annotation/celltype_markers_all.tsv.gz   the complete one-vs-rest table (all genes)
"""
from __future__ import annotations

import pandas as pd
import scanpy as sc

from annotation import EVIDENCE_GENES
from common import RES, rank_markers
from common import TISSUE

adata = sc.read_h5ad(RES / f"{TISSUE}_annotated.h5ad")
mk = rank_markers(adata, "cell_type")
mk["rank"] = mk.groupby("group").scores.rank(ascending=False, method="first").astype(int)
mk.round(6).to_csv(RES / "annotation" / "celltype_markers_all.tsv.gz", sep="\t", index=False)
best = mk.loc[mk.groupby("names").logfoldchanges.idxmax()].set_index("names").group
rows = []
for ct, genes in EVIDENCE_GENES.items():
    sub = mk[mk.group == ct].set_index("names")
    for g in genes:
        if g not in sub.index:
            rows.append(dict(cell_type=ct, gene=g, pct_in=None, pct_out=None, log2fc=None, padj=None, rank_in_cell_type=None,
                             best_cell_type=None, supported=False))
            continue
        r = sub.loc[g]
        rows.append(dict(cell_type=ct, gene=g, pct_in=round(100 * r.pct_nz_group, 1), pct_out=round(100 * r.pct_nz_reference, 1),
                         log2fc=round(r.logfoldchanges, 2), padj=float(f"{r.pvals_adj:.3g}"), rank_in_cell_type=int(r["rank"]),
                         best_cell_type=best[g], supported=bool(r.logfoldchanges > 1 and r.pvals_adj < 0.01)))
ev = pd.DataFrame(rows)
ev.to_csv(RES / "annotation" / "celltype_marker_evidence.tsv", sep="\t", index=False)
print(ev.to_string())
print("supported:", int(ev.supported.sum()), "of", len(ev), "| not supported:", ev[~ev.supported][["cell_type", "gene"]].values.tolist())
