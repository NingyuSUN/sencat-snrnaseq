#!/usr/bin/env python3
"""Step 22 - Freeze the clustering that the manual annotation (annotation.py) refers to.

Leiden cluster numbers - and a small fraction of cluster memberships - are not bit-reproducible between
runs (multi-threaded PCA / Harmony / kNN introduce floating-point differences; two independent runs of
20_integrate_cluster.py gave 26 and 27 clusters; see results/cluster/ari_between_runs.txt). Because the manual
annotation is keyed on cluster numbers, the clustering it was written for is stored once in
code/frozen/cluster_assignments.tsv.gz and shipped with the code. 30_annotate.py always annotates from
this file and reports how well a fresh clustering agrees with it.

Run this script ONLY when a new clustering is to be adopted (annotation.py must then be revised).
"""
from __future__ import annotations

import pandas as pd
import scanpy as sc

from annotation import CLUSTER_KEY
from common import RES
from common import FROZEN
from common import TISSUE

out = FROZEN
out.mkdir(parents=True, exist_ok=True)
a = sc.read_h5ad(RES / f"{TISSUE}_clustered.h5ad", backed="r")
df = pd.DataFrame({"cluster": a.obs[CLUSTER_KEY].astype(str).values,
                   "umap1": a.obsm["X_umap"][:, 0], "umap2": a.obsm["X_umap"][:, 1],
                   "umap_unint1": a.obsm["X_umap_unintegrated"][:, 0], "umap_unint2": a.obsm["X_umap_unintegrated"][:, 1]},
                  index=a.obs_names)
df.index.name = "barcode"
df.round(3).to_csv(out / "cluster_assignments.tsv.gz", sep="\t")
print("frozen", len(df), "nuclei,", df.cluster.nunique(), "clusters ->", out / "cluster_assignments.tsv.gz")
print(df.cluster.value_counts().sort_index(key=lambda s: s.astype(int)).to_string())
