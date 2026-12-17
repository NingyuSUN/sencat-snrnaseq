#!/usr/bin/env python3
"""One-off check: agreement between the clustering of the previous run (labels kept in the old
results/lung_annotated.h5ad) and the current run (results/lung_clustered.h5ad).

Not part of the pipeline: it was run once, after 20_integrate_cluster.py had been run a second time and before
30_annotate.py was re-run. Its output (results/cluster/ari_between_runs.txt) is shipped in results_summary/."""
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

from common import RES

old = sc.read_h5ad(RES / "lung_annotated.h5ad", backed="r").obs[["leiden_1.0", "cell_type"]]
new = sc.read_h5ad(RES / "lung_clustered.h5ad", backed="r").obs["leiden_1.0"]
common = old.index.intersection(new.index)
print("nuclei compared:", len(common), "of", len(old), "(old annotated) /", len(new), "(new clustered)")
print("ARI old vs new Leiden:", round(adjusted_rand_score(old.loc[common, "leiden_1.0"], new.loc[common]), 4))
tab = pd.crosstab(old.loc[common, "cell_type"], new.loc[common])
print((tab.div(tab.sum(axis=1), axis=0).max(axis=1)).round(3).to_string())
(RES / "cluster" / "ari_between_runs.txt").write_text(
    f"ARI between two independent runs of 20_integrate_cluster.py (nuclei kept in run 1, n={len(common)}): "
    f"{adjusted_rand_score(old.loc[common, 'leiden_1.0'], new.loc[common]):.4f}\n")
