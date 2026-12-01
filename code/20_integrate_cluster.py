#!/usr/bin/env python3
"""Step 20 - Normalisation, HVG selection, PCA, Harmony integration (by sample), UMAP, Leiden
clustering and cluster marker genes.

Input   results/lung_filtered_counts.h5ad
Outputs results/lung_clustered.h5ad            X = log1p(CP10K), layers['counts'] = raw UMI
        results/cluster/cluster_by_sample_<res>.tsv                     for each Leiden resolution
        results/cluster/markers_all_leiden_1.0.tsv.gz, markers_leiden_1.0.tsv
                                               cluster markers (one-vs-rest Welch t on nuclei; ranking only)
        results/cluster/cluster_qc_1.0.tsv         size, depth and doublet score per cluster
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import scanpy as sc

from common import EXCLUDED_LIBRARIES as EXCLUDE_SAMPLES   # library-level outlier D1_r3, see the QC step
from common import TISSUE
from common import RES, SEED, rank_markers

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)
sc.settings.verbosity = 2
OUT = RES / "cluster"
OUT.mkdir(exist_ok=True)

N_HVG = 3000
N_PCS = 30
RESOLUTIONS = [0.3, 0.6, 1.0]
MARKER_RES = 1.0


def main():
    adata = sc.read_h5ad(RES / f"{TISSUE}_filtered_counts.h5ad")
    adata = adata[~adata.obs["sample"].isin(EXCLUDE_SAMPLES)].copy()
    adata.obs["sample"] = adata.obs["sample"].cat.remove_unused_categories()
    sc.pp.filter_genes(adata, min_cells=10)
    print("after sample exclusion / gene filter:", adata.shape, flush=True)

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # HVGs on raw counts (variance-stabilising 'seurat_v3'), selected within each sample and combined,
    # so that genes driven by between-library depth differences are not favoured.
    sc.pp.highly_variable_genes(adata, layer="counts", flavor="seurat_v3", n_top_genes=N_HVG,
                                batch_key="sample", span=0.5)
    drop = adata.var["mt"] | adata.var["ribo"] | adata.var["hb"]
    adata.var.loc[drop, "highly_variable"] = False
    print("HVG used:", int(adata.var.highly_variable.sum()), flush=True)

    h = adata[:, adata.var.highly_variable].copy()
    del h.layers["counts"]
    sc.pp.scale(h, max_value=10, zero_center=True)
    sc.pp.pca(h, n_comps=50, svd_solver="arpack", random_state=SEED)
    adata.obsm["X_pca"] = h.obsm["X_pca"]
    adata.uns["pca_variance_ratio"] = h.uns["pca"]["variance_ratio"]
    del h

    # un-integrated embedding (to show the batch / depth structure that Harmony has to remove)
    sc.pp.neighbors(adata, n_pcs=N_PCS, n_neighbors=15, random_state=SEED, key_added="pca_nn")
    sc.tl.umap(adata, neighbors_key="pca_nn", random_state=SEED)
    adata.obsm["X_umap_unintegrated"] = adata.obsm["X_umap"].copy()

    import harmonypy as hm
    ho = hm.run_harmony(adata.obsm["X_pca"][:, :N_PCS], adata.obs, ["sample"], random_state=SEED, max_iter_harmony=20)
    Z = np.asarray(ho.Z_corr)
    adata.obsm["X_harmony"] = (Z.T if Z.shape[0] != adata.n_obs else Z).astype(np.float32)
    sc.pp.neighbors(adata, use_rep="X_harmony", n_neighbors=15, random_state=SEED)
    sc.tl.umap(adata, min_dist=0.3, random_state=SEED)
    for r in RESOLUTIONS:
        sc.tl.leiden(adata, resolution=r, key_added=f"leiden_{r}", flavor="igraph", n_iterations=2,
                     directed=False, random_state=SEED)
        tab = pd.crosstab(adata.obs[f"leiden_{r}"], adata.obs["sample"])
        tab.to_csv(OUT / f"cluster_by_sample_{r}.tsv", sep="\t")
        print(f"leiden {r}: {adata.obs[f'leiden_{r}'].nunique()} clusters", flush=True)

    adata.write_h5ad(RES / f"{TISSUE}_clustered.h5ad", compression="lzf")
    print(f"saved {TISSUE}_clustered.h5ad", flush=True)

    key = f"leiden_{MARKER_RES}"
    mk = rank_markers(adata, key)
    mk.to_csv(OUT / f"markers_all_{key}.tsv.gz", sep="\t", index=False)
    mk = mk[(mk.logfoldchanges > 0.5) & (mk.pvals_adj < 0.01) & (mk.pct_nz_group > 0.1)]
    mk.groupby("group", observed=True).head(60).to_csv(OUT / f"markers_leiden_{MARKER_RES}.tsv", sep="\t", index=False)

    qc = adata.obs.groupby(key, observed=True).agg(
        n=("sample", "size"), median_umi=("total_counts", "median"), median_genes=("n_genes_by_counts", "median"),
        mean_doublet_score=("doublet_score", "mean"), pct_mt=("pct_counts_mt", "mean"))
    qc.to_csv(OUT / f"cluster_qc_{MARKER_RES}.tsv", sep="\t")
    print(qc.to_string())
    print("CLUSTER_DONE")


if __name__ == "__main__":
    main()
