#!/usr/bin/env python3
"""Step 30 - Apply the manual cluster annotation (annotation.py), drop artefact clusters, and compute
cell-type level tables: marker genes per cell type (one-vs-rest Welch t on nuclei, used for ranking only),
composition per library, and a library-level test of composition change (linear regression of the logit
proportion on day; a simple replicate-aware test in the spirit of propeller, Phipson 2022, not propeller itself).

Input   results/lung_clustered.h5ad, code/frozen/cluster_assignments.tsv.gz
Outputs results/lung_annotated.h5ad
        results/annotation/clustering_agreement.txt    ARI of the fresh Leiden clustering vs the frozen one
        results/annotation/cluster_qc_frozen.tsv, dropped_clusters_by_sample.tsv
        results/annotation/celltype_markers.tsv, celltype_counts_by_sample.tsv,
        results/annotation/composition_stats.tsv, celltype_qc.tsv
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats
from sklearn.metrics import adjusted_rand_score

from annotation import CELLTYPE_ORDER, CLUSTER_KEY, CLUSTER_MAP, DROP_LABELS, LINEAGE
from common import RES, rank_markers
from common import FROZEN, LATE_DAY
from common import TISSUE

warnings.filterwarnings("ignore")
OUT = RES / "annotation"
OUT.mkdir(exist_ok=True)


def main():
    adata = sc.read_h5ad(RES / f"{TISSUE}_clustered.h5ad")
    # Annotate from the frozen clustering (cluster numbering of a fresh Leiden run is not bit-reproducible);
    # report how well the freshly computed clustering agrees with it.
    frozen = pd.read_csv(FROZEN / "cluster_assignments.tsv.gz", sep="\t", index_col=0, dtype={"cluster": str})
    missing = adata.obs_names.difference(frozen.index)
    assert len(missing) == 0, f"{len(missing)} nuclei are not in the frozen clustering: QC output differs from the frozen run"
    frozen = frozen.loc[adata.obs_names]
    ari = adjusted_rand_score(frozen["cluster"], adata.obs[CLUSTER_KEY].astype(str))
    (OUT / "clustering_agreement.txt").write_text(f"ARI fresh Leiden vs frozen clustering: {ari:.4f} (n = {adata.n_obs})\n")
    print(f"ARI fresh Leiden vs frozen clustering: {ari:.4f}")
    adata.obs[CLUSTER_KEY + "_fresh"] = adata.obs[CLUSTER_KEY].astype(str).values
    adata.obs[CLUSTER_KEY] = pd.Categorical(frozen["cluster"].values, categories=sorted(frozen["cluster"].unique(), key=int))
    adata.obsm["X_umap"] = frozen[["umap1", "umap2"]].values.astype(np.float32)
    adata.obsm["X_umap_unintegrated"] = frozen[["umap_unint1", "umap_unint2"]].values.astype(np.float32)
    cq = adata.obs.groupby(CLUSTER_KEY, observed=True).agg(n=("sample", "size"), median_umi=("total_counts", "median"),
                                                           median_genes=("n_genes_by_counts", "median"), mean_doublet_score=("doublet_score", "mean"))
    cq["label"] = [CLUSTER_MAP.get(str(c), "?") for c in cq.index]
    cq.to_csv(OUT / "cluster_qc_frozen.tsv", sep="\t")
    lab = adata.obs[CLUSTER_KEY].astype(str).map(CLUSTER_MAP)
    assert lab.notna().all(), f"unmapped clusters: {sorted(adata.obs[CLUSTER_KEY][lab.isna()].unique())}"
    adata.obs["cluster_label"] = lab.values
    dropped = adata.obs[lab.isin(DROP_LABELS).values].groupby(["cluster_label", "sample"], observed=True).size().unstack(fill_value=0)
    dropped.to_csv(OUT / "dropped_clusters_by_sample.tsv", sep="\t")
    print("dropped nuclei:", int(lab.isin(DROP_LABELS).sum()), "of", adata.n_obs)
    adata = adata[~lab.isin(DROP_LABELS).values].copy()
    order = [c for c in CELLTYPE_ORDER if c in set(adata.obs["cluster_label"])]
    assert set(adata.obs["cluster_label"]) <= set(order), set(adata.obs["cluster_label"]) - set(order)
    adata.obs["cell_type"] = pd.Categorical(adata.obs["cluster_label"], categories=order)
    adata.obs["lineage"] = pd.Categorical(adata.obs["cell_type"].map(LINEAGE).astype(str),
                                          categories=["Epithelial", "Endothelial", "Mesenchymal", "Immune"])
    del adata.obs["cluster_label"]

    # markers per annotated cell type ("DEG analysis -> cell-type classification")
    mk = rank_markers(adata, "cell_type")
    mk = mk[(mk.pvals_adj < 0.01) & (mk.logfoldchanges > 1) & (mk.pct_nz_group > 0.15)]
    mk["specificity"] = mk.pct_nz_group - mk.pct_nz_reference
    mk.sort_values(["group", "scores"], ascending=[True, False]).groupby("group", observed=True).head(100).to_csv(
        OUT / "celltype_markers.tsv", sep="\t", index=False)

    qc = adata.obs.groupby("cell_type", observed=True).agg(
        n=("sample", "size"), median_umi=("total_counts", "median"), median_genes=("n_genes_by_counts", "median"),
        mean_doublet_score=("doublet_score", "mean"))
    qc["pct"] = 100 * qc.n / qc.n.sum()
    qc.to_csv(OUT / "celltype_qc.tsv", sep="\t")
    print(qc.to_string())

    # composition per library and replicate-aware trend test
    cnt = pd.crosstab(adata.obs["sample"], adata.obs["cell_type"])
    cnt.to_csv(OUT / "celltype_counts_by_sample.tsv", sep="\t")
    prop = cnt.div(cnt.sum(axis=1), axis=0)
    day = adata.obs.groupby("sample", observed=True)["day"].first().reindex(prop.index).astype(float)
    rows = []
    for ct in prop.columns:
        p = prop[ct].clip(lower=0.5 / cnt.sum(axis=1), upper=1 - 1e-6)   # continuity correction for zeros
        y = np.log(p / (1 - p))
        lr = stats.linregress(day.values, y.values)
        late = int(LATE_DAY[1:])                      # D6 (lung), D12 (kidney)
        d0, d6 = y[day == 0], y[day == late]
        rows.append(dict(cell_type=ct, mean_pct_D0=100 * prop[ct][day == 0].mean(), **{f"mean_pct_{LATE_DAY}": 100 * prop[ct][day == late].mean(),
                         f"log2_ratio_{LATE_DAY}_vs_D0": np.log2((prop[ct][day == late].mean() + 1e-6) / (prop[ct][day == 0].mean() + 1e-6))},
                         slope_logit_per_day=lr.slope, trend_p=lr.pvalue, **{f"welch_p_{LATE_DAY}_vs_D0": stats.ttest_ind(d6, d0, equal_var=False).pvalue}))
    cs = pd.DataFrame(rows)
    cs["trend_fdr"] = stats.false_discovery_control(cs.trend_p.values)
    cs.to_csv(OUT / "composition_stats.tsv", sep="\t", index=False)
    print(cs.round(4).to_string())

    adata.write_h5ad(RES / f"{TISSUE}_annotated.h5ad", compression="lzf")
    print("ANNOT_DONE", adata.shape)


if __name__ == "__main__":
    main()
