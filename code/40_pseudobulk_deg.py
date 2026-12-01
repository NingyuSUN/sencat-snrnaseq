#!/usr/bin/env python3
"""Step 40 - Pseudobulk differential expression (PyDESeq2) per cell type, each time point vs D0,
followed by pre-ranked GSEA (MSigDB mouse Hallmark + senescence signatures).

Why pseudobulk: the biological replicate is the library (3 pooled mice each), not the nucleus, and library
depth differs up to ~5-fold between samples; summing counts per sample x cell type and letting DESeq2
estimate size factors handles both issues.

Input   results/lung_annotated.h5ad (layers['counts'], obs: sample, day_label, cell_type)
Outputs results/deg/pseudobulk_counts.tsv.gz, pseudobulk_meta.tsv
        results/deg/deg_all.tsv.gz        long table: cell_type, contrast, gene, baseMean, log2FoldChange, lfcSE, stat,
                                          pvalue, padj
        results/deg/deg_summary.tsv       number of DEGs per cell type x contrast, top genes by Wald statistic
        results/deg/gsea_all.tsv          NES / FDR per cell type x contrast x gene set
"""
from __future__ import annotations

import json
import warnings

import gseapy as gp
import numpy as np
import pandas as pd
import scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from common import DEG_LFC as LFC
from common import DAY_LABELS
from common import TISSUE
from common import DEG_PADJ as PADJ
from common import MIN_NUCLEI, P53_SET, RES, SEED, SENESCENCE_SIGNATURES

warnings.filterwarnings("ignore")
OUT = RES / "deg"
OUT.mkdir(exist_ok=True)

GROUP = "cell_type"
MIN_SAMPLES_PER_DAY = 2
CONTRASTS = DAY_LABELS[1:]


def main():
    adata = sc.read_h5ad(RES / f"{TISSUE}_annotated.h5ad")
    sigs = json.loads((RES / "signatures.json").read_text())
    gsea_sets = {k: v for k, v in sigs.items() if k.startswith("HALLMARK_")}
    for k in SENESCENCE_SIGNATURES + [P53_SET]:
        gsea_sets[k] = sigs[k]

    C = adata.layers["counts"]
    obs = adata.obs
    pb, meta = {}, []
    for (ct, smp), idx in obs.groupby([GROUP, "sample"], observed=True).indices.items():
        if len(idx) < MIN_NUCLEI:
            continue
        key = f"{ct}|{smp}"
        pb[key] = np.asarray(C[idx].sum(axis=0)).ravel()
        meta.append(dict(pb=key, cell_type=ct, sample=smp, day=str(obs["day_label"].iloc[idx[0]]), n_nuclei=len(idx),
                         umi=float(pb[key].sum())))
    meta = pd.DataFrame(meta).set_index("pb")
    counts = pd.DataFrame(pb, index=adata.var_names).T.astype(int)
    counts.to_csv(OUT / "pseudobulk_counts.tsv.gz", sep="\t")
    meta.to_csv(OUT / "pseudobulk_meta.tsv", sep="\t")

    res_all, summ, gsea_all = [], [], []
    for ct, m in meta.groupby("cell_type"):
        nday = m.groupby("day").size()
        if nday.get("D0", 0) < MIN_SAMPLES_PER_DAY:
            print(f"skip {ct}: D0 pseudobulks = {nday.get('D0', 0)}")
            continue
        days = [d for d in CONTRASTS if nday.get(d, 0) >= MIN_SAMPLES_PER_DAY]
        m = m[m.day.isin(["D0"] + days)].copy()
        cnt = counts.loc[m.index]
        # >= 10 counts in at least 2 pseudobulks: 2 is the smallest group size (D1 has two libraries), so a gene
        # that is expressed only at D1 is not removed before testing
        cnt = cnt.loc[:, (cnt >= 10).sum(axis=0) >= MIN_SAMPLES_PER_DAY]
        m["day"] = pd.Categorical(m.day, categories=["D0"] + days)
        dds = DeseqDataSet(counts=cnt, metadata=m[["day"]], design="~day", quiet=True)   # contrasts vs D0 are requested explicitly below
        dds.deseq2()
        for d in days:
            st = DeseqStats(dds, contrast=["day", d, "D0"], quiet=True)
            st.summary()
            r = st.results_df.rename_axis("gene").reset_index()
            r.insert(0, "contrast", f"{d}_vs_D0")
            r.insert(0, "cell_type", ct)
            res_all.append(r[["cell_type", "contrast", "gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]])
            sig = r[(r.padj < PADJ) & (r.log2FoldChange.abs() >= LFC)]
            summ.append(dict(cell_type=ct, contrast=f"{d}_vs_D0", n_tested=int(r.padj.notna().sum()),
                             n_up=int((sig.log2FoldChange > 0).sum()), n_down=int((sig.log2FoldChange < 0).sum()),
                             n_pb_D0=int(nday["D0"]), n_pb_day=int(nday[d]),
                             top_up=",".join(sig[sig.log2FoldChange > 0].sort_values("stat", ascending=False).gene.head(12)),
                             top_down=",".join(sig[sig.log2FoldChange < 0].sort_values("stat").gene.head(12))))
            rnk = r.dropna(subset=["stat"]).set_index("gene")["stat"].sort_values(ascending=False)
            # gene sets with fewer than 10 genes in the ranking are skipped by gseapy (e.g. the 24-gene p53 set in
            # cell types with few testable genes), so a set can have fewer than 76 tests
            g = gp.prerank(rnk=rnk, gene_sets=gsea_sets, min_size=10, max_size=3000, permutation_num=1000,
                           seed=SEED, threads=8, outdir=None, verbose=False).res2d
            g = g[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "Lead_genes"]].copy()
            g.insert(0, "contrast", f"{d}_vs_D0")
            g.insert(0, "cell_type", ct)
            gsea_all.append(g)
            print(summ[-1]["cell_type"], summ[-1]["contrast"], "up", summ[-1]["n_up"], "down", summ[-1]["n_down"], flush=True)
    pd.concat(res_all).to_csv(OUT / "deg_all.tsv.gz", sep="\t", index=False)
    pd.DataFrame(summ).to_csv(OUT / "deg_summary.tsv", sep="\t", index=False)
    pd.concat(gsea_all).to_csv(OUT / "gsea_all.tsv", sep="\t", index=False)
    print("DEG_DONE")


if __name__ == "__main__":
    main()
