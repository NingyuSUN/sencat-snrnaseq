#!/usr/bin/env python3
"""Step 10 - Load the 15 lung samples (Cell Ranger filtered matrices), compute QC metrics,
apply per-sample depth-aware filtering and doublet detection, and write one merged AnnData.

Outputs
  results/qc/sample_sheet.tsv                library annotation parsed from the GEO SOFT file
  results/qc/cell_metrics_prefilter.tsv.gz   per-nucleus metrics + filter flags (all barcodes)
  results/qc/sample_qc_summary.tsv           per-sample summary before / after filtering
  results/lung_filtered_counts.h5ad          merged raw counts of retained singlets
"""
from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import scrublet as scr

from common import GEO, RES, SEED, sample_sheet
from common import TISSUE

warnings.filterwarnings("ignore", category=FutureWarning)
sc.settings.verbosity = 1
(RES / "qc").mkdir(parents=True, exist_ok=True)

# ---- QC parameters (per sample, robust MAD based; cf. depth-aware QC in Anerillas et al.) ----
MIN_GENES = 200          # hard floor
NMAD_HIGH_DEPTH = 5      # upper bound on log10(UMI)
NMAD_LOW_COMPLEXITY = 4  # lower bound on residual of log10(genes) ~ log10(UMI)
NMAD_MT = 5              # upper bound on %mt (MAD), additionally capped
MT_FLOOR, MT_CAP = 1.0, 5.0   # threshold is clipped into [1 %, 5 %]
MAX_HIGH_DEPTH_Q = 0.995
NMAD_RIBO = 5
RIBO_FLOOR, RIBO_CAP = 5.0, 10.0   # lenient: lymphocytes carry genuinely high ribosomal-protein mRNA
DOUBLET_RATE_PER_1K = 0.004   # 10x GEM-X 3' v4: ~0.4 % multiplets per 1,000 recovered cells


def mad(x: np.ndarray) -> float:
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def qc_one(row) -> ad.AnnData:
    a = sc.read_10x_mtx(GEO / row.gsm, prefix=row.prefix, var_names="gene_symbols", make_unique=True)
    a.X = sp.csr_matrix(a.X, dtype=np.float32)
    a.obs_names = [f"{row['sample']}_{b}" for b in a.obs_names]
    for k in ("gsm", "sample", "day", "day_label", "replicate", "seq_run"):
        a.obs[k] = row[k]
    a.var["mt"] = a.var_names.str.startswith("mt-")
    a.var["ribo"] = a.var_names.str.match(r"^Rp[sl]\d")
    a.var["hb"] = a.var_names.str.match(r"^Hb[ab]-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "ribo", "hb"], percent_top=None, log1p=False, inplace=True)
    o = a.obs
    lc, lg = np.log10(o.total_counts.values + 1), np.log10(o.n_genes_by_counts.values + 1)

    o["f_min_genes"] = o.n_genes_by_counts < MIN_GENES
    base = ~o.f_min_genes.values                      # robust statistics on nuclei above the floor
    # Upper depth bound. In the shallow libraries the UMI distribution is truncated at the Cell Ranger
    # calling threshold (mode sits on the cut-off), so a plain median+MAD bound would discard the
    # best-covered nuclei; the bound is therefore never allowed to remove more than the top 0.5 %.
    hi_thr = max(np.median(lc[base]) + NMAD_HIGH_DEPTH * mad(lc[base]), np.quantile(lc[base], MAX_HIGH_DEPTH_Q))
    o["f_high_depth"] = lc > hi_thr
    slope, icpt = np.polyfit(lc[base], lg[base], 1)
    resid = lg - (slope * lc + icpt)
    o["complexity_resid"] = resid
    o["f_low_complexity"] = resid < np.median(resid[base]) - NMAD_LOW_COMPLEXITY * mad(resid[base])
    mt_thr = float(np.clip(np.median(o.pct_counts_mt[base]) + NMAD_MT * mad(o.pct_counts_mt.values[base]), MT_FLOOR, MT_CAP))
    o["f_high_mt"] = o.pct_counts_mt > mt_thr
    rb_thr = float(np.clip(np.median(o.pct_counts_ribo[base]) + NMAD_RIBO * mad(o.pct_counts_ribo.values[base]), RIBO_FLOOR, RIBO_CAP))
    o["f_high_ribo"] = o.pct_counts_ribo > rb_thr
    o["pass_qc"] = ~(o.f_min_genes | o.f_high_depth | o.f_low_complexity | o.f_high_mt | o.f_high_ribo)
    a.uns["thr"] = dict(umi_hi=float(10 ** hi_thr), mt=mt_thr, ribo=rb_thr)

    # doublets: Scrublet on QC-passing nuclei of this sample
    o["doublet_score"] = np.nan
    o["predicted_doublet"] = False
    passed = o.pass_qc.values
    exp_rate = min(0.25, DOUBLET_RATE_PER_1K * passed.sum() / 1000)
    try:
        s = scr.Scrublet(a.X[passed].tocsc(), expected_doublet_rate=exp_rate, random_state=SEED)
        score, pred = s.scrub_doublets(verbose=False)
        # the automatic (bimodality) threshold is unreliable on shallow snRNA-seq libraries:
        # fall back to the expected-rate quantile when it is missing or far off the expected rate
        if pred is None or pred.mean() > 3 * exp_rate or pred.mean() < exp_rate / 4:
            pred = score >= np.quantile(score, 1 - exp_rate)
            a.uns["thr"]["doublet_mode"] = "expected-rate quantile"
        else:
            a.uns["thr"]["doublet_mode"] = "scrublet auto"
        o.loc[o.index[passed], "doublet_score"] = score
        o.loc[o.index[passed], "predicted_doublet"] = np.asarray(pred, dtype=bool)
    except Exception as e:  # Scrublet can fail on very small / shallow libraries: no doublet is removed then, and
        a.uns["thr"]["doublet_mode"] = f"failed: {type(e).__name__}"   # the failure is recorded in sample_qc_summary.tsv
        print(f"WARNING: Scrublet failed for {row['sample']}: {type(e).__name__}: {e}", flush=True)
    a.uns["thr"]["doublet_expected"] = exp_rate
    o["keep"] = o.pass_qc & ~o.predicted_doublet
    return a


def main():
    ss = sample_sheet()
    ss.to_csv(RES / "qc" / "sample_sheet.tsv", sep="\t", index=False)
    kept, metrics, summ = [], [], []
    for _, row in ss.iterrows():
        a = qc_one(row)
        o = a.obs
        k = o.keep.values
        summ.append(dict(
            sample=row["sample"], gsm=row.gsm, day=row.day, replicate=row.replicate, seq_run=row.seq_run,
            n_cellranger=a.n_obs, median_umi_raw=float(np.median(o.total_counts)),
            median_genes_raw=float(np.median(o.n_genes_by_counts)), median_pct_mt_raw=float(np.median(o.pct_counts_mt)),
            n_lt200_genes=int(o.f_min_genes.sum()), n_high_depth=int(o.f_high_depth.sum()),
            n_low_complexity=int(o.f_low_complexity.sum()), n_high_mt=int(o.f_high_mt.sum()),
            n_high_ribo=int(o.f_high_ribo.sum()), n_pass_qc=int(o.pass_qc.sum()),
            n_doublet=int(o.predicted_doublet.sum()), n_kept=int(k.sum()), frac_kept=float(k.mean()),
            median_umi_kept=float(np.median(o.total_counts[k])) if k.any() else np.nan,
            median_genes_kept=float(np.median(o.n_genes_by_counts[k])) if k.any() else np.nan,
            thr_umi_hi=a.uns["thr"]["umi_hi"], thr_pct_mt=a.uns["thr"]["mt"], thr_pct_ribo=a.uns["thr"]["ribo"],
            doublet_mode=a.uns["thr"]["doublet_mode"], doublet_expected=a.uns["thr"]["doublet_expected"]))
        print(summ[-1]["sample"], summ[-1]["n_cellranger"], "->", summ[-1]["n_kept"],
              "| median genes", summ[-1]["median_genes_raw"], "| mt thr", round(summ[-1]["thr_pct_mt"], 2),
              "|", summ[-1]["doublet_mode"], flush=True)
        metrics.append(o.copy())
        b = a[k].copy()
        b.uns = {}
        kept.append(b)
    pd.concat(metrics).to_csv(RES / "qc" / "cell_metrics_prefilter.tsv.gz", sep="\t")
    pd.DataFrame(summ).to_csv(RES / "qc" / "sample_qc_summary.tsv", sep="\t", index=False)
    adata = ad.concat(kept, join="outer", merge="same")
    adata.obs["sample"] = pd.Categorical(adata.obs["sample"], categories=list(ss["sample"]))
    adata.obs["day_label"] = pd.Categorical(adata.obs["day_label"], categories=[f"D{d}" for d in sorted(ss.day.unique())])
    for c in adata.obs.columns:
        if adata.obs[c].dtype == object:
            adata.obs[c] = adata.obs[c].astype("category")
    print(adata)
    adata.write_h5ad(RES / f"{TISSUE}_filtered_counts.h5ad", compression="gzip")
    print("QC_DONE")


if __name__ == "__main__":
    main()
