#!/usr/bin/env python3
"""Step 70 - Collect the key numbers quoted in the slides into results/summary.json (single source of truth).

Also writes results/deg/deg_significant_flagged.tsv.gz: every significant DEG with the flag "top-100 marker of
another cell type only" (the overlap that cannot be told apart from ambient RNA).
"""
from __future__ import annotations

import json
import re

import numpy as np
import pandas as pd
from scipy import stats

from common import DAY_LABELS, DEG_LFC, DEG_PADJ, EXCLUDED_LIBRARIES, LATE_DAY, P53_SET, RES, SENESCENCE_SIGNATURES

S = {}
qc = pd.read_csv(RES / "qc" / "sample_qc_summary.tsv", sep="\t")
S["qc"] = dict(
    n_libraries=int(len(qc)), n_barcodes=int(qc.n_cellranger.sum()), n_after_qc=int(qc.n_kept.sum()),
    n_lt200=int(qc.n_lt200_genes.sum()), n_high_mt=int(qc.n_high_mt.sum()), n_doublet=int(qc.n_doublet.sum()),
    median_umi_min=float(qc.median_umi_raw.min()), median_umi_max=float(qc.median_umi_raw.max()),
    median_umi_by_sample={r["sample"]: float(r.median_umi_raw) for _, r in qc.iterrows()},
    median_genes_by_sample={r["sample"]: float(r.median_genes_raw) for _, r in qc.iterrows()},
    n_cellranger_by_sample={r["sample"]: int(r.n_cellranger) for _, r in qc.iterrows()},
    n_kept_by_sample={r["sample"]: int(r.n_kept) for _, r in qc.iterrows()},
    seq_run_by_sample={r["sample"]: r.seq_run for _, r in qc.iterrows()},
    d1r3=(dict(n=int(qc.loc[qc["sample"] == "D1_r3", "n_cellranger"].iloc[0]), lt200=int(qc.loc[qc["sample"] == "D1_r3", "n_lt200_genes"].iloc[0]),
              median_umi=float(qc.loc[qc["sample"] == "D1_r3", "median_umi_raw"].iloc[0])) if "D1_r3" in EXCLUDED_LIBRARIES else None),
    n_after_sample_exclusion=int(qc.loc[~qc["sample"].isin(EXCLUDED_LIBRARIES), "n_kept"].sum()))

ct = pd.read_csv(RES / "annotation" / "celltype_qc.tsv", sep="\t", index_col=0)
drop = pd.read_csv(RES / "annotation" / "dropped_clusters_by_sample.tsv", sep="\t", index_col=0)
comp = pd.read_csv(RES / "annotation" / "composition_stats.tsv", sep="\t").set_index("cell_type")
S["annotation"] = dict(n_nuclei=int(ct.n.sum()), n_cell_types=int(len(ct)), n_by_type={k: int(v) for k, v in ct.n.items()},
                       dropped={k: int(v) for k, v in drop.sum(axis=1).items()}, n_dropped=int(drop.values.sum()),
                       dropped_pct_by_sample={k: round(float(100 * v / (v + n)), 3) for (k, v), n in zip(
                           drop.sum(axis=0).items(), pd.read_csv(RES / "annotation" / "celltype_counts_by_sample.tsv", sep="\t", index_col=0).sum(axis=1).reindex(drop.columns))},
                       composition={k: dict(pct_D0=round(float(r.mean_pct_D0), 4), **{f"pct_{LATE_DAY}": round(float(r[f"mean_pct_{LATE_DAY}"]), 4)}, trend_p=float(r.trend_p), trend_fdr=float(r.trend_fdr))
                                    for k, r in comp.iterrows()})

cq = pd.read_csv(RES / "annotation" / "cluster_qc_frozen.tsv", sep="\t", index_col=0)
S["annotation"]["n_clusters"] = int(len(cq))
S["annotation"]["dropped_median_umi"] = {k: float(v) for k, v in cq[cq.label.str.startswith("DROP")].set_index("label").median_umi.items()}
S["annotation"]["kept_cluster_median_umi_median"] = float(cq[~cq.label.str.startswith("DROP")].median_umi.median())
S["annotation"]["clustering_agreement"] = (RES / "annotation" / "clustering_agreement.txt").read_text().strip()
# One-off comparison of two independent clustering runs (dev_ari_between_runs.py, dev_compare_runs.py). The two
# files exist only where that comparison has been made; without them the deck leaves these two numbers out.
_ari, _cmp = RES / "cluster" / "ari_between_runs.txt", RES / "cluster" / "comparison_between_runs.txt"
_m1 = re.search(r"n=\d+\): ([0-9.]+)", _ari.read_text()) if _ari.exists() else None
_m2 = re.search(r"both runs: ([0-9.]+)%", _cmp.read_text()) if _cmp.exists() else None
S["annotation"]["two_run_comparison"] = (dict(ari=float(_m1.group(1)), celltype_agreement_pct=float(_m2.group(1)))
                                         if _m1 and _m2 else None)
S["qc"]["n_kept_D2"] = int(qc.loc[qc.day == 2, "n_kept"].sum())
S["qc"]["n_pass_filters"] = int(qc.n_pass_qc.sum())          # before doublet removal
_an = qc[~qc["sample"].isin(EXCLUDED_LIBRARIES)]               # the libraries that are analysed
S["qc"]["n_libraries_analysed"] = int(len(_an))
S["qc"]["analysed_median_umi_min"] = float(_an.median_umi_raw.min())
S["qc"]["analysed_median_umi_max"] = float(_an.median_umi_raw.max())
S["qc"]["n_high_depth"] = int(qc.n_high_depth.sum())
S["qc"]["n_low_complexity"] = int(qc.n_low_complexity.sum())
S["qc"]["n_high_ribo"] = int(qc.n_high_ribo.sum())

deg = pd.read_csv(RES / "deg" / "deg_all.tsv.gz", sep="\t")
ds =pd.read_csv(RES / "deg" / "deg_summary.tsv", sep="\t")
gs = pd.read_csv(RES / "deg" / "gsea_all.tsv", sep="\t")
gs["NES"] = pd.to_numeric(gs.NES, errors="coerce")
gs["fdr"] = pd.to_numeric(gs["FDR q-val"], errors="coerce")
S["deg"] = dict(
    n_cell_types_tested=int(ds.cell_type.nunique()), n_tests=int(len(ds)),
    total_by_contrast={c: dict(up=int(d.n_up.sum()), down=int(d.n_down.sum())) for c, d in ds.groupby("contrast")},
    top_cell_types_D1={r.cell_type: int(r.n_up + r.n_down) for _, r in ds[ds.contrast == "D1_vs_D0"].assign(t=lambda x: x.n_up + x.n_down).sort_values("t", ascending=False).head(6).iterrows()})
# Ambient-RNA suspects: a DEG in cell type X that is a top-100 marker of a different cell type (and not of X).
# Such genes cannot be distinguished from a change in ambient contamination between libraries.
mk = pd.read_csv(RES / "annotation" / "celltype_markers.tsv", sep="\t")
marker_of = mk.groupby("names").group.agg(set).to_dict()
sig = deg[(deg.padj < DEG_PADJ) & (deg.log2FoldChange.abs() >= DEG_LFC)].copy()
sig["ambient_suspect"] = [bool(marker_of.get(g)) and (c not in marker_of[g]) for g, c in zip(sig.gene, sig.cell_type)]
sig["dir"] = np.where(sig.log2FoldChange > 0, "up", "down")
sig.to_csv(RES / "deg" / "deg_significant_flagged.tsv.gz", sep="\t", index=False)
S["deg"]["ambient_suspect"] = {f"{c}|{d}": dict(n=int(len(x)), n_suspect=int(x.ambient_suspect.sum()), pct=round(float(100 * x.ambient_suspect.mean()), 3))
                               for (c, d), x in sig.groupby(["contrast", "dir"])}
S["deg"]["ambient_suspect"]["all"] = dict(n=int(len(sig)), n_suspect=int(sig.ambient_suspect.sum()), pct=round(float(100 * sig.ambient_suspect.mean()), 3))
# background: the same flag over ALL tested gene x cell type x contrast records
# (how often is any tested gene a listed marker of another cell type only?)
_bg = np.array([bool(marker_of.get(g)) and (c not in marker_of[g]) for g, c in zip(deg.gene, deg.cell_type)])
_tested = deg.padj.notna().values
S["deg"]["ambient_suspect"]["background_pct_all_tested"] = round(float(100 * _bg[_tested].mean()), 3)
S["deg"]["ambient_suspect"]["n_tested_records"] = int(_tested.sum())
rec = sig[~sig.ambient_suspect].groupby(["contrast", "dir", "gene"]).cell_type.nunique().rename("n").reset_index()
S["deg"]["recurrent_non_ambient"] = {f"{c}|{d}": x.sort_values("n", ascending=False).head(15)[["gene", "n"]].values.tolist() for (c, d), x in rec.groupby(["contrast", "dir"])}
for g in ["Cdkn1a", "Eda2r", "Mdm2", "Ccng1", "Aen", "Trp53inp1", "Fkbp5", "Zbtb16", "Tsc22d3", "Per1", "Cdkn2a", "Mki67", "Top2a", "Gdf15",
          "S100a8", "S100a9", "Il6", "Ccl2"]:
    d = deg[deg.gene == g]
    S["deg"][g] = dict(
        n_tested=int(len(d)), n_cell_types_tested=int(d.cell_type.nunique()),
        n_sig_up_by_contrast={c: int(((x.padj < 0.05) & (x.log2FoldChange > 0)).sum()) for c, x in d.groupby("contrast")},
        lfc_by_contrast_at_max_cell_type=(None if d.empty else {
            c: round(float(v), 2) for c, v in d[d.cell_type == d.loc[d.log2FoldChange.idxmax(), "cell_type"]].set_index("contrast").log2FoldChange.items()}),
        n_up_by_contrast={c: f"{int((x.log2FoldChange > 0).sum())}/{len(x)}" for c, x in d.groupby("contrast")},
        median_lfc_by_contrast={c: round(float(x.log2FoldChange.median()), 2) for c, x in d.groupby("contrast")},
        max_lfc=(None if d.empty else dict(cell_type=d.loc[d.log2FoldChange.idxmax(), "cell_type"], contrast=d.loc[d.log2FoldChange.idxmax(), "contrast"],
                                           lfc=round(float(d.log2FoldChange.max()), 2))))
S["gsea"] = {}
for term in [P53_SET, "HALLMARK_P53_PATHWAY", "HALLMARK_E2F_TARGETS", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
             "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"] + SENESCENCE_SIGNATURES:
    d = gs[gs.Term == term]
    S["gsea"][term] = dict(n=int(len(d)), n_pos_sig=int(((d.NES > 0) & (d.fdr < 0.05)).sum()), n_neg_sig=int(((d.NES < 0) & (d.fdr < 0.05)).sum()),
                           by_contrast={c: dict(pos_sig=int(((x.NES > 0) & (x.fdr < 0.05)).sum()), neg_sig=int(((x.NES < 0) & (x.fdr < 0.05)).sum()), n=int(len(x)),
                                                median_nes=round(float(x.NES.median()), 2)) for c, x in d.groupby("contrast")})
# cell types in which the p53 set was tested on all four days and is significantly positive on every one of them
_pp = gs[(gs.Term == "p53_targets_core") & (gs.NES > 0) & (gs.fdr < 0.05)]
S["gsea"]["p53_core_sig_all_tested_days"] = sorted(c for c, x in _pp.groupby("cell_type")
                                                   if x.contrast.nunique() == gs[gs.cell_type == c].contrast.nunique() == len(DAY_LABELS) - 1)
S["gsea"]["n_gene_sets_tested"] = int(gs.Term.nunique())

sen = RES / "senescence"
allc = pd.read_csv(sen / "sample_all_scores.tsv", sep="\t")
tr = pd.read_csv(sen / "trend_stats.tsv", sep="\t")
dep = pd.read_csv(sen / "depth_dependence.tsv", sep="\t", index_col=0)
cell = pd.read_csv(sen / "cell_scores.tsv.gz", sep="\t", usecols=["day_label", "log10_umi", "auc_SenCat_ML_all", "auc_ignore0_SenCat_ML_all", "adj_SenCat_ML_all"])
thin = pd.read_csv(sen / "thinned_stats.tsv", sep="\t").set_index("metric")
cov = pd.read_csv(sen / "signature_coverage.tsv", sep="\t").set_index("signature")
ta = tr[tr.cell_type == "All nuclei"].set_index("metric")
S["senescence"] = dict(
    rho_raw_all=round(float(cell.log10_umi.corr(cell.auc_SenCat_ML_all, method="spearman")), 2),
    rho_adj_all=round(float(cell.log10_umi.corr(cell.adj_SenCat_ML_all, method="spearman")), 2),
    rho_raw_range=[round(float(dep.rho_raw.min()), 2), round(float(dep.rho_raw.max()), 2)],
    pct_sen_like_by_day={d: round(float(100 * allc.frac_sen_like[allc.day_label == d].mean()), 4) for d in DAY_LABELS},
    sen_like_trend_p=float(ta.loc["frac_sen_like", "trend_p"]),
    signature_trend={k.replace("mean_adj_", ""): dict(slope=float(r.slope_per_day), trend_p=float(r.trend_p), **{f"p_{LATE_DAY}_vs_D0": float(r[f"welch_p_{LATE_DAY}_vs_D0"])},
                                                      p_D1_vs_D0=float(r.welch_p_D1_vs_D0), mean_D0=float(r.mean_D0), mean_D1=float(r.mean_D1),
                                                      **{f"mean_{LATE_DAY}": float(r[f"mean_{LATE_DAY}"])})
                     for k, r in ta.iterrows() if k.startswith("mean_adj_")},
    # sensitivity: depth curve fitted within libraries (library intercepts) + D0 threshold balanced over D0 libraries
    signature_trend_within_library_depth={
        k.replace("mean_adjlib_", ""): dict(slope=float(r.slope_per_day), trend_p=float(r.trend_p), **{f"p_{LATE_DAY}_vs_D0": float(r[f"welch_p_{LATE_DAY}_vs_D0"])},
                                            p_D1_vs_D0=float(r.welch_p_D1_vs_D0), mean_D0=float(r.mean_D0), mean_D1=float(r.mean_D1),
                                            **{f"mean_{LATE_DAY}": float(r[f"mean_{LATE_DAY}"])})
        for k, r in ta.iterrows() if k.startswith("mean_adjlib_")},
    pct_sen_like_within_library_depth_by_day={d: round(float(100 * allc.frac_sen_like_lib[allc.day_label == d].mean()), 4) for d in DAY_LABELS},
    sen_like_within_library_depth_trend_p=float(ta.loc["frac_sen_like_lib", "trend_p"]),
    sen_like_p_D1_vs_D0=float(ta.loc["frac_sen_like", "welch_p_D1_vs_D0"]), **{f"sen_like_p_{LATE_DAY}_vs_D0": float(ta.loc["frac_sen_like", f"welch_p_{LATE_DAY}_vs_D0"])},
    thinned={k.replace("thin_", ""): {c: float(v) for c, v in r.items()} for k, r in thin.iterrows()},
    coverage={k: dict(n=int(r.n_genes), in_matrix=int(r.n_in_matrix), detected=int(r.n_detected_ge1pct)) for k, r in cov.iterrows()})
_th = pd.read_csv(sen / "thinned_scores.tsv", sep="\t")
S["senescence"]["n_thinned"] = int(_th.loc[_th.cell_type == "All nuclei", "n"].sum())
S["senescence"]["rho_raw_ignore_zeros_all"] = round(float(cell.log10_umi.corr(cell.auc_ignore0_SenCat_ML_all, method="spearman")), 2)
S["senescence"]["rho_raw_ignore_zeros_range"] = [round(float(dep.rho_raw_ignore_zeros.min()), 2), round(float(dep.rho_raw_ignore_zeros.max()), 2)]
S["annotation"]["n_annotated_by_day"] = {k: int(v) for k, v in cell.day_label.value_counts().items()}
_aw = pd.read_csv(sen / "aucell_window.tsv", sep="\t").set_index("sample")
S["senescence"]["aucell_window_genes"] = int(_aw.window_genes.iloc[0])
S["senescence"]["pct_nuclei_below_window"] = round(float(_aw.loc["ALL", "pct_nuclei_below_window"]), 2)
_loo = pd.read_csv(sen / "d0_leave_one_out.tsv", sep="\t")
S["senescence"]["d0_leave_one_out"] = {r["sample"]: dict(in_sample=round(float(r.pct_called_in_sample_threshold), 4),
                                                          held_out=round(float(r.pct_called_held_out), 4),
                                                          other_days=round(float(r.pct_called_other_days_with_this_threshold), 4))
                                       for _, r in _loo.iterrows()}
_ta = _th[_th.cell_type == "All nuclei"]
S["senescence"]["thinned_pct_called_by_day"] = {dl: round(float(100 * _ta.thin_frac_called[_ta.day_label == dl].mean()), 4) for dl in DAY_LABELS}
_p = np.array([S["senescence"]["signature_trend"][k]["trend_p"] for k in SENESCENCE_SIGNATURES])
for k, q in zip(SENESCENCE_SIGNATURES, stats.false_discovery_control(_p)):
    S["senescence"]["signature_trend"][k]["trend_fdr_7_signatures"] = float(q)
S["senescence"]["lib_pct_sen_like"] = {r["sample"]: round(float(100 * r.frac_sen_like), 4) for _, r in allc.iterrows()}
rc = pd.read_csv(sen / "refinement_check_by_library.tsv", sep="\t")
rc["kind"] = np.where(rc.run.str.startswith("random"), "random", rc.run)
S["refinement_check"] = {f"{k} | {s}": {d: round(float(x.pct_called[x.day_label == d].mean()), 4) for d in DAY_LABELS}
                         for (k, s), x in rc[rc.scoring != "refined on training libraries"].groupby(["kind", "scoring"])}
# libraries that were used neither for the refinement nor for the threshold (one per day)
_ho = rc[(rc.scoring == "refined on training libraries") & rc.held_out_library]
S["refinement_check"]["held_out_libraries"] = {k: {d: round(float(x.pct_called[x.day_label == d].mean()), 4) for d in DAY_LABELS}
                                               for k, x in _ho.groupby("kind")}
S["refinement_check"]["held_out_library_names"] = sorted(_ho["sample"].unique().tolist())
_me = pd.read_csv(RES / "annotation" / "celltype_marker_evidence.tsv", sep="\t")
S["annotation"]["marker_evidence"] = {ct: dict(supported=x.gene[x.supported].tolist(), not_supported=x.gene[~x.supported].tolist())
                                      for ct, x in _me.groupby("cell_type", sort=False)}
rg = pd.read_csv(sen / "refinement_check_genes.tsv", sep="\t")
S["refinement_check"]["top_refined_sencat_genes"] = rg[rg.run == "SenCat ML all (ref = D0)"].gene.head(25).tolist()

# runs of the original authors' R workflow (steps 90-95), when they have been made
_rc = RES / "r_check" / "summary.json"
S["r_check"] = json.loads(_rc.read_text()) if _rc.exists() else None

(RES / "summary.json").write_text(json.dumps(S, indent=1, ensure_ascii=False))
print("wrote", RES / "summary.json", "| sections:", ", ".join(S))
