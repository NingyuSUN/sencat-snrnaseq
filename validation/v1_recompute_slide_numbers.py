#!/usr/bin/env python3
"""Independent recomputation of the aggregate numbers printed on the slides, straight from the primary
result tables (per-nucleus / per-gene tables). It deliberately does NOT read results/summary.json or reuse
code/70_summary_numbers.py, so that a disagreement between the two code paths becomes visible.

Output: validation/tables/recomputed.tsv   (claim_id, value, derivation)
"""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy import stats

P = Path(__file__).resolve().parents[1]
R = P / "results"
OUT = P / "validation" / "tables"
OUT.mkdir(parents=True, exist_ok=True)
rows = []


def put(claim_id, value, how):
    rows.append(dict(claim_id=claim_id, value=value, derivation=how))


# ------------------------------------------------------------------ QC (per-nucleus table of all barcodes)
m = pd.read_csv(R / "qc" / "cell_metrics_prefilter.tsv.gz", sep="\t", index_col=0)
put("qc.n_libraries", m["sample"].nunique(), "distinct samples in cell_metrics_prefilter")
put("qc.n_barcodes", len(m), "rows of cell_metrics_prefilter")
per = m.groupby("sample")
med = per.total_counts.median()
put("qc.median_umi_min", med.min(), "min over libraries of median total_counts")
put("qc.median_umi_max", med.max(), "max over libraries of median total_counts")
put("qc.depth_fold", med.max() / med.min(), "ratio of the two")
put("qc.n_per_library_min", per.size().min(), "smallest library")
put("qc.n_per_library_max", per.size().max(), "largest library")
for s in ["D0_r1", "D0_r2", "D0_r3", "D4_r1", "D4_r2", "D4_r3", "D1_r3"]:
    put(f"qc.median_umi.{s}", med[s], "median total_counts")
d = m[m["sample"] == "D1_r3"]
put("qc.D1_r3.n", len(d), "barcodes of D1_r3")
put("qc.D1_r3.lt200", int(d.f_min_genes.sum()), "barcodes of D1_r3 with < 200 genes")
put("qc.D1_r3.pct_lt200", 100 * d.f_min_genes.mean(), "percent")
put("qc.median_pct_mt_max", per.pct_counts_mt.median().max(), "largest library median of pct mt")
for flag, name in [("f_min_genes", "lt200"), ("f_high_depth", "high_depth"), ("f_low_complexity", "low_complexity"),
                   ("f_high_mt", "high_mt"), ("f_high_ribo", "high_ribo"), ("predicted_doublet", "doublet")]:
    put(f"qc.n_{name}", int(m[flag].sum()), f"sum of {flag}")
put("qc.n_after_qc", int(m.keep.sum()), "sum of keep")
put("qc.n_after_sample_exclusion", int(m.keep[m["sample"] != "D1_r3"].sum()), "keep, without D1_r3")
put("qc.n_kept_D2", int(m.keep[m.day == 2].sum()), "keep, day 2 libraries")
put("qc.seq_runs_D0_D1", ",".join(sorted(m.seq_run[m.day <= 1].unique())), "sequencing runs of day 0-1 libraries")
put("qc.seq_runs_D2_D6", ",".join(sorted(m.seq_run[m.day >= 2].unique())), "sequencing runs of day 2-6 libraries")

# ------------------------------------------------------------------ clustering / annotation
fz = pd.read_csv(P / "code" / "frozen" / "cluster_assignments.tsv.gz", sep="\t", index_col=0, dtype={"cluster": str})
cs = pd.read_csv(R / "senescence" / "cell_scores.tsv.gz", sep="\t", index_col=0)
put("ann.n_clusters", fz.cluster.nunique(), "distinct clusters in the frozen assignment")
put("ann.n_clustered", len(fz), "nuclei in the frozen assignment")
put("ann.n_annotated", len(cs), "rows of cell_scores (annotated nuclei)")
put("ann.n_cell_types", cs.cell_type.nunique(), "distinct cell types")
dropped = fz.index.difference(cs.index)
put("ann.n_dropped", len(dropped), "clustered nuclei that are not annotated")
put("ann.pct_dropped", 100 * len(dropped) / len(fz), "percent of clustered nuclei")
dc = fz.loc[dropped, "cluster"].value_counts()
put("ann.n_dropped_clusters", len(dc), "clusters that are entirely dropped")
umi = m.total_counts.reindex(fz.index)
cmed = umi.groupby(fz.cluster).median()
sizes = dc.sort_values(ascending=False)
names = ["low_information", "ambient_high", "multiplet"]          # by size, as on the slide
for name, cl in zip(names, sizes.index):
    put(f"ann.dropped.{name}.n", int(sizes[cl]), f"size of dropped cluster {cl}")
    put(f"ann.dropped.{name}.median_umi", cmed[cl], f"median UMI of dropped cluster {cl}")
kept_clusters = [c for c in cmed.index if c not in dc.index]
put("ann.multiplet_umi_fold", cmed[sizes.index[2]] / cmed[kept_clusters].median(), "median UMI of the multiplet cluster / median of kept clusters' medians")
smp = pd.Series(fz.index.str.rsplit("_", n=1).str[0], index=fz.index)
dp = 100 * pd.Series(fz.index.isin(dropped), index=fz.index).groupby(smp).mean()
put("ann.dropped_pct.D0_r2", dp["D0_r2"], "percent of the library's clustered nuclei dropped")
put("ann.dropped_pct.D6_r1", dp["D6_r1"], "percent of the library's clustered nuclei dropped")
lineage = {"Epithelial": ["AT1", "AT2", "Club", "Ciliated", "Neuroendocrine/neural"],
           "Endothelial": ["gCap EC", "aCap EC", "Arterial EC", "Venous EC", "Lymphatic EC"],
           "Immune": ["Alveolar macrophage", "Myeloid (mono/neut/IM)", "T/NK cell", "B cell"]}
present = set(cs.cell_type)
for k, v in lineage.items():
    put(f"ann.n_types.{k}", len(present & set(v)), "cell types of this lineage present")
put("ann.n_types.Mesenchymal", len(present - set(sum(lineage.values(), []))), "remaining cell types")

# composition (library-level percentages, logit ~ day)
cnt = pd.crosstab(cs["sample"], cs["cell_type"])
prop = cnt.div(cnt.sum(axis=1), axis=0)
day = cs.groupby("sample").day.first().reindex(prop.index).astype(float)
pv = {}
for ct in prop.columns:
    p = prop[ct].clip(lower=0.5 / cnt.sum(axis=1), upper=1 - 1e-6)
    pv[ct] = stats.linregress(day.values, np.log(p / (1 - p)).values).pvalue
    if ct in ("T/NK cell", "B cell"):
        key = ct.split()[0].replace("/", "")
        put(f"comp.{key}.pct_D0", 100 * prop[ct][day == 0].mean(), "mean of library percentages at D0")
        put(f"comp.{key}.pct_D6", 100 * prop[ct][day == 6].mean(), "mean of library percentages at D6")
fdr = pd.Series(stats.false_discovery_control(np.array(list(pv.values()))), index=list(pv))
for ct, key in [("AT1", "AT1"), ("Club", "Club"), ("Pericyte", "Pericyte"), ("Smooth muscle", "SMC")]:
    put(f"comp.{key}.trend_p", pv[ct], "linear regression of logit proportion on day")
put("comp.min_fdr", fdr.min(), "smallest BH-adjusted trend p over all cell types")
put("comp.n_fdr_lt_0.05", int((fdr < 0.05).sum()), "cell types with FDR < 0.05")

# agreement between the two independent clustering runs (cell-type level)
_run1_scores = R / "cluster" / "run1_cell_scores.tsv.gz"
_cmp_runs = R / "cluster" / "comparison_between_runs.txt"
if _run1_scores.exists():
    old = pd.read_csv(_run1_scores, sep="\t", index_col=0, usecols=[0, 4])
    both = old.index.intersection(cs.index)
    put("ann.celltype_agreement_pct", 100 * (old.loc[both].iloc[:, 0] == cs.loc[both, "cell_type"]).mean(), "identical label among nuclei annotated in both runs")
elif _cmp_runs.exists():
    _m_cmp = re.search(r"both runs: ([0-9.]+)%", _cmp_runs.read_text(encoding="utf-8"))
    if _m_cmp:
        put("ann.celltype_agreement_pct", float(_m_cmp.group(1)), "recorded one-off two-run comparison (run1_cell_scores.tsv.gz not tracked)")

# ------------------------------------------------------------------ DEG
deg = pd.read_csv(R / "deg" / "deg_all.tsv.gz", sep="\t")
sig = deg[(deg.padj < 0.05) & (deg.log2FoldChange.abs() >= 0.585)]
put("deg.n_cell_types", deg.cell_type.nunique(), "cell types with DE results")
put("deg.n_contrasts", deg.groupby(["cell_type", "contrast"]).ngroups, "cell type x contrast combinations")
for c in ["D1", "D2", "D4", "D6"]:
    put(f"deg.total.{c}", int((sig.contrast == f"{c}_vs_D0").sum()), "padj<0.05 and |log2FC|>=0.585")
put("deg.total.all", len(sig), "all contrasts")
d1 = sig[sig.contrast == "D1_vs_D0"].cell_type.value_counts()
for ct, key in [("gCap EC", "gCap"), ("aCap EC", "aCap"), ("AT2", "AT2"), ("AT1", "AT1")]:
    put(f"deg.D1.{key}", int(d1[ct]), "significant DEGs at D1")
put("deg.D1.rank4", ",".join(d1.index[:4]), "four cell types with most D1 DEGs, in order")
mk = pd.read_csv(R / "annotation" / "celltype_markers.tsv", sep="\t")
marker_of = mk.groupby("names").group.agg(set)
susp = np.array([(g in marker_of.index) and (c not in marker_of[g]) for g, c in zip(sig.gene, sig.cell_type)])
put("deg.ambient.n", int(susp.sum()), "significant DEGs that are a listed marker of another cell type only")
put("deg.ambient.pct", 100 * susp.mean(), "percent of all significant DEGs")
d1d = ((sig.contrast == "D1_vs_D0") & (sig.log2FoldChange < 0)).values
put("deg.ambient.pct_D1_down", 100 * susp[d1d].mean(), "percent among D1 down-regulated DEGs")


def gene(g):
    return deg[deg.gene == g]


c = gene("Cdkn1a")
for dname in ["D1", "D6"]:
    x = c[c.contrast == f"{dname}_vs_D0"]
    put(f"deg.Cdkn1a.{dname}.n_tested", len(x), "cell types in which Cdkn1a was tested")
    put(f"deg.Cdkn1a.{dname}.n_up", int((x.log2FoldChange > 0).sum()), "with positive log2FC")
    put(f"deg.Cdkn1a.{dname}.median_lfc", x.log2FoldChange.median(), "median log2FC")
put("deg.Cdkn1a.max_lfc", c.log2FoldChange.max(), "largest log2FC")
put("deg.Cdkn1a.max_where", c.loc[c.log2FoldChange.idxmax(), "cell_type"] + "|" + c.loc[c.log2FoldChange.idxmax(), "contrast"], "where")
e = gene("Eda2r")
for dname in ["D1", "D2", "D4", "D6"]:
    x = e[e.contrast == f"{dname}_vs_D0"]
    put(f"deg.Eda2r.{dname}.n_tested", len(x), "tested")
    put(f"deg.Eda2r.{dname}.n_up", int((x.log2FoldChange > 0).sum()), "positive log2FC")
    put(f"deg.Eda2r.{dname}.median_lfc", x.log2FoldChange.median(), "median log2FC")
g15 = gene("Gdf15")
put("deg.Gdf15.max_lfc", g15.log2FoldChange.max(), "largest log2FC")
put("deg.Gdf15.max_where", g15.loc[g15.log2FoldChange.idxmax(), "cell_type"], "cell type")
f = gene("Fkbp5")
x = f[f.contrast == "D4_vs_D0"]
put("deg.Fkbp5.D4.n_tested", len(x), "tested")
put("deg.Fkbp5.D4.n_sig_up", int(((x.padj < 0.05) & (x.log2FoldChange > 0)).sum()), "padj<0.05 and up")
for g in ["Fkbp5", "Tsc22d3", "Zbtb16", "Per1"]:
    for dname in ["D1", "D2", "D4", "D6"]:
        x = gene(g)
        x = x[x.contrast == f"{dname}_vs_D0"]
        put(f"deg.{g}.{dname}.frac_up", (x.log2FoldChange > 0).mean(), "fraction of tested cell types with positive log2FC")
for g in ["Cdkn2a", "Mki67", "Top2a", "Il6", "Ccl2"]:
    put(f"deg.{g}.n_tested", len(gene(g)), "cell type x contrast combinations in which the gene was tested")

# ------------------------------------------------------------------ GSEA
gs = pd.read_csv(R / "deg" / "gsea_all.tsv", sep="\t")
gs["NES"] = pd.to_numeric(gs.NES, errors="coerce")
gs["fdr"] = pd.to_numeric(gs["FDR q-val"], errors="coerce")
for term, key in [("p53_targets_core", "p53core"), ("SenCat_ML_all", "SenCat"), ("SenMayo", "SenMayo"),
                  ("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "EMT")]:
    x = gs[gs.Term == term]
    put(f"gsea.{key}.n", len(x), "tests")
    put(f"gsea.{key}.pos_sig", int(((x.NES > 0) & (x.fdr < 0.05)).sum()), "NES>0 and FDR<0.05")
    put(f"gsea.{key}.neg_sig", int(((x.NES < 0) & (x.fdr < 0.05)).sum()), "NES<0 and FDR<0.05")
x = gs[(gs.Term == "p53_targets_core") & (gs.contrast == "D6_vs_D0")]
put("gsea.p53core.D6.n", len(x), "tests at D6")
put("gsea.p53core.D6.pos_sig", int(((x.NES > 0) & (x.fdr < 0.05)).sum()), "significant positive at D6")
am = gs[(gs.cell_type == "Alveolar macrophage") & (gs.Term == "HALLMARK_E2F_TARGETS")]
put("gsea.E2F.AM.n_neg_sig", int(((am.NES < 0) & (am.fdr < 0.05)).sum()), "contrasts with significant negative E2F targets in alveolar macrophages")
for term, key in [("HALLMARK_P53_PATHWAY", "HMp53"), ("HALLMARK_INTERFERON_ALPHA_RESPONSE", "IFNa"), ("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "TNFa")]:
    for dname in ["D1", "D2", "D4", "D6"]:
        x = gs[(gs.Term == term) & (gs.contrast == f"{dname}_vs_D0")]
        put(f"gsea.{key}.{dname}.pos_sig", int(((x.NES > 0) & (x.fdr < 0.05)).sum()), "significant positive")

# ------------------------------------------------------------------ senescence scores (per-nucleus table)
put("sen.rho_raw", stats.spearmanr(cs.log10_umi, cs.auc_SenCat_ML_all)[0], "Spearman, all nuclei")
put("sen.rho_adj", stats.spearmanr(cs.log10_umi, cs.adj_SenCat_ML_all)[0], "Spearman, all nuclei")
within = cs.groupby("cell_type").apply(lambda d: stats.spearmanr(d.log10_umi, d.auc_SenCat_ML_all)[0])
put("sen.rho_raw_within_min", within.min(), "smallest within-cell-type Spearman")
put("sen.rho_raw_within_max", within.max(), "largest within-cell-type Spearman")
lib = cs.groupby(["sample", "day", "day_label"]).agg(frac=("sen_like", "mean"), senmayo=("adj_SenMayo", "mean"),
                                                     sensig=("adj_SenSig", "mean"), sencat=("adj_SenCat_ML_all", "mean")).reset_index()
for dl, g in lib.groupby("day_label"):
    put(f"sen.pct_sen_like.{dl}", 100 * g.frac.mean(), "mean over libraries of the fraction of called nuclei")
put("sen.sen_like_trend_p", stats.linregress(lib.day.astype(float), lib.frac).pvalue, "library fraction ~ day")
for col in ["senmayo", "sensig", "sencat"]:
    lr = stats.linregress(lib.day.astype(float), lib[col])
    put(f"sen.{col}.trend_p", lr.pvalue, "library mean corrected score ~ day")
    put(f"sen.{col}.slope_sign", int(np.sign(lr.slope)), "sign of the slope")
# D0 call rate by construction (99th percentile within cell type): overall fraction of D0 nuclei called
put("sen.pct_called_D0_pooled", 100 * cs.sen_like[cs.day_label == "D0"].mean(), "pooled D0 nuclei called")

th = pd.read_csv(R / "senescence" / "thinned_scores.tsv", sep="\t")
ta = th[th.cell_type == "All nuclei"]
put("thin.n", int(ta.n.sum()), "nuclei with >= 500 UMI")
for col, key in [("thin_SenCat_ML_all", "SenCat"), ("thin_p53_targets_core", "p53")]:
    a, b1, b6 = ta[col][ta.day_label == "D0"], ta[col][ta.day_label == "D1"], ta[col][ta.day_label == "D6"]
    put(f"thin.{key}.mean_D0", a.mean(), "mean of library means")
    put(f"thin.{key}.mean_D6", b6.mean(), "mean of library means")
    put(f"thin.{key}.fold_D1", b1.mean() / a.mean(), "D1 / D0")
    put(f"thin.{key}.fold_D6", b6.mean() / a.mean(), "D6 / D0")
    put(f"thin.{key}.p_D1", stats.ttest_ind(b1, a, equal_var=False).pvalue, "Welch t, libraries")
    put(f"thin.{key}.p_D6", stats.ttest_ind(b6, a, equal_var=False).pvalue, "Welch t, libraries")

rc = pd.read_csv(R / "senescence" / "refinement_check_by_library.tsv", sep="\t")
rf = rc[rc.scoring == "refined (label-supervised)"]      # all libraries; the held-out evaluation is a separate scoring label
sets = {"sencat": rf[rf.run == "SenCat ML all (ref = D0)"], "random": rf[rf.run.str.startswith("random")],
        "mirror": rf[rf.run == "SenCat ML all (ref = D6, mirror)"]}
for key, x in sets.items():
    for dl, g in x.groupby("day_label"):
        put(f"refine.{key}.{dl}", g.pct_called.mean(), "mean over libraries (and runs) of percent called")
put("refine.n_random_runs", rf.run[rf.run.str.startswith("random")].nunique(), "random gene lists")
genes = pd.read_csv(R / "senescence" / "refinement_check_genes.tsv", sep="\t")
put("refine.sencat.top6", ",".join(genes[genes.run == "SenCat ML all (ref = D0)"].gene.head(6)), "first six genes of the refined SenCat list")
put("refine.sencat.n_genes", int((genes.run == "SenCat ML all (ref = D0)").sum()), "size of the refined SenCat list")

# ------------------------------------------------------------------ qualitative statements, turned into checkable values
put("comp.four_trends_p_lt_0.05", all(pv[c] < 0.05 for c in ["AT1", "Club", "Pericyte", "Smooth muscle"]), "AT1, Club, pericyte, smooth muscle all trend p < 0.05")
put("qc.D4_all_below_D0_r3", bool((med[["D4_r1", "D4_r2", "D4_r3"]] < med["D0_r3"]).all()), "all three D4 libraries shallower than the deep D0 library")
for g in ["S100a8", "S100a9"]:
    x = gene(g)
    x = x[x.contrast == "D1_vs_D0"]
    put(f"deg.{g}.D1.n_tested", len(x), "cell types tested at D1")
    put(f"deg.{g}.D1.n_sig_up", int(((x.padj < 0.05) & (x.log2FoldChange >= 0.585)).sum()), "significantly up at D1")
    put(f"deg.{g}.D1.n_up", int((x.log2FoldChange > 0).sum()), "positive log2FC at D1")
for g in ["Rtkn2", "Cfap299"]:
    x = gene(g)
    x = x[(x.contrast == "D1_vs_D0") & x.cell_type.isin(["gCap EC", "aCap EC", "Arterial EC", "Venous EC", "Lymphatic EC"])]
    put(f"deg.{g}.D1.EC.n_tested", len(x), "endothelial cell types tested at D1")
    put(f"deg.{g}.D1.EC.n_sig_down", int(((x.padj < 0.05) & (x.log2FoldChange <= -0.585)).sum()), "significantly down")
nonamb = sig[~susp]
for g in ["Cdkn1a", "Ccng1", "Trp53inp1", "Bcl2l1", "Fkbp5", "Hif3a", "Cry1", "Cebpd", "Xdh", "Gsta3", "Txnrd1"]:
    x = nonamb[(nonamb.gene == g) & (nonamb.log2FoldChange > 0)]
    put(f"deg.shared_up.{g}", int(x.groupby("contrast").cell_type.nunique().max()) if len(x) else 0,
        "largest number of cell types (over contrasts) with a significant, non-ambient-suspect increase")
for g in ["Igfbp3", "Igfbp7"]:
    x = gene(g)
    put(f"deg.{g}.n_sig_down", int(((x.padj < 0.05) & (x.log2FoldChange < 0)).sum()), "cell type x contrast with padj<0.05 and negative log2FC")
    put(f"deg.{g}.n_sig_up", int(((x.padj < 0.05) & (x.log2FoldChange > 0)).sum()), "cell type x contrast with padj<0.05 and positive log2FC")
for g in ["Isg15", "Ifit1", "Ifit3"]:
    x = gene(g)
    x = x[x.cell_type == "Mesothelial"]
    put(f"deg.{g}.Mesothelial.n_tested", len(x), "contrasts tested in mesothelial cells")
    put(f"deg.{g}.Mesothelial.n_up", int((x.log2FoldChange > 0).sum()), "with positive log2FC")
    put(f"deg.{g}.Mesothelial.n_sig_up", int(((x.padj < 0.05) & (x.log2FoldChange > 0)).sum()), "with padj<0.05")
for g in ["Knl1", "Diaph3"]:
    x = gene(g)
    x = x[x.cell_type == "Alveolar macrophage"]
    put(f"deg.{g}.AM.n_tested", len(x), "contrasts tested in alveolar macrophages")
    put(f"deg.{g}.AM.n_sig_down", int(((x.padj < 0.05) & (x.log2FoldChange < 0)).sum()), "padj<0.05 and down")
p53 = gs[gs.Term == "p53_targets_core"]
for dname in ["D1", "D6"]:
    x = p53[p53.contrast == f"{dname}_vs_D0"].sort_values("NES", ascending=False)
    put(f"gsea.p53core.{dname}.top3", ",".join(x.cell_type.head(3)), "three cell types with the highest NES")
    put(f"gsea.p53core.{dname}.sig_pos", ",".join(sorted(x.cell_type[(x.NES > 0) & (x.fdr < 0.05)])), "cell types with significant positive enrichment")
sus = p53[(p53.NES > 0) & (p53.fdr < 0.05)].groupby("cell_type").contrast.nunique()
put("gsea.p53core.sig_all_four_days", ",".join(sorted(sus.index[sus == 4])), "cell types significant at D1, D2, D4 and D6")
e2f = gs[gs.Term == "HALLMARK_E2F_TARGETS"]
put("gsea.E2F.neg_sig_celltypes", ",".join(sorted(set(e2f.cell_type[(e2f.NES < 0) & (e2f.fdr < 0.05)]))), "cell types with any significant negative E2F enrichment")
for term, key in [("SenMayo", "SenMayo"), ("SenSig", "SenSig"), ("SenePy", "SenePy"), ("hUSI", "hUSI"), ("Fridman", "Fridman"),
                  ("AllSenShared", "AllSenShared"), ("SenCat_ML_all", "SenCat")]:
    x = gs[(gs.Term == term) & (gs.contrast != "D1_vs_D0")]
    put(f"gsea.{key}.after_D1.pos_sig", int(((x.NES > 0) & (x.fdr < 0.05)).sum()), "significant positive at D2, D4 or D6")
    put(f"gsea.{key}.after_D1.neg_sig", int(((x.NES < 0) & (x.fdr < 0.05)).sum()), "significant negative at D2, D4 or D6")
    x1 = gs[(gs.Term == term) & (gs.contrast == "D1_vs_D0")]
    put(f"gsea.{key}.D1.pos_sig", int(((x1.NES > 0) & (x1.fdr < 0.05)).sum()), "significant positive at D1")
for sgn in ["AllSenShared", "SenePy", "hUSI", "Fridman"]:
    v = cs.groupby(["sample", "day"])[f"adj_{sgn}"].mean().reset_index()
    lr = stats.linregress(v.day.astype(float), v[f"adj_{sgn}"])
    put(f"sen.{sgn}.slope_sign", int(np.sign(lr.slope)), "sign of the slope of library mean corrected score ~ day")
    put(f"sen.{sgn}.trend_p", lr.pvalue, "p value")
big = cs.groupby(["cell_type", "sample", "day"]).agg(frac=("sen_like", "mean"), n=("sen_like", "size")).reset_index()
big = big[big.n >= 30]
inc = 0
for ct, g in big.groupby("cell_type"):
    if g.day.nunique() >= 4:
        lr = stats.linregress(g.day.astype(float), g.frac)
        inc += int(lr.slope > 0 and lr.pvalue < 0.05)
put("sen.n_celltypes_sig_increase", inc, "cell types whose library-level called fraction increases with day (slope>0, p<0.05, uncorrected)")

gc = {(g, dname): float((gene(g)[gene(g).contrast == f"{dname}_vs_D0"].log2FoldChange > 0).mean())
      for g in ["Fkbp5", "Tsc22d3", "Zbtb16", "Per1"] for dname in ["D1", "D2", "D4", "D6"]}
put("deg.gc4.min_frac_up_D1_D4_D6", min(v for (g, dname), v in gc.items() if dname != "D2"), "smallest fraction of cell types with positive log2FC, 4 genes x D1/D4/D6")
put("deg.gc4.max_frac_up_D2", max(v for (g, dname), v in gc.items() if dname == "D2"), "largest such fraction at D2")
put("deg.gc4.nearly_all_up_D1_D4_D6", min(v for (g, dname), v in gc.items() if dname != "D2") >= 0.9, "all four genes positive in >= 90% of cell types at D1, D4, D6")
put("deg.gc4.majority_down_D2", max(v for (g, dname), v in gc.items() if dname == "D2") < 0.5, "all four genes negative in most cell types at D2")
for g in ["Rtkn2", "Cfap299"]:
    x = gene(g)
    x = x[(x.contrast == "D1_vs_D0") & x.cell_type.isin(["gCap EC", "aCap EC", "Arterial EC", "Venous EC", "Lymphatic EC"])]
    put(f"deg.{g}.D1.EC.any_sig_down", bool(((x.padj < 0.05) & (x.log2FoldChange <= -0.585)).any()), "significantly down in at least one endothelial type at D1")
for g in ["Knl1", "Diaph3"]:
    x = gene(g)
    x = x[x.cell_type == "Alveolar macrophage"]
    put(f"deg.{g}.AM.any_sig_down", bool(((x.padj < 0.05) & (x.log2FoldChange < 0)).any()), "significantly down in alveolar macrophages in at least one contrast")
for g in ["Igfbp3", "Igfbp7"]:
    x = gene(g)
    put(f"deg.{g}.any_sig_down", bool(((x.padj < 0.05) & (x.log2FoldChange < 0)).any()), "significantly down somewhere")

# ------------------------------------------------------------------ additions for the revised deck (2026-11-18)
flags = ["f_min_genes", "f_high_depth", "f_low_complexity", "f_high_mt", "f_high_ribo"]
put("qc.n_pass_filters", int((~m[flags].any(axis=1)).sum()), "barcodes with none of the five filter flags (before doublet removal)")
med14 = med.drop("D1_r3")
put("qc.median_umi_min_analysed", med14.min(), "min library median UMI without D1_r3")
put("qc.depth_fold_analysed", med14.max() / med14.min(), "max / min library median UMI without D1_r3")
put("ann.n_annotated_D2", int((cs.day_label == "D2").sum()), "annotated nuclei of day 2")
for ct, key in [("T/NK cell", "TNK"), ("B cell", "B"), ("gCap EC", "gCap"), ("Hhip+ myofibroblast", "Hhip")]:
    put(f"comp.{key}.trend_p", pv[ct], "linear regression of logit proportion on day")
put("comp.gCap.pct_D0", 100 * prop["gCap EC"][day == 0].mean(), "mean of library percentages at D0")
put("comp.gCap.pct_D6", 100 * prop["gCap EC"][day == 6].mean(), "mean of library percentages at D6")
put("comp.five_trends_p_lt_0.05", all(pv[c] < 0.05 for c in ["AT1", "Club", "Pericyte", "Smooth muscle", "Hhip+ myofibroblast"]),
    "AT1, Club, pericyte, smooth muscle, Hhip+ myofibroblast all trend p < 0.05")

tested = deg[deg.padj.notna()]
bg = np.array([(g in marker_of.index) and (c not in marker_of[g]) for g, c in zip(tested.gene, tested.cell_type)])
put("deg.ambient.background_pct", 100 * bg.mean(), "same flag over all tested gene x cell type x contrast records")
for g in ["Cdkn1a", "Eda2r"]:
    for dname in ["D1", "D2", "D4", "D6"]:
        x = gene(g)
        x = x[x.contrast == f"{dname}_vs_D0"]
        put(f"deg.{g}.{dname}.n_sig_up", int(((x.padj < 0.05) & (x.log2FoldChange > 0)).sum()), "padj<0.05 and positive log2FC")
        if g == "Cdkn1a":
            put(f"deg.Cdkn1a.{dname}.median", x.log2FoldChange.median(), "median log2FC")
x = gene("Gdf15")
x = x[x.cell_type == "aCap EC"].set_index("contrast").log2FoldChange
put("deg.Gdf15.aCap.D1", x["D1_vs_D0"], "log2FC in aCap EC at D1")
put("deg.Gdf15.aCap.D6", x["D6_vs_D0"], "log2FC in aCap EC at D6")
for g, dname in [("Tsc22d3", "D6"), ("Fkbp5", "D2")]:
    x = gene(g)
    x = x[x.contrast == f"{dname}_vs_D0"]
    put(f"deg.{g}.{dname}.n_up", int((x.log2FoldChange > 0).sum()), "cell types with positive log2FC")
    put(f"deg.{g}.{dname}.n_tested", len(x), "cell types tested")
put("deg.gc4.nearly_all_up_D1_D4", min(v for (g, dname), v in gc.items() if dname in ("D1", "D4")) >= 0.9, "all four genes positive in >= 90% of cell types at D1 and D4")
x = gene("Igfbp3")
for dname in ["D1", "D2", "D4", "D6"]:
    y = x[x.contrast == f"{dname}_vs_D0"]
    put(f"deg.Igfbp3.{dname}.n_sig_down", int(((y.padj < 0.05) & (y.log2FoldChange < 0)).sum()), "padj<0.05 and negative")
    put(f"deg.Igfbp3.{dname}.majority_negative", bool((y.log2FoldChange < 0).mean() > 0.5), "more than half of tested cell types negative")
    y7 = gene("Igfbp7")
    y7 = y7[y7.contrast == f"{dname}_vs_D0"]
    put(f"deg.Igfbp7.{dname}.majority_negative", bool((y7.log2FoldChange < 0).mean() > 0.5), "more than half of tested cell types negative")
ifn = deg[deg.gene.isin(["Isg15", "Ifit1", "Ifit3"]) & (deg.cell_type == "Mesothelial")]
put("deg.IFN3.Mesothelial.min_lfc", ifn.log2FoldChange.min(), "smallest log2FC of the three genes over four contrasts")
put("deg.IFN3.Mesothelial.max_lfc", ifn.log2FoldChange.max(), "largest")
put("deg.IFN3.Mesothelial.n_sig", int((ifn.padj < 0.05).sum()), "padj<0.05")
for g in ["Mki67", "Top2a"]:
    put(f"deg.{g}.cell_types_tested", ",".join(sorted(set(gene(g).cell_type))), "cell types in which the gene was tested")
for g in ["Knl1", "Mki67"]:
    x = gene(g)
    x = x[(x.cell_type == "Alveolar macrophage") & (x.contrast == "D2_vs_D0")]
    put(f"deg.{g}.AM.D2.sig_down", bool(((x.padj < 0.05) & (x.log2FoldChange < 0)).all() and len(x) == 1), "significantly down in alveolar macrophages at D2")

shared = {}
for g in ["Cdkn1a", "Ccng1", "Trp53inp1", "Bcl2l1", "Fkbp5", "Hif3a", "Cry1", "Cebpd", "Xdh", "Gsta3", "Txnrd1"]:
    x = nonamb[(nonamb.gene == g) & (nonamb.log2FoldChange > 0)]
    shared[g] = int(x.groupby("contrast").cell_type.nunique().max()) if len(x) else 0
put("deg.shared_up.all_11_in_ge3_cell_types", min(shared.values()) >= 3, "each of the 11 listed genes is a non-flagged significant increase in >= 3 cell types in some contrast")
put("gsea.n_gene_sets", gs.Term.nunique(), "distinct gene sets tested")
for term, key in [("HALLMARK_P53_PATHWAY", "HMp53"), ("HALLMARK_INTERFERON_ALPHA_RESPONSE", "IFNa"), ("SenePy", "SenePy")]:
    put(f"gsea.{key}.D1.n", int(((gs.Term == term) & (gs.contrast == "D1_vs_D0")).sum()), "tests at D1")
x = gs[gs.Term.isin(["HALLMARK_P53_PATHWAY", "HALLMARK_INTERFERON_ALPHA_RESPONSE"]) & (gs.contrast != "D1_vs_D0")]
put("gsea.HMp53_IFNa.after_D1.max_pos_sig", int(x[(x.NES > 0) & (x.fdr < 0.05)].groupby(["Term", "contrast"]).size().max()), "largest number of significant-positive cell types per set and day after D1")
put("gsea.E2F.n", int((gs.Term == "HALLMARK_E2F_TARGETS").sum()), "tests")
put("gsea.E2F.neg_sig", int(((e2f.NES < 0) & (e2f.fdr < 0.05)).sum()), "significant negative")
put("gsea.SenMayo.pos_sig_all_at_D1", bool(gs[(gs.Term == "SenMayo") & (gs.NES > 0) & (gs.fdr < 0.05)].contrast.eq("D1_vs_D0").all()), "every significant positive SenMayo test is at D1")

# single-nucleus scores: sensitivity analyses, recomputed from the per-nucleus table
win = int(pd.read_csv(R / "senescence" / "aucell_window.tsv", sep="\t").window_genes.iloc[0])
put("sen.aucell_window", win, "AUCell window (genes) written by the pipeline")
put("sen.pct_below_window", 100 * (cs.n_genes_by_counts < win).mean(), "percent of annotated nuclei with fewer detected genes than the window")
a, b1 = lib.frac[lib.day_label == "D0"], lib.frac[lib.day_label == "D1"]
put("sen.sen_like_p_D1", stats.ttest_ind(b1, a, equal_var=False).pvalue, "Welch t on library fractions, D1 vs D0")
# leave-one-D0-library-out: threshold = 99th percentile of the other D0 libraries, per cell type (global if < 200 reference nuclei)
d0 = cs[cs.day_label == "D0"]
for held in sorted(d0["sample"].unique()):
    ref = d0[d0["sample"] != held]
    g_thr = ref.adj_SenCat_ML_all.quantile(0.99)
    thr = ref.groupby("cell_type").adj_SenCat_ML_all.agg(lambda v: v.quantile(0.99) if len(v) >= 200 else g_thr)
    h = d0[d0["sample"] == held]
    t = h.cell_type.map(thr).astype(float).fillna(g_thr)
    put(f"sen.loo.{held}", 100 * (h.adj_SenCat_ML_all > t).mean(), "percent of the held-out D0 library above the threshold of the other D0 libraries")
sig7 = ["SenCat_ML_all", "AllSenShared", "SenMayo", "SenePy", "SenSig", "hUSI", "Fridman"]
lm = cs.groupby(["sample", "day"])[[f"adj_{k}" for k in sig7]].mean().reset_index()
p7 = np.array([stats.linregress(lm.day.astype(float), lm[f"adj_{k}"]).pvalue for k in sig7])
put("sen.senmayo.trend_fdr7", stats.false_discovery_control(p7)[sig7.index("SenMayo")], "BH over the seven senescence signatures")
ll = cs.groupby(["sample", "day_label"])[["adjlib_p53_targets_core", "adjlib_SenCat_ML_all"]].mean().reset_index()
for col, key in [("adjlib_p53_targets_core", "p53"), ("adjlib_SenCat_ML_all", "SenCat")]:
    a = ll[col][ll.day_label == "D0"]
    for dname in ["D1", "D6"]:
        put(f"sen.withinlib.{key}.p_{dname}", stats.ttest_ind(ll[col][ll.day_label == dname], a, equal_var=False).pvalue, "Welch t on library means of the within-library depth-corrected score")
    put(f"sen.withinlib.{key}.up_D1_D6", bool((ll[col][ll.day_label == "D1"].mean() > a.mean()) and (ll[col][ll.day_label == "D6"].mean() > a.mean())), "library mean above D0 at D1 and D6")
for dl in ["D0", "D1", "D6"]:
    put(f"thin.pct_called.{dl}", 100 * ta.thin_frac_called[ta.day_label == dl].mean(), "mean over libraries of the fraction called after thinning")
a = ta.thin_HALLMARK_P53_PATHWAY[ta.day_label == "D0"]
put("thin.HMp53.p_D1", stats.ttest_ind(ta.thin_HALLMARK_P53_PATHWAY[ta.day_label == "D1"], a, equal_var=False).pvalue, "Welch t, libraries")
put("thin.HMp53.p_D6", stats.ttest_ind(ta.thin_HALLMARK_P53_PATHWAY[ta.day_label == "D6"], a, equal_var=False).pvalue, "Welch t, libraries")
put("thin.HMp53.up_D1", bool(ta.thin_HALLMARK_P53_PATHWAY[ta.day_label == "D1"].mean() > a.mean()), "D1 mean above D0")
kept = 100 * ta.set_index("sample").n / cs.groupby("sample").size()
for s in ["D0_r1", "D0_r2", "D4_r2"]:
    put(f"thin.pct_kept.{s}", kept[s], "percent of the library's annotated nuclei with >= 500 UMI")
put("thin.n_libraries_below_90pct_kept", int((kept < 90).sum()), "libraries with fewer than 90% of nuclei kept")

un = rc[rc.scoring.str.startswith("unrefined")]
for key, x in {"sencat0": un[un.run == "SenCat ML all (ref = D0)"], "random0": un[un.run.str.startswith("random")]}.items():
    for dl, g in x.groupby("day_label"):
        put(f"refine.{key}.{dl}", g.pct_called.mean(), "unrefined list: mean over libraries (and runs) of percent called")
ho = rc[(rc.scoring == "refined on training libraries") & rc.held_out_library]
for key, x in {"heldout_sencat": ho[ho.run == "SenCat ML all (ref = D0)"], "heldout_random": ho[ho.run.str.startswith("random")]}.items():
    for dl, g in x.groupby("day_label"):
        put(f"refine.{key}.{dl}", g.pct_called.mean(), "held-out library: mean (over runs) of percent called")
put("refine.heldout.n_libraries", ho["sample"].nunique(), "held-out libraries (one per day)")

# cited marker genes: recomputed from the complete one-vs-rest table, not from the evidence table
allm = pd.read_csv(R / "annotation" / "celltype_markers_all.tsv.gz", sep="\t")
evt = pd.read_csv(R / "annotation" / "celltype_marker_evidence.tsv", sep="\t")
j = evt.merge(allm, left_on=["cell_type", "gene"], right_on=["group", "names"], how="left")
put("ann.marker_evidence.n_cited", len(evt), "cited canonical markers")
put("ann.marker_evidence.n_supported", int(((j.logfoldchanges > 1) & (j.pvals_adj < 0.01)).sum()), "log2FC > 1 and adjusted p < 0.01 in the complete marker table")

# ------------------------------------------------------------------ original authors' R workflow (steps 90-95)
# recomputed from the per-nucleus CSV that the authors' script writes, not from results/r_check/summary.json
RK = R / "r_check"
DAYMAP = {"Day_0": "D0", "Day_1": "D1", "Day_2": "D2", "Day_4": "D4", "Day_6": "D6"}


def r_lib(run, extra=None):
    use = {"sample", "condition", "sen_final"} | ({extra} if extra else set())
    d = pd.read_csv(RK / "runs" / run / "cell_metadata_with_senescence_calls.csv", usecols=lambda c: c in use)
    d["called"] = d.sen_final == "Senescent"
    g = d.groupby(["sample", "condition"] + ([extra] if extra else [])).called.mean().mul(100).rename("pct").reset_index()
    g["day"] = g.condition.map(DAYMAP)
    return g


x = r_lib("sencat_refD0")
for dl, g in x.groupby("day"):
    put(f"rcheck.sencat.{dl}", g.pct.mean(), "authors' R script, SenCat list, reference D0: mean over libraries of percent 'Senescent'")
rnd_runs = sorted(p.name for p in (RK / "runs").glob("random*_refD0") if (p / "cell_metadata_with_senescence_calls.csv").exists())
put("rcheck.n_random_runs", len(rnd_runs), "random gene lists run through the authors' R script")
x = pd.concat([r_lib(r) for r in rnd_runs])
for dl, g in x.groupby("day"):
    put(f"rcheck.random.{dl}", g.pct.mean(), "authors' R script, random lists: mean over libraries and lists")
x = r_lib("sencat_refD6_mirror")
for dl in ["D0", "D1"]:
    put(f"rcheck.mirror.{dl}", x.pct[x.day == dl].mean(), "authors' R script, reference D6")
po = []
for k in (1, 2, 3):
    x = r_lib(f"sencat_perm{k}", extra=f"cond_perm{k}")
    po.append(x.pct[x[f"cond_perm{k}"] == "Other"].mean())
put("rcheck.perm.n", len(po), "permuted-reference runs")
put("rcheck.perm.other_min", min(po), "smallest (over permutations) mean percent called among non-reference libraries")
put("rcheck.perm.other_max", max(po), "largest")
if (RK / "runs" / "sencat_refD0_leiden03" / "cell_metadata_with_senescence_calls.csv").exists():
    x = r_lib("sencat_refD0_leiden03")
    put("rcheck.leiden03.D4", x.pct[x.day == "D4"].mean(), "authors' R script with the coarse Leiden clusters, D4")
un = pd.read_csv(RK / "unrefined_aucell_r.csv.gz")
un["day"] = un.condition.map(DAYMAP)
x = un.groupby(["orig.ident", "day"])["auc_SenCat_ML_all_sen_call_refq_cl"].mean().mul(100).reset_index()
for dl, g in x.groupby("day"):
    put(f"rcheck.unrefined_sencat.{dl}", g.iloc[:, 2].mean(), "Bioconductor AUCell + authors' GAM / threshold, published SenCat list")
rc_cols = [f"auc_random{i}_sen_call_refq_cl" for i in range(1, 6)]
x = un.groupby(["orig.ident", "day"])[rc_cols].mean().mul(100).reset_index()
for dl, g in x.groupby("day"):
    put(f"rcheck.unrefined_random.{dl}", g[rc_cols].mean().mean(), "same for the five random lists, mean over libraries and lists")
jj = un.set_index("cell_barcode")[["auc_SenCat_ML_all"]].join(cs[["auc_SenCat_ML_all"]], rsuffix="_py", how="inner")
put("rcheck.aucell_pearson", np.corrcoef(jj.iloc[:, 0], jj.iloc[:, 1])[0, 1], "per-nucleus Pearson r, Bioconductor AUCell vs scoring.py")
put("rcheck.aucell_n", len(jj), "nuclei compared")
rg = pd.read_csv(RK / "runs" / "sencat_refD0" / "senescence_signature_refined.csv").gene.tolist()
pg = genes[genes.run == "SenCat ML all (ref = D0)"].gene.tolist()
put("rcheck.refined.n_r", len(rg), "genes in the list refined by the authors' R script")
put("rcheck.refined.n_shared", len(set(rg) & set(pg)), "of which also in the list refined by the Python re-implementation")
put("rcheck.refined.top6", ",".join(rg[:6]), "first six genes of the R-refined list")
sha = dict(line.split()[::-1] for line in (RK / "authors_code" / "SHA256SUMS").read_text().splitlines())
import hashlib  # noqa: E402
zdir = P / "reference" / "zenodo" / "19203645" / "unpacked" / "SenCat_snRNAseq_code" / "snRNAseq"
put("rcheck.authors_script_unmodified", all(hashlib.sha256((zdir / f).read_bytes()).hexdigest() == h for f, h in sha.items()),
    "sha256 of the executed copies of 00_helpers.R / 02_senescence_classification.R / config equals the files unpacked from Zenodo")

out = pd.DataFrame(rows)
assert out.claim_id.is_unique
out.to_csv(OUT / "recomputed.tsv", sep="\t", index=False)
print(out.to_string(max_rows=400))
