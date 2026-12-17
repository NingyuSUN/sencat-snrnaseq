#!/usr/bin/env python3
"""Check the statements printed on the slides with BioAI Evidence Validator (bioai-evidence-validator 0.8.0).

Every statement becomes one record under the custom profile `slide-claim.yaml`: "slide N states <claim>",
supported by `table_row` evidence items that name one row of a pinned table (SHA-256 in the snapshot
store) and the values the slide prints. The validator's TableGrounder confirms each row and value
(a printed number matches when the table value rounds to it at the printed precision); SourceBytesGrounder
re-hashes the tables. Two kinds of table are cited:
  * primary result tables written by the pipeline (one row = one library / cell type / signature), and
  * validation/tables/recomputed.tsv, aggregates recomputed independently by v1_recompute_slide_numbers.py.
The claimed values below correspond to the quantitative statements reported in the lung summary deck.

Output: validation/slide_claims_report.json, validation/slide_claims_summary.tsv
"""
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

from bioevidence_validator import build_record
from bioevidence_validator.engine import RecordValidator
from bioevidence_validator.grounding import SnapshotStore, SourceBytesGrounder
from bioevidence_validator.tables import TableGrounder

V = Path(__file__).resolve().parent
P = V.parent
R = P / "results"
NOW = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
SCOPE = ["NCBITaxon:10090"]
SOURCES = {
    "rec": (V / "tables" / "recomputed.tsv", "Aggregates recomputed independently from the primary result tables"),
    "qc": (R / "qc" / "sample_qc_summary.tsv", "Per-library QC summary (10_qc.py)"),
    "ct": (R / "annotation" / "celltype_qc.tsv", "Nuclei per annotated cell type (30_annotate.py)"),
    "clq": (R / "annotation" / "cluster_qc_frozen.tsv", "Per-cluster QC of the frozen clustering (30_annotate.py)"),
    "comp": (R / "annotation" / "composition_stats.tsv", "Composition statistics (30_annotate.py)"),
    "thin": (R / "senescence" / "thinned_stats.tsv", "Depth-matched (500 UMI) score statistics (50_senescence_scores.py)"),
    "cov": (R / "senescence" / "signature_coverage.tsv", "Signature coverage (50_senescence_scores.py)"),
    "loo": (R / "senescence" / "d0_leave_one_out.tsv", "Leave-one-D0-library-out calibration (50_senescence_scores.py)"),
}


def row(src, key, **claims):
    return [(src, key, "; ".join(f"{k}={v}" for k, v in claims.items()))]


def R_(d):   # dict with dotted keys -> one evidence item per claimed value of the recomputed table
    return [("rec", f"claim_id={k}", f"value={v}") for k, v in d.items()]


P53_ALL = "AT1,Alveolar macrophage,aCap EC,gCap EC"
CLAIMS = [
    # ---------------- slide 2 (summary)
    (2, "15 libraries, 145,410 nuclei -> 98,852 nuclei, 21 cell types; median UMI 264-2,003 (7.6-fold; 4.9-fold among the 14 analysed libraries)",
     R_({"qc.n_libraries": 15, "qc.n_barcodes": 145410, "ann.n_annotated": 98852, "ann.n_cell_types": 21, "qc.depth_fold": 7.6,
         "qc.median_umi_min": 264, "qc.median_umi_max": 2003, "qc.depth_fold_analysed": 4.9})),
    (2, "Cdkn1a positive in 18/18 testable cell types at D1, 6 significant; p53-target GSEA significantly positive in 35/60 tests; 4 cell types significant at every time point",
     R_({"deg.Cdkn1a.D1.n_up": 18, "deg.Cdkn1a.D1.n_tested": 18, "deg.Cdkn1a.D1.n_sig_up": 6, "gsea.p53core.pos_sig": 35, "gsea.p53core.n": 60,
         "gsea.p53core.sig_all_four_days": P53_ALL})),
    (2, "SenCat ML all GSEA significantly positive 0/76; positive nuclei D0 1.0% -> D1 1.9% -> D6 0.9%; a D0 library left out of the threshold is itself called at 0.4-1.9%; "
        "SenePy positive at D1 in 13/20, predominantly negative afterwards",
     R_({"gsea.SenCat.pos_sig": 0, "gsea.SenCat.n": 76, "sen.pct_sen_like.D0": "1.0", "sen.pct_sen_like.D1": 1.9, "sen.pct_sen_like.D6": 0.9,
         "sen.loo.D0_r1": 0.4, "sen.loo.D0_r3": 1.9, "gsea.SenePy.D1.pos_sig": 13, "gsea.SenePy.D1.n": 20,
         "gsea.SenePy.after_D1.pos_sig": 1, "gsea.SenePy.after_D1.neg_sig": 29})),
    (2, "authors' R code run as is: SenCat list D0 1.1% -> D4 7.4%; random genes 1.1% -> 8.1%",
     R_({"rcheck.sencat.D0": 1.1, "rcheck.sencat.D4": 7.4, "rcheck.random.D0": 1.1, "rcheck.random.D4": 8.1, "rcheck.authors_script_unmodified": "True"})),
    # ---------------- slide 5
    (5, "145,410 barcodes in 15 libraries, 3,568-19,892 per library",
     R_({"qc.n_barcodes": 145410, "qc.n_libraries": 15, "qc.n_per_library_min": 3568, "qc.n_per_library_max": 19892})),
    (5, "median UMI 264-2,003; two of three D0 libraries (411, 496) and all three D4 libraries (521-740) are shallow; 411-2,003 (4.9-fold) without D1_r3",
     R_({"qc.median_umi_min": 264, "qc.median_umi_max": 2003, "qc.D4_all_below_D0_r3": "True", "qc.median_umi_min_analysed": 411,
         "qc.depth_fold_analysed": 4.9})
     + row("qc", "sample=D0_r1", median_umi_raw=411) + row("qc", "sample=D0_r2", median_umi_raw=496)
     + row("qc", "sample=D4_r2", median_umi_raw=521) + row("qc", "sample=D4_r3", median_umi_raw=740)),
    (5, "D1_r3: median UMI 264, 6,032/16,855 nuclei (36%) below 200 genes",
     row("qc", "sample=D1_r3", median_umi_raw=264, n_lt200_genes=6032, n_cellranger=16855) + R_({"qc.D1_r3.pct_lt200": 36})),
    (5, "median mitochondrial fraction close to 0%; sequencing run SE9192 for D0-D1 and SE9193 for D2-D6",
     R_({"qc.median_pct_mt_max": 0.1, "qc.seq_runs_D0_D1": "SE9192", "qc.seq_runs_D2_D6": "SE9193"})),
    # ---------------- slide 6
    (6, "filter counts: <200 genes 6,032; high depth 378; low complexity 600; mt 3,495; ribo 590; doublets 7,159",
     R_({"qc.n_lt200": 6032, "qc.n_high_depth": 378, "qc.n_low_complexity": 600, "qc.n_high_mt": 3495, "qc.n_high_ribo": 590, "qc.n_doublet": 7159})),
    (6, "145,410 -> pass filters 134,903 -> doublets removed 127,744 -> without D1_r3 117,938 -> without low-quality clusters 98,852",
     R_({"qc.n_barcodes": 145410, "qc.n_pass_filters": 134903, "qc.n_after_qc": 127744, "qc.n_after_sample_exclusion": 117938, "ann.n_annotated": 98852})),
    # ---------------- slide 7 / 8
    (7, "Leiden resolution 1.0 gives 27 clusters", R_({"ann.n_clusters": 27})),
    (8, "98,852 nuclei, 21 cell types (5 epithelial, 5 endothelial, 7 mesenchymal, 4 immune), from 27 clusters",
     R_({"ann.n_annotated": 98852, "ann.n_cell_types": 21, "ann.n_types.Epithelial": 5, "ann.n_types.Endothelial": 5,
         "ann.n_types.Mesenchymal": 7, "ann.n_types.Immune": 4, "ann.n_clusters": 27})),
    (8, "three clusters dropped: 19,086 nuclei, 16%", R_({"ann.n_dropped_clusters": 3, "ann.n_dropped": 19086, "ann.pct_dropped": 16})),
    (8, "low-information 14,845 nuclei (median UMI 533); ambient-high 2,922; multiplet 1,319 (median UMI 3,957, about 4x other clusters)",
     R_({"ann.dropped.low_information.n": 14845, "ann.dropped.low_information.median_umi": 533, "ann.dropped.ambient_high.n": 2922,
         "ann.dropped.multiplet.n": 1319, "ann.dropped.multiplet.median_umi": 3957, "ann.multiplet_umi_fold": 4})
     + row("clq", "leiden_1.0=15", n=14845, median_umi=533) + row("clq", "leiden_1.0=11", n=2922) + row("clq", "leiden_1.0=6", n=1319, median_umi=3957)),
    (8, "dropped fraction is higher in shallow libraries (D0_r2 25% vs D6_r1 7%)", R_({"ann.dropped_pct.D0_r2": 25, "ann.dropped_pct.D6_r1": 7})),
    # ---------------- slide 10
    (10, "T/NK 4.0% -> 1.1% (trend p = 0.079), B 3.6% -> 0.9% (p = 0.25) (D0 -> D6)",
     R_({"comp.TNK.pct_D0": "4.0", "comp.TNK.pct_D6": 1.1, "comp.TNK.trend_p": 0.079, "comp.B.pct_D0": 3.6, "comp.B.pct_D6": 0.9, "comp.B.trend_p": 0.25})
     + row("comp", "cell_type=T/NK cell", mean_pct_D0="4.0", mean_pct_D6=1.1) + row("comp", "cell_type=B cell", mean_pct_D0=3.6, mean_pct_D6=0.9)),
    (10, "AT1, Club, pericyte, smooth muscle and Hhip+ myofibroblast have trend p < 0.05; gCap EC 14.7% -> 6.0% (p = 0.16); no cell type has FDR < 0.05",
     R_({"comp.five_trends_p_lt_0.05": "True", "comp.gCap.pct_D0": 14.7, "comp.gCap.pct_D6": "6.0", "comp.gCap.trend_p": 0.16, "comp.n_fdr_lt_0.05": 0})),
    # ---------------- slide 11
    (11, "20 cell types, 76 contrasts", R_({"deg.n_cell_types": 20, "deg.n_contrasts": 76})),
    (11, "DEGs: D1 3,436, D4 1,190, D6 1,220, D2 275", R_({"deg.total.D1": 3436, "deg.total.D4": 1190, "deg.total.D6": 1220, "deg.total.D2": 275})),
    (11, "largest D1 responses: gCap EC 848, aCap EC 478, AT2 471, AT1 423",
     R_({"deg.D1.gCap": 848, "deg.D1.aCap": 478, "deg.D1.AT2": 471, "deg.D1.AT1": 423, "deg.D1.rank4": "gCap EC,aCap EC,AT2,AT1"})),
    (11, "D2 has the fewest annotated nuclei (11,759); median Cdkn1a log2FC 1.95 (D1) -> 0.26 (D2) -> 1.48 (D4)",
     R_({"ann.n_annotated_D2": 11759, "deg.Cdkn1a.D1.median": 1.95, "deg.Cdkn1a.D2.median": 0.26, "deg.Cdkn1a.D4.median": 1.48})),
    (11, "2,698 of 6,121 significant DEGs (44%) are top-100 markers of another cell type (15% among all tested genes); 62% among D1 down-regulated",
     R_({"deg.total.all": 6121, "deg.ambient.n": 2698, "deg.ambient.pct": 44, "deg.ambient.background_pct": 15, "deg.ambient.pct_D1_down": 62})),
    (11, "S100a8 / S100a9 significantly up at D1 in 10/18 and 12/20 cell types",
     R_({"deg.S100a8.D1.n_sig_up": 10, "deg.S100a8.D1.n_tested": 18, "deg.S100a9.D1.n_sig_up": 12, "deg.S100a9.D1.n_tested": 20})),
    (11, "Rtkn2 and Cfap299 fall in endothelial cells at D1 (at least one endothelial type each)",
     R_({"deg.Rtkn2.D1.EC.any_sig_down": "True", "deg.Cfap299.D1.EC.any_sig_down": "True"})),
    (11, "shared increases outside the marker overlap include Cdkn1a, Ccng1, Trp53inp1, Bcl2l1, Fkbp5, Hif3a, Cry1, Cebpd, Xdh, Gsta3, Txnrd1 "
         "(each significant in >= 3 cell types in some contrast)", R_({"deg.shared_up.all_11_in_ge3_cell_types": "True"})),
    # ---------------- slide 12
    (12, "Cdkn1a: log2FC > 0 in 18/18 testable cell types at D1 (6 with padj < 0.05; median 1.95; maximum 3.53 in Lymphatic EC); 18/18 positive at D6, 1 significant (median 0.69)",
     R_({"deg.Cdkn1a.D1.n_up": 18, "deg.Cdkn1a.D1.n_tested": 18, "deg.Cdkn1a.D1.n_sig_up": 6, "deg.Cdkn1a.D1.median_lfc": 1.95, "deg.Cdkn1a.max_lfc": 3.53,
         "deg.Cdkn1a.max_where": "Lymphatic EC|D1_vs_D0", "deg.Cdkn1a.D6.n_up": 18, "deg.Cdkn1a.D6.n_tested": 18, "deg.Cdkn1a.D6.n_sig_up": 1,
         "deg.Cdkn1a.D6.median_lfc": 0.69})),
    (12, "Eda2r positive in 12/12 (D1), 12/12 (D2), 11/12 (D4), 11/12 (D6) cell types; significant in 3 / 3 / 1 / 1; median log2FC 3.19 -> 1.86",
     R_({"deg.Eda2r.D1.n_up": 12, "deg.Eda2r.D1.n_tested": 12, "deg.Eda2r.D2.n_up": 12, "deg.Eda2r.D2.n_tested": 12, "deg.Eda2r.D4.n_up": 11,
         "deg.Eda2r.D4.n_tested": 12, "deg.Eda2r.D6.n_up": 11, "deg.Eda2r.D6.n_tested": 12, "deg.Eda2r.D1.n_sig_up": 3, "deg.Eda2r.D2.n_sig_up": 3,
         "deg.Eda2r.D4.n_sig_up": 1, "deg.Eda2r.D6.n_sig_up": 1, "deg.Eda2r.D1.median_lfc": 3.19, "deg.Eda2r.D6.median_lfc": 1.86})),
    (12, "Gdf15 in aCap EC: log2FC 5.83 at D1 (3.94 at D6)", R_({"deg.Gdf15.aCap.D1": 5.83, "deg.Gdf15.aCap.D6": 3.94, "deg.Gdf15.max_where": "aCap EC"})),
    (12, "Fkbp5 significant in 17/20 cell types at D4; Tsc22d3 positive in 14/19 at D6; Fkbp5 positive in 4/17 at D2",
     R_({"deg.Fkbp5.D4.n_sig_up": 17, "deg.Fkbp5.D4.n_tested": 20, "deg.Tsc22d3.D6.n_up": 14, "deg.Tsc22d3.D6.n_tested": 19,
         "deg.Fkbp5.D2.n_up": 4, "deg.Fkbp5.D2.n_tested": 17})),
    (12, "Fkbp5 / Zbtb16 / Tsc22d3 / Per1 positive in nearly all cell types at D1 and D4, mostly negative at D2",
     R_({"deg.gc4.nearly_all_up_D1_D4": "True", "deg.gc4.majority_down_D2": "True"})),
    # ---------------- slide 13
    (13, "58 gene sets; p53 targets: 35 of 60 tests significantly positive, none negative; still 5/15 cell types at D6",
     R_({"gsea.n_gene_sets": 58, "gsea.p53core.n": 60, "gsea.p53core.pos_sig": 35, "gsea.p53core.neg_sig": 0, "gsea.p53core.D6.pos_sig": 5, "gsea.p53core.D6.n": 15})),
    (13, "Hallmark p53 and IFN-alpha only at D1 (11/20 and 11/20; 0-1 afterwards); TNFa/NF-kB 6 at D1 and 5 at D4",
     R_({"gsea.HMp53.D1.pos_sig": 11, "gsea.HMp53.D1.n": 20, "gsea.IFNa.D1.pos_sig": 11, "gsea.IFNa.D1.n": 20, "gsea.HMp53_IFNa.after_D1.max_pos_sig": 1,
         "gsea.TNFa.D1.pos_sig": 6, "gsea.TNFa.D4.pos_sig": 5})),
    (13, "E2F targets significantly negative in only 4/76 tests (alveolar macrophages at all time points)",
     R_({"gsea.E2F.neg_sig": 4, "gsea.E2F.n": 76, "gsea.E2F.neg_sig_celltypes": "Alveolar macrophage", "gsea.E2F.AM.n_neg_sig": 4})),
    (13, "SenCat ML all significantly positive in 0/76; SenePy positive in 13/20 at D1, afterwards 1 positive / 29 negative; SenMayo 3 positive (all at D1) / 22 negative; "
         "EMT significantly negative in 53/76",
     R_({"gsea.SenCat.pos_sig": 0, "gsea.SenCat.n": 76, "gsea.SenePy.D1.pos_sig": 13, "gsea.SenePy.D1.n": 20, "gsea.SenePy.after_D1.pos_sig": 1,
         "gsea.SenePy.after_D1.neg_sig": 29, "gsea.SenMayo.pos_sig": 3, "gsea.SenMayo.pos_sig_all_at_D1": "True", "gsea.SenMayo.neg_sig": 22,
         "gsea.EMT.neg_sig": 53, "gsea.EMT.n": 76})),
    # ---------------- slide 14
    (14, "AUCell-type score vs depth rho = 0.65 (0.05-0.87 within cell types); after correction rho = -0.01; SenCat list has 2,454 mouse genes in the matrix; "
         "75% of nuclei detect fewer genes than the AUCell window (1,117 genes)",
     R_({"sen.rho_raw": 0.65, "sen.rho_raw_within_min": 0.05, "sen.rho_raw_within_max": 0.87, "sen.rho_adj": -0.01, "sen.pct_below_window": 75,
         "sen.aucell_window": 1117, "rcheck.aucell_pearson": 0.98, "rcheck.aucell_n": 98852})
     + row("cov", "signature=SenCat_ML_all", n_in_matrix=2454)),
    (14, "nuclei above the D0 99th percentile: D0 1.0 / D1 1.9 / D2 0.7 / D4 0.9 / D6 0.9% (trend p = 0.44, D1 vs D0 p = 0.35)",
     R_({"sen.pct_sen_like.D0": "1.0", "sen.pct_sen_like.D1": 1.9, "sen.pct_sen_like.D2": 0.7, "sen.pct_sen_like.D4": 0.9,
         "sen.pct_sen_like.D6": 0.9, "sen.sen_like_trend_p": 0.44, "sen.sen_like_p_D1": 0.35})),
    (14, "leaving one D0 library out of the threshold, that library is called at 0.4 / 1.1 / 1.9%",
     R_({"sen.loo.D0_r1": 0.4, "sen.loo.D0_r2": 1.1, "sen.loo.D0_r3": 1.9})
     + row("loo", "sample=D0_r1", pct_called_held_out=0.4) + row("loo", "sample=D0_r2", pct_called_held_out=1.1)
     + row("loo", "sample=D0_r3", pct_called_held_out=1.9)),
    (14, "other senescence signatures decrease towards D6 (SenMayo trend p = 0.0009, FDR over 7 signatures 0.003)",
     R_({"sen.senmayo.trend_p": 0.0009, "sen.senmayo.slope_sign": -1, "sen.senmayo.trend_fdr7": 0.003, "sen.sensig.slope_sign": -1,
         "sen.AllSenShared.slope_sign": -1, "sen.SenePy.slope_sign": -1, "sen.hUSI.slope_sign": -1, "sen.Fridman.slope_sign": -1})),
    # ---------------- slide 15
    (15, "87,475 nuclei with >= 500 UMI; only 40-60% of the shallow D0_r1, D0_r2 and D4_r2 qualify",
     R_({"thin.n": 87475, "thin.pct_kept.D0_r1": 40, "thin.pct_kept.D0_r2": 54, "thin.pct_kept.D4_r2": 60, "thin.n_libraries_below_90pct_kept": 3})),
    (15, "thinned SenCat ML all: library mean D0 0.1662 -> D6 0.1645 (p = 0.32); called nuclei D0 0.9 / D1 1.4 / D6 0.7%",
     R_({"thin.SenCat.mean_D0": 0.1662, "thin.SenCat.mean_D6": 0.1645, "thin.SenCat.p_D6": 0.32, "thin.pct_called.D0": 0.9, "thin.pct_called.D1": 1.4,
         "thin.pct_called.D6": 0.7})
     + row("thin", "metric=thin_SenCat_ML_all", mean_D0=0.1662, mean_D6=0.1645, welch_p_D6_vs_D0=0.32)),
    (15, "thinned p53 targets 1.3-fold at D1 (p = 0.007) and 1.1-fold at D6 (p = 0.023); Hallmark p53 rises only at D1 (p = 0.002; D6 p = 0.12)",
     R_({"thin.p53.fold_D1": 1.3, "thin.p53.p_D1": 0.007, "thin.p53.fold_D6": 1.1, "thin.p53.p_D6": 0.023, "thin.HMp53.p_D1": 0.002, "thin.HMp53.up_D1": "True",
         "thin.HMp53.p_D6": 0.12})
     + row("thin", "metric=thin_p53_targets_core", welch_p_D1_vs_D0=0.007, welch_p_D6_vs_D0=0.023)),
    (15, "depth curve estimated within libraries: p53 targets up at D1 and D6 (p = 0.009 and 0.009), SenCat unchanged (p = 0.90)",
     R_({"sen.withinlib.p53.up_D1_D6": "True", "sen.withinlib.p53.p_D1": 0.009, "sen.withinlib.p53.p_D6": 0.009, "sen.withinlib.SenCat.p_D6": "0.90"})),
    (15, "no cell type shows a consistent increase of SenCat-positive nuclei", R_({"sen.n_celltypes_sig_increase": 0})),
    # ---------------- slide 16 (original authors' R code, run unmodified)
    (16, "authors' script unmodified, 98,852 nuclei; SenCat list (published setting): D0 1.1% -> 4.7 / 1.8 / 7.4 / 7.4%; "
         "without refinement (AUCell + authors' GAM / threshold) 1.0 -> 1.7 / 0.7 / 0.9 / 1.0%",
     R_({"rcheck.authors_script_unmodified": "True", "ann.n_annotated": 98852, "rcheck.sencat.D0": 1.1, "rcheck.sencat.D1": 4.7, "rcheck.sencat.D2": 1.8,
         "rcheck.sencat.D4": 7.4, "rcheck.sencat.D6": 7.4, "rcheck.unrefined_sencat.D0": "1.0", "rcheck.unrefined_sencat.D1": 1.7,
         "rcheck.unrefined_sencat.D2": 0.7, "rcheck.unrefined_sencat.D4": 0.9, "rcheck.unrefined_sencat.D6": "1.0"})),
    (16, "five random gene lists through the authors' script: 1.1% -> 3.0 / 2.3 / 8.1 / 7.4%; without refinement 1.1 -> 0.7 / 1.8 / 1.9 / 1.7%",
     R_({"rcheck.n_random_runs": 5, "rcheck.random.D0": 1.1, "rcheck.random.D1": "3.0", "rcheck.random.D2": 2.3, "rcheck.random.D4": 8.1,
         "rcheck.random.D6": 7.4, "rcheck.unrefined_random.D0": 1.1, "rcheck.unrefined_random.D1": 0.7, "rcheck.unrefined_random.D2": 1.8,
         "rcheck.unrefined_random.D4": 1.9, "rcheck.unrefined_random.D6": 1.7})),
    (16, "with D6 as reference 5.6% of D0 and 11.8% of D1 are called; with three libraries of three days as reference (3 permutations) "
         "the non-reference libraries are called at 2.7-4.3% on average",
     R_({"rcheck.mirror.D0": 5.6, "rcheck.mirror.D1": 11.8, "rcheck.perm.n": 3, "rcheck.perm.other_min": 2.7, "rcheck.perm.other_max": 4.3})),
    (16, "independent Python re-implementation agrees: SenCat 1.1 -> 4.6 / 2.3 / 8.5 / 8.0%; 251 of the 400 refined genes shared; "
         "libraries used for neither refinement nor threshold (Python): SenCat 1.1 -> 3.8 / 1.7 / 13.3 / 7.4%, random 1.4 -> 3.0 / 2.4 / 11.0 / 7.6%",
     R_({"refine.sencat.D0": 1.1, "refine.sencat.D1": 4.6, "refine.sencat.D2": 2.3, "refine.sencat.D4": 8.5, "refine.sencat.D6": "8.0",
         "rcheck.refined.n_r": 400, "rcheck.refined.n_shared": 251, "refine.heldout.n_libraries": 5,
         "refine.heldout_sencat.D0": 1.1, "refine.heldout_sencat.D1": 3.8, "refine.heldout_sencat.D2": 1.7,
         "refine.heldout_sencat.D4": 13.3, "refine.heldout_sencat.D6": 7.4, "refine.heldout_random.D0": 1.4, "refine.heldout_random.D1": "3.0",
         "refine.heldout_random.D2": 2.4, "refine.heldout_random.D4": "11.0", "refine.heldout_random.D6": 7.6})),
    (16, "top of the list refined by the authors' script: Cdkn1a, Ccnd3, Errfi1, Ccng1, Trp53inp1, Bcl2l1",
     R_({"rcheck.refined.top6": "Cdkn1a,Ccnd3,Errfi1,Ccng1,Trp53inp1,Bcl2l1"})),
    # ---------------- slide 17 (qualitative)
    (17, "AT1, alveolar macrophage, aCap EC and gCap EC: p53-target GSEA significant on all four days; E2F targets down in alveolar macrophages at every time point; "
         "Mki67 and Top2a testable only in alveolar macrophages; Cdkn2a, Il6, Ccl2 not testable",
     R_({"gsea.p53core.sig_all_four_days": P53_ALL, "gsea.E2F.AM.n_neg_sig": 4, "deg.Mki67.cell_types_tested": "Alveolar macrophage",
         "deg.Top2a.cell_types_tested": "Alveolar macrophage", "deg.Cdkn2a.n_tested": 0, "deg.Il6.n_tested": 0, "deg.Ccl2.n_tested": 0})),
    # ---------------- slide 18
    (18, "cell-type labels agree for 98.9% of the nuclei kept in both clustering runs; 16% dropped; 44% of DEGs overlap markers of other cell types",
     R_({"ann.celltype_agreement_pct": 98.9, "ann.pct_dropped": 16, "deg.ambient.pct": 44})),
    (18, "Bioconductor AUCell vs the Python score: per-nucleus r = 0.98; R (AUCell + GAM) SenCat-positive nuclei D0 1.0 -> D6 1.0%; "
         "authors' script with the coarse Leiden clusters: D4 7.7%",
     R_({"rcheck.aucell_pearson": 0.98, "rcheck.unrefined_sencat.D0": "1.0", "rcheck.unrefined_sencat.D6": "1.0", "rcheck.leiden03.D4": 7.7})),
    # ---------------- slide 21 / 22 (appendix)
    (21, "all 83 cited marker genes pass log2FC > 1 and adjusted p < 0.01 in their cell type", R_({"ann.marker_evidence.n_cited": 83, "ann.marker_evidence.n_supported": 83})),
    (22, "Cdkn2a, Il6 and Ccl2 not testable in any cell type; Mki67 and Top2a testable only in alveolar macrophages",
     R_({"deg.Cdkn2a.n_tested": 0, "deg.Il6.n_tested": 0, "deg.Ccl2.n_tested": 0, "deg.Mki67.cell_types_tested": "Alveolar macrophage",
         "deg.Top2a.cell_types_tested": "Alveolar macrophage"})),
    (22, "Igfbp3 negative in most cell types (significantly down in 3 cell types at D1 and 1 at D6); Igfbp7 mostly negative from D2 on",
     R_({"deg.Igfbp3.D1.majority_negative": "True", "deg.Igfbp3.D2.majority_negative": "True", "deg.Igfbp3.D4.majority_negative": "True",
         "deg.Igfbp3.D6.majority_negative": "True", "deg.Igfbp3.D1.n_sig_down": 3, "deg.Igfbp3.D6.n_sig_down": 1, "deg.Igfbp3.D2.n_sig_down": 0,
         "deg.Igfbp3.D4.n_sig_down": 0, "deg.Igfbp7.D2.majority_negative": "True", "deg.Igfbp7.D4.majority_negative": "True",
         "deg.Igfbp7.D6.majority_negative": "True"})),
    (22, "Isg15, Ifit1, Ifit3 positive at all time points in mesothelial cells (log2FC 1.1-5.0), none significant",
     R_({"deg.Isg15.Mesothelial.n_up": 4, "deg.Ifit1.Mesothelial.n_up": 4, "deg.Ifit3.Mesothelial.n_up": 4, "deg.IFN3.Mesothelial.min_lfc": 1.1,
         "deg.IFN3.Mesothelial.max_lfc": "5.0", "deg.IFN3.Mesothelial.n_sig": 0})),
    (22, "alveolar macrophages: Diaph3 significantly down at all four time points; Knl1 and Mki67 significantly down at D2",
     R_({"deg.Diaph3.AM.n_sig_down": 4, "deg.Diaph3.AM.n_tested": 4, "deg.Knl1.AM.D2.sig_down": "True", "deg.Mki67.AM.D2.sig_down": "True"})),
]
# slide 21: nuclei per cell type, straight from the primary table
S21 = {"AT1": 12314, "AT2": 9013, "Club": 10170, "Ciliated": 7711, "Neuroendocrine/neural": 343, "gCap EC": 11955, "aCap EC": 4442,
       "Arterial EC": 881, "Venous EC": 1571, "Lymphatic EC": 902, "Alveolar fibroblast": 12693, "Adventitial fibroblast": 2706,
       "Hhip+ myofibroblast": 655, "Pericyte": 3624, "Smooth muscle": 3500, "Mesothelial": 3039, "Cardiomyocyte (PV)": 1341,
       "Alveolar macrophage": 5359, "Myeloid (mono/neut/IM)": 2286, "T/NK cell": 2357, "B cell": 1990}
CLAIMS.append((21, "nuclei per cell type (21 rows of the appendix table)", sum((row("ct", f"cell_type={k}", n=v) for k, v in S21.items()), [])))


def main():
    snap = V / "snapshots"
    snap.mkdir(exist_ok=True)
    import hashlib
    for key, (path, _) in SOURCES.items():
        h = hashlib.sha256(path.read_bytes()).hexdigest()
        shutil.copy(path, snap / f"{h}.tsv")
    store = SnapshotStore.from_directory(snap)
    validator = RecordValidator(profile=V / "slide-claim.yaml", grounders=[SourceBytesGrounder(store), TableGrounder(store, ["table_row"])])
    reports, summary = [], []
    for i, (slide, text, items) in enumerate(CLAIMS, 1):
        used = sorted({s for s, _, _ in items})
        draft = {
            "id": f"deck:claim-{i:02d}", "profile": "slide-claim", "uses": ["research_summary"],
            "statement": {"subject": {"id": f"deck:slide-{slide}", "label": f"Slide {slide}", "type": "presentation_slide"},
                          "predicate": "states",
                          "object": {"id": f"deck:claim-{i:02d}-text", "label": text, "type": "quantitative_claim"}, "scope": SCOPE},
            "sources": [{"id": s, "title": SOURCES[s][1], "type": "dataset_snapshot", "version": "2026-11-18", "retrieved_at": NOW,
                         "file": str(SOURCES[s][0])} for s in used],
            "evidence": [{"source": s, "locator": loc, "text": claim, "type": "table_row", "method": "llm_extraction", "scope": SCOPE}
                         for s, loc, claim in items],
        }
        record = build_record(draft, base_dir="/")
        rep = validator.validate(record)
        reports.append(dict(claim=i, slide=slide, text=text, report=rep))
        bad = [f for f in rep["findings"] if f["severity"] != "warning"]
        summary.append(dict(claim=i, slide=slide, status=rep["overall_status"], n_items=len(items), n_findings=len(bad),
                            findings=" || ".join(f"{f['rule_id']}: {f['message']}" for f in bad), text=text))
        print(f"[{rep['overall_status']:>15}] slide {slide:>2} #{i:02d} items={len(items):2d} {text[:90]}")
        for f in bad:
            print(f"      {f['rule_id']} {f['field_path']}: {f['message']}")
    (V / "slide_claims_report.json").write_text(json.dumps(reports, indent=1, ensure_ascii=False))
    import csv
    with open(V / "slide_claims_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]), delimiter="\t")
        w.writeheader()
        w.writerows(summary)
    from collections import Counter
    print("\nTOTAL", dict(Counter(s["status"] for s in summary)), "| evidence items:", sum(s["n_items"] for s in summary),
          "| grounders:", reports[0]["report"].get("grounding"))


if __name__ == "__main__":
    main()
