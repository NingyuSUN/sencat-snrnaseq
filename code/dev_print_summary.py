#!/usr/bin/env python3
"""Print the summary values that back the qualitative statements on the slides (manual cross-check)."""
import json

from common import RES

S = json.loads((RES / "summary.json").read_text())
D, G, SEN = S["deg"], S["gsea"], S["senescence"]
print("DEG totals:", {k: v["up"] + v["down"] for k, v in D["total_by_contrast"].items()}, D["total_by_contrast"])
print("top D1:", D["top_cell_types_D1"])
print("ambient:", D["ambient_suspect"]["all"], D["ambient_suspect"]["D1_vs_D0|down"])
for g in ["Cdkn1a", "Eda2r", "Fkbp5", "Gdf15", "Cdkn2a", "Mki67"]:
    print(g, D[g]["n_up_by_contrast"], D[g]["median_lfc_by_contrast"], D[g]["n_sig_up_by_contrast"], D[g]["max_lfc"])
for t in ["p53_targets_core", "SenCat_ML_all", "SenMayo", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_E2F_TARGETS"]:
    print(t, G[t]["n"], "pos", G[t]["n_pos_sig"], "neg", G[t]["n_neg_sig"], {k: (v["pos_sig"], v["neg_sig"], v["n"]) for k, v in G[t]["by_contrast"].items()})
print("sen-like:", SEN["pct_sen_like_by_day"], "trend p", SEN["sen_like_trend_p"], "rho", SEN["rho_raw_all"], SEN["rho_adj_all"], SEN["rho_raw_range"])
for k in ["SenCat_ML_all", "SenMayo", "SenSig", "SenePy", "hUSI", "Fridman", "AllSenShared"]:
    print(k, SEN["signature_trend"][k])
print("thinned:", SEN["n_thinned"], SEN["thinned"]["SenCat_ML_all"], SEN["thinned"]["p53_targets_core"])
print("refine:", {k: v for k, v in S["refinement_check"].items() if "refined (label" in k}, S["refinement_check"]["top_refined_sencat_genes"][:8])
print("annotation:", S["annotation"]["n_nuclei"], S["annotation"]["dropped"], S["annotation"]["dropped_median_umi"], S["annotation"]["ari_between_runs"])
print("recurrent up:", {k: [g for g, _ in v[:10]] for k, v in D["recurrent_non_ambient"].items() if k.endswith("up")})
c = S["annotation"]["composition"]
print("comp:", {k: (c[k]["pct_D0"], c[k]["pct_D6"], round(c[k]["trend_p"], 4), round(c[k]["trend_fdr"], 3)) for k in ["T/NK cell", "B cell", "AT1", "Club", "Pericyte", "Smooth muscle"]})
