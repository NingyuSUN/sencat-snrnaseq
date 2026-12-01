#!/usr/bin/env python3
"""Collect the gene signatures used downstream into one JSON file (results/signatures.json).

Sources (all stored locally under reference/, see the receipt files):
  * SenCat 'SenMLall' mouse list and the benchmark signatures (SenMayo, SenePy, SenSig, hUSI, Fridman,
    AllSenShared) from the authors' Zenodo record 10.5281/zenodo.19203645
  * MSigDB mouse Hallmark collection (MH v2024.1.Mm)
  * a small curated p53-target module and a cell-cycle (G2/M + S) module
"""
from __future__ import annotations

import json

import pandas as pd

from common import REF, RES

sig_dir = REF / "zenodo" / "19203645" / "unpacked" / "SenCat_snRNAseq_code" / "resources" / "signatures"
out: dict[str, list[str]] = {}

ml = [g.strip() for g in (sig_dir / "senMLall_mouse.txt").read_text().splitlines() if g.strip()]
out["SenCat_ML_all"] = sorted(set(ml))

# the '.gmt' shipped by the authors is a column-wise table: header = signature names, 2nd row = 'na'
tab = pd.read_csv(sig_dir / "benchmark_signatures.gmt", sep="\t", header=0, dtype=str, keep_default_na=False)
rename = {"SenSig (above FC 1.5)": "SenSig", "SenMLall": "SenMLall_gmt"}
for col in tab.columns:
    genes = sorted({g.strip() for g in tab[col].iloc[1:] if g.strip() and g.strip().lower() != "na"})
    out[rename.get(col, col)] = genes
# sanity: the SenMLall column of the table should be the same list as senMLall_mouse.txt
same = set(out.pop("SenMLall_gmt")) == set(out["SenCat_ML_all"])
print("SenMLall column identical to senMLall_mouse.txt:", same)

for line in (REF / "genesets" / "mh.all.v2024.1.Mm.symbols.gmt").read_text().splitlines():
    f = line.split("\t")
    out[f[0]] = sorted(set(f[2:]))

# direct p53 transcriptional targets that are robustly DNA-damage inducible in mouse tissues
out["p53_targets_core"] = ["Cdkn1a", "Mdm2", "Eda2r", "Phlda3", "Bax", "Ccng1", "Zmat3", "Trp53inp1", "Sesn2",
                           "Pmaip1", "Bbc3", "Aen", "Ei24", "Plk2", "Polk", "Gtse1", "Tnfrsf10b", "Fas",
                           "Ddit4l", "Gdf15", "Psrc1", "Ak1", "Ckap2", "Pvt1"]
out["p53_targets_core"] = sorted(set(out["p53_targets_core"]))
out["cell_cycle_core"] = sorted({"Mki67", "Top2a", "Cenpf", "Cenpe", "Aspm", "Kif11", "Kif15", "Knl1", "Diaph3",
                                 "Hmmr", "Tpx2", "Nusap1", "Prc1", "Ccnb1", "Cdk1", "Bub1b", "Anln", "Ect2",
                                 "Rrm2", "Pola1", "Mcm2", "Mcm5", "Pcna", "Hells", "Atad2", "Brip1", "Smc4"})

(RES / "signatures.json").write_text(json.dumps(out, indent=0))
for k in list(out)[:8] + ["HALLMARK_P53_PATHWAY", "p53_targets_core", "cell_cycle_core"]:
    print(f"{k}\t{len(out[k])}")
print("total sets:", len(out))
