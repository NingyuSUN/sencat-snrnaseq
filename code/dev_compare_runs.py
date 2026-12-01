#!/usr/bin/env python3
"""One-off check: how much do the results change between two independent clustering runs?
Compares the per-nucleus cell-type labels and the key summary numbers of run 1 (kept under
results/cluster/run1_*) with the current (frozen) run.

Not part of the pipeline and not runnable from the shipped package alone: it needs the cell_scores.tsv.gz and
summary.json of an earlier complete run, copied by hand to results/cluster/run1_cell_scores.tsv.gz and
run1_summary.json. Its output (results/cluster/comparison_between_runs.txt) is shipped in results_summary/."""
import json

import pandas as pd

from common import RES

old = pd.read_csv(RES / "cluster" / "run1_cell_scores.tsv.gz", sep="\t", index_col=0)[["cell_type"]]
new = pd.read_csv(RES / "senescence" / "cell_scores.tsv.gz", sep="\t", index_col=0)[["cell_type"]]
both = old.index.intersection(new.index)
agree = (old.loc[both, "cell_type"] == new.loc[both, "cell_type"]).mean()
lines = [f"nuclei annotated in run 1: {len(old)}, in the frozen run: {len(new)}, in both: {len(both)}",
         f"identical cell-type label among nuclei kept in both runs: {100 * agree:.2f}%",
         f"kept in run 1 only: {len(old.index.difference(new.index))}, kept in frozen run only: {len(new.index.difference(old.index))}"]
a, b = json.loads((RES / "cluster" / "run1_summary.json").read_text()), json.loads((RES / "summary.json").read_text())
for name, f in [("DEG total D1", lambda s: sum(s["deg"]["total_by_contrast"]["D1_vs_D0"].values())),
                ("DEG total D6", lambda s: sum(s["deg"]["total_by_contrast"]["D6_vs_D0"].values())),
                ("p53 core GSEA positive & significant", lambda s: s["gsea"]["p53_targets_core"]["n_pos_sig"]),
                ("SenCat ML all GSEA positive & significant", lambda s: s["gsea"]["SenCat_ML_all"]["n_pos_sig"]),
                ("% sen-like D0", lambda s: s["senescence"]["pct_sen_like_by_day"]["D0"]),
                ("% sen-like D6", lambda s: s["senescence"]["pct_sen_like_by_day"]["D6"]),
                ("refined SenCat % called D4", lambda s: s["refinement_check"]["SenCat ML all (ref = D0) | refined (label-supervised)"]["D4"]),
                ("refined random % called D4", lambda s: s["refinement_check"]["random | refined (label-supervised)"]["D4"])]:
    lines.append(f"{name}: run 1 = {f(a)}, frozen run = {f(b)}")
(RES / "cluster" / "comparison_between_runs.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
print(json.dumps(dict(celltype_agreement_pct=round(100 * agree, 2))))
