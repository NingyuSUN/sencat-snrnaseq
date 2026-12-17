#!/usr/bin/env python3
"""Step 95 - Collect the runs of the original authors' R workflow (93_run_authors_workflow.sh, 94_r_unrefined_aucell.R)
and compare them with the Python analysis.

Outputs results/r_check/authors_workflow_by_library.tsv   % nuclei called 'Senescent' per run and library
        results/r_check/authors_workflow_runs.tsv         per run: genes excluded / kept, lambda.1se, CV AUC, refined genes
        results/r_check/summary.json                      numbers quoted on the slides
        figures/sen_authors_workflow.png
"""
from __future__ import annotations

import json
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from common import DAY_COLORS, DAY_LABELS, LATE_DAY, RES, savefig

RC = RES / "r_check"
RUNS = RC / "runs"
spec = pd.read_csv(RUNS / "run_specs.tsv", sep="\t", header=None, names=["run", "signature", "condition_col", "ref", "keep", "cluster_col"])


def kind_of(run: str) -> str:
    if run.startswith("random"):
        return "random"
    if run.startswith("sencat_perm"):
        return "permuted reference"
    return run


lib_rows, run_rows = [], []
for r in spec.itertuples():
    f = RUNS / r.run / "cell_metadata_with_senescence_calls.csv"
    if not f.exists():
        raise SystemExit(f"run {r.run} has no output: finish 93_run_authors_workflow.sh before summarising")
    cols = sorted({"sample", "condition", "sen_final", r.condition_col})
    m = pd.read_csv(f, usecols=cols)
    m["called"] = m.sen_final == "Senescent"
    m["is_ref"] = m[r.condition_col].astype(str) == r.ref
    lib = m.groupby(["sample", "condition"]).agg(pct_called=("called", lambda v: 100 * v.mean()), n=("called", "size"),
                                                 reference_library=("is_ref", "first")).reset_index()
    lib["day_label"] = "D" + lib.condition.str.replace("Day_", "")
    lib.insert(0, "kind", kind_of(r.run))
    lib.insert(0, "run", r.run)
    lib_rows.append(lib)
    log = (RUNS / r.run / "run.log").read_text()
    g = lambda pat: (re.search(pat, log).group(1) if re.search(pat, log) else None)   # noqa: E731
    run_rows.append(dict(run=r.run, kind=kind_of(r.run), reference=r.ref, cluster_col=r.cluster_col,
                         n_start=g(r"Starting signature size after intersection: (\d+)"), n_excluded_ref_up=g(r"Excluded reference-up genes: (\d+)"),
                         n_after_filter=g(r"After detectability prefilter: (\d+)"), lambda_1se=g(r"lambda\.1se: ([0-9.e+-]+)"),
                         cv_auc=g(r"cv AUC at lambda\.1se: ([0-9.]+)"), n_positive_coef=g(r"positive coefficients: (\d+)"),
                         n_refined=g(r"refined genes: (\d+)"), minutes=g(r"elapsed minutes: ([0-9.]+)")))
lib = pd.concat(lib_rows)
lib.to_csv(RC / "authors_workflow_by_library.tsv", sep="\t", index=False)
runs = pd.DataFrame(run_rows)
runs.to_csv(RC / "authors_workflow_runs.tsv", sep="\t", index=False)
print(runs.to_string())


def by_day(d):
    return {k: round(float(d.pct_called[d.day_label == k].mean()), 4) for k in DAY_LABELS}


S = {"by_day": {k: by_day(d) for k, d in lib[lib.kind != "permuted reference"].groupby("kind")},
     "random_by_run_D4": {k: round(float(d.pct_called[d.day_label == "D4"].mean()), 4) for k, d in lib[lib.kind == "random"].groupby("run")},
     "n_random_runs": int(lib.run[lib.kind == "random"].nunique()),
     "runs": {r["run"]: {k: (None if v is None else (float(v) if k in ("lambda_1se", "cv_auc", "minutes") else (int(v) if str(v).isdigit() else v)))
                         for k, v in r.items() if k != "run"} for r in run_rows}}
perm = {}
for run, d in lib[lib.kind == "permuted reference"].groupby("run"):
    o = d[~d.reference_library]
    perm[run] = dict(reference_libraries=sorted(d["sample"][d.reference_library]), pct_reference=round(float(d.pct_called[d.reference_library].mean()), 4),
                     pct_other=round(float(o.pct_called.mean()), 4), pct_other_min=round(float(o.pct_called.min()), 4),
                     pct_other_max=round(float(o.pct_called.max()), 4), n_other_above_2pct=int((o.pct_called > 2).sum()), n_other=int(len(o)))
S["permuted_reference"] = perm

# versions and integrity of the authors' files
si = (RUNS / "sencat_refD0" / "sessionInfo_senescence_classification.txt").read_text()
S["versions"] = {"R": re.search(r"R version ([0-9.]+)", si).group(1),
                 **{p: v for p, v in re.findall(r"\b(Seurat|SeuratObject|glmnet|AUCell|mgcv|Matrix)_([0-9][0-9.\-]*)", si)}}
S["authors_files_sha256"] = dict(line.split()[::-1] for line in (RC / "authors_code" / "SHA256SUMS").read_text().splitlines())

# refined gene list: authors' R workflow vs the Python re-implementation
r_genes = pd.read_csv(RUNS / "sencat_refD0" / "senescence_signature_refined.csv").gene.tolist()
py = pd.read_csv(RES / "senescence" / "refinement_check_genes.tsv", sep="\t")
py_genes = py[py.run == "SenCat ML all (ref = D0)"].gene.tolist()
S["refined_genes"] = dict(n_r=len(r_genes), n_python=len(py_genes), n_shared=len(set(r_genes) & set(py_genes)),
                          jaccard=round(len(set(r_genes) & set(py_genes)) / len(set(r_genes) | set(py_genes)), 3),
                          top_r=r_genes[:12], n_top50_r_in_python=len(set(r_genes[:50]) & set(py_genes)))
pyl = pd.read_csv(RES / "senescence" / "refinement_check_by_library.tsv", sep="\t")
S["python_reimplementation_by_day"] = {
    "sencat_refD0": by_day(pyl[(pyl.run == "SenCat ML all (ref = D0)") & (pyl.scoring == "refined (label-supervised)")]),
    "random": by_day(pyl[pyl.run.str.startswith("random") & (pyl.scoring == "refined (label-supervised)")]),
    f"sencat_ref{LATE_DAY}_mirror": by_day(pyl[(pyl.run == f"SenCat ML all (ref = {LATE_DAY}, mirror)") & (pyl.scoring == "refined (label-supervised)")])}

# unrefined lists scored with Bioconductor AUCell + the authors' GAM / threshold helper
un = pd.read_csv(RC / "unrefined_aucell_r.csv.gz")
un["day_label"] = "D" + un.condition.str.replace("Day_", "")
ur = {}
for c in [c for c in un.columns if c.endswith("_sen_call_refq_cl")]:
    name = c.replace("auc_", "").replace("_sen_call_refq_cl", "")
    l2 = un.groupby(["orig.ident", "day_label"])[c].mean().mul(100).rename("pct_called").reset_index()
    ur[name] = by_day(l2)
    l2.insert(0, "kind", "unrefined SenCat (R)" if name == "SenCat_ML_all" else "unrefined random (R)")
    l2.insert(0, "run", "unrefined_" + name)
    lib_rows.append(l2.rename(columns={"orig.ident": "sample"}))
rnd = sorted((k for k in ur if k.startswith("random")), key=lambda k: int(k.replace("random", "")))
S["unrefined_r"] = dict(SenCat_ML_all=ur["SenCat_ML_all"],
                        random_mean={k: round(float(np.mean([ur[r][k] for r in rnd])), 4) for k in DAY_LABELS})
cs = pd.read_csv(RES / "senescence" / "cell_scores.tsv.gz", sep="\t", index_col=0)[["auc_SenCat_ML_all", "adj_SenCat_ML_all", "sen_like", "log10_umi"]]
jr = un.set_index("cell_barcode")[["auc_SenCat_ML_all", "auc_SenCat_ML_all_resid_cluster", "auc_SenCat_ML_all_sen_call_refq_cl", "nCount_RNA"]]
jr.columns = ["r_auc", "r_resid", "r_call", "r_depth"]
j = jr.join(cs, how="inner")
assert len(j) == len(un) == len(cs)
S["aucell_r_vs_python"] = dict(
    n=int(len(j)), pearson_auc=round(float(np.corrcoef(j.r_auc, j.auc_SenCat_ML_all)[0, 1]), 4),
    spearman_auc=round(float(stats.spearmanr(j.r_auc, j.auc_SenCat_ML_all)[0]), 4),
    spearman_residual=round(float(stats.spearmanr(j.r_resid, j.adj_SenCat_ML_all)[0]), 4),
    rho_depth_r=round(float(stats.spearmanr(np.log10(j.r_depth), j.r_auc)[0]), 3),
    rho_depth_python=round(float(stats.spearmanr(j.log10_umi, j.auc_SenCat_ML_all)[0]), 3),
    pct_called_r=round(float(100 * j.r_call.mean()), 3), pct_called_python=round(float(100 * j.sen_like.mean()), 3),
    pct_calls_identical=round(float(100 * (j.r_call.astype(bool) == j.sen_like.astype(bool)).mean()), 2),
    jaccard_called=round(float((j.r_call.astype(bool) & j.sen_like.astype(bool)).sum() / (j.r_call.astype(bool) | j.sen_like.astype(bool)).sum()), 3))
(RC / "summary.json").write_text(json.dumps(S, indent=1))
print(json.dumps({k: v for k, v in S.items() if k not in ("runs", "authors_files_sha256")}, indent=1))

# ---- figure: % called per library ----
allib = pd.concat(lib_rows)
xs = {d: i for i, d in enumerate(DAY_LABELS)}
panels = [("unrefined SenCat (R)", "SenCat ML all, unrefined\n(AUCell + GAM, reference D0)"),
          ("sencat_refD0", "SenCat ML all, authors' refinement\n(reference D0: published setting)"),
          ("random", f"{S['n_random_runs']} random non-senescence gene lists,\nauthors' refinement (reference D0)"),
          (f"sencat_ref{LATE_DAY}_mirror", f"SenCat ML all, authors' refinement,\n{LATE_DAY} as 'reference' (mirror)"),
          ("permuted reference", "SenCat ML all, authors' refinement,\n3 libraries of 3 days as 'reference'")]
fig, axes = plt.subplots(1, 5, figsize=(21, 4.4), sharey=True)
jit = np.random.default_rng(1)
for ax, (kind, title) in zip(axes, panels):
    d = allib[allib.kind == kind]
    refl = d.reference_library.fillna(False).astype(bool) if "reference_library" in d and kind == "permuted reference" else pd.Series(False, index=d.index)
    x = d.day_label.map(xs) + jit.uniform(-0.12, 0.12, len(d))
    ax.scatter(x[~refl.values], d.pct_called[~refl.values], c=d.day_label[~refl.values].map(DAY_COLORS), s=30, ec="k", lw=0.4, zorder=3)
    if refl.any():
        ax.scatter(x[refl.values], d.pct_called[refl.values], marker="s", s=44, fc="white", ec="k", lw=1.1, zorder=4, label="'reference' libraries")
        ax.legend(fontsize=8, frameon=False, loc="upper left")
    else:
        mday = d.groupby("day_label").pct_called.mean().reindex(DAY_LABELS)
        ax.plot(range(len(DAY_LABELS)), mday.values, color="k", lw=1.2)
    ax.axhline(1, color="grey", ls=":", lw=0.8)
    ax.set_xticks(range(len(DAY_LABELS)), DAY_LABELS)
    ax.set_title(title, fontsize=10)
axes[0].set_ylabel("% nuclei called 'Senescent' per library\n(original R workflow)")
fig.tight_layout()
savefig(fig, "sen_authors_workflow.png")
print("RCHECK_DONE")
