"""Shared paths, sample sheet and plotting defaults for the GSE302792 snRNA-seq analysis
(lung by default; set SC_TISSUE=kidney for the kidney time course)."""
from __future__ import annotations

import os
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scipy.sparse as _sp

# Compatibility shim: SciPy sparse *arrays* (csr_array etc., also in the pinned SciPy 1.14.1) do not expose
# `.getnnz`, which scanpy's neighbour code calls on the kNN distance matrix (the failure was met with scanpy 1.11.5
# during development). The patch only adds the missing method; it changes no existing behaviour.
for _cls in (_sp.csr_array, _sp.csc_array, _sp.coo_array):
    if not hasattr(_cls, "getnnz"):
        _cls.getnnz = lambda self, axis=None: self._getnnz(axis=axis)

ROOT = Path(__file__).resolve().parents[1]
# Tissue: lung (default) or kidney (SC_TISSUE=kidney). Lung keeps its original paths;
# kidney writes to results_kidney/ and figures_kidney/ and has its own frozen clustering and annotation.
TISSUE = os.environ.get("SC_TISSUE", "lung").strip().lower()
if TISSUE not in ("lung", "kidney"):
    raise ValueError(f"SC_TISSUE must be lung or kidney, not {TISSUE!r}")
_SUFFIX = "" if TISSUE == "lung" else f"_{TISSUE}"
GEO = ROOT / "data" / "geo"
RES = ROOT / f"results{_SUFFIX}"
FIG = ROOT / f"figures{_SUFFIX}"
REF = ROOT / "reference"
FROZEN = Path(__file__).resolve().parent / "frozen" / ("" if TISSUE == "lung" else TISSUE)
for _d in (RES, FIG):
    _d.mkdir(parents=True, exist_ok=True)

SEED = 0
DAY_LABELS = ["D0", "D1", "D2", "D4", "D6"] + (["D12"] if TISSUE == "kidney" else [])
LATE_DAY = DAY_LABELS[-1]        # last time point: D6 (lung), D12 (kidney)

# analysis parameters used by more than one step
EXCLUDED_LIBRARIES = {"lung": ["D1_r3"], "kidney": []}[TISSUE]   # library-level outliers, removed before integration (see 10_qc.py / 20_integrate_cluster.py)
MIN_NUCLEI = 30                  # minimum nuclei per library x cell type for a pseudobulk profile or a library-level value
DEG_LFC, DEG_PADJ = 0.585, 0.05  # DEG: |log2FC| >= 0.585 (about 1.5-fold) and BH-adjusted p < 0.05
THIN_UMI = 500                   # depth-matched sensitivity analysis: nuclei with >= 500 UMI are thinned to 500

# gene-set names (keys of results/signatures.json, written by 04_prepare_signatures.py) used by more than one step
SENESCENCE_SIGNATURES = ["SenCat_ML_all", "AllSenShared", "SenMayo", "SenePy", "SenSig", "hUSI", "Fridman"]   # published lists
P53_SET = "p53_targets_core"     # 24 direct p53 targets, defined for this analysis from the literature
N_RANDOM_LISTS = 5               # random gene lists in the checks of the refinement procedure (steps 55 and 91-95)
N_PERMUTED_REFERENCES = 3        # 'three libraries of three days as reference' labellings (steps 91-95)
DAY_COLORS = dict(zip(DAY_LABELS, ["#8c8c8c", "#fdbb84", "#fc8d59", "#e34a33", "#7f0000", "#3b0000"]))

plt.rcParams.update({
    "figure.dpi": 110,
    "savefig.dpi": 220,
    "savefig.bbox": "tight",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
})


def sample_sheet() -> pd.DataFrame:
    """Parse the GEO SOFT file into one row per sample of the current tissue.

    Columns: gsm, title, description, day, day_label, replicate, seq_run, sample (e.g. D1_r2), prefix (file prefix).
    """
    soft = (GEO / "GSE302792_gsm_brief.soft.txt").read_text(encoding="utf-8", errors="replace")
    rows = []
    for block in soft.split("^SAMPLE = ")[1:]:
        gsm = block.split("\n", 1)[0].strip()
        title = re.search(r"!Sample_title = (.+)", block).group(1).strip()
        if not title.lower().startswith(TISSUE):
            continue
        desc = [d for d in re.findall(r"!Sample_description = (.+)", block) if "nuclei" in d][0]
        m = re.search(r"(\d+) days? after treatment", desc)
        day = int(m.group(1)) if m else 0
        rep = int(re.search(r"replicate (\d)", desc).group(1))
        mtx = re.search(r"suppl/(GSM\d+_\S+?)_matrix\.mtx\.gz", block).group(1)
        rows.append(dict(gsm=gsm, title=title, day=day, replicate=rep,
                         seq_run=re.search(r"_(SE\d+)_", mtx).group(1),
                         sample=f"D{day}_r{rep}", prefix=mtx + "_", description=desc.strip()))
    df = pd.DataFrame(rows).sort_values(["day", "replicate"]).reset_index(drop=True)
    df["day_label"] = "D" + df["day"].astype(str)
    return df


def rank_markers(adata, key: str) -> pd.DataFrame:
    """One-vs-rest marker genes on log-normalised data (adata.X), all nuclei, Welch t-test.

    scanpy's rank_genes_groups (Wilcoxon) is single-threaded and took > 30 min on the 118k-nucleus object,
    so the one-vs-rest statistics are computed here directly from sparse group sums (seconds):
    Welch t statistic, BH-adjusted p value, log2 fold change of the back-transformed means (same definition
    as scanpy) and the fraction of expressing nuclei inside / outside the group.
    Columns follow scanpy: group, names, scores, logfoldchanges, pvals_adj, pct_nz_group, pct_nz_reference.
    """
    import numpy as np
    from scipy import stats

    X = adata.X.tocsr()
    codes = adata.obs[key].astype(str).astype("category")
    groups = list(codes.cat.categories)
    G = _sp.csr_matrix((np.ones(adata.n_obs, dtype=np.float64), (codes.cat.codes.values, np.arange(adata.n_obs))),
                       shape=(len(groups), adata.n_obs))
    X64 = X.astype(np.float64)
    S = np.asarray((G @ X64).todense())
    SQ = np.asarray((G @ X64.multiply(X64)).todense())
    NZ = np.asarray((G @ (X64 > 0).astype(np.float64)).todense())
    n = np.asarray(G.sum(axis=1)).ravel()
    N, tot, totsq, totnz = n.sum(), S.sum(0), SQ.sum(0), NZ.sum(0)
    out = []
    for i, g in enumerate(groups):
        if n[i] < 10:
            continue
        n1, n2 = n[i], N - n[i]
        m1, m2 = S[i] / n1, (tot - S[i]) / n2
        v1 = np.maximum(SQ[i] / n1 - m1 ** 2, 0) * n1 / (n1 - 1)
        v2 = np.maximum((totsq - SQ[i]) / n2 - m2 ** 2, 0) * n2 / (n2 - 1)
        se = np.sqrt(v1 / n1 + v2 / n2)
        with np.errstate(divide="ignore", invalid="ignore"):
            # zero variance in both groups: the statistic is +/-inf when the means differ, 0 when they are equal
            t = np.where(se > 0, (m1 - m2) / se, np.sign(m1 - m2) * np.inf)
            t = np.where(np.isnan(t), 0.0, t)
            df = np.where(se > 0, (v1 / n1 + v2 / n2) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1)), 1.0)
        p = 2 * stats.t.sf(np.abs(t), np.maximum(df, 1))
        d = pd.DataFrame(dict(group=g, names=adata.var_names, scores=t,
                              logfoldchanges=np.log2((np.expm1(m1) + 1e-9) / (np.expm1(m2) + 1e-9)),
                              pvals_adj=stats.false_discovery_control(np.nan_to_num(p, nan=1.0)),
                              pct_nz_group=NZ[i] / n1, pct_nz_reference=(totnz - NZ[i]) / n2))
        out.append(d.sort_values("scores", ascending=False))
    return pd.concat(out, ignore_index=True)


def savefig(fig, name: str):
    out = FIG / name
    fig.savefig(out)
    plt.close(fig)
    print("saved", out.relative_to(ROOT))
