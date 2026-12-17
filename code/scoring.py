"""Per-nucleus gene-set scoring utilities: AUCell-style rank statistic, depth residualisation,
reference-quantile calls, detection-matched random gene lists and depth-matched thinning."""
from __future__ import annotations

import numba as nb
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import SplineTransformer

AUC_MAX_RANK_FRAC = 0.05     # AUCell default: top 5 % of the gene universe


@nb.njit(parallel=True, cache=True)
def _aucell(indptr, indices, data, member, set_size, max_rank, seed, expected_zeros):
    """AUC of the recovery curve within the top `max_rank` genes of each nucleus.

    Ties between equal counts are broken at random. AUCell ranks genes with zero counts at random below the
    detected ones; when a nucleus has fewer detected genes than `max_rank` (most nuclei here), those random
    ranks enter the scoring window. With `expected_zeros` the expectation of that random part is added
    (deterministic, no extra noise); without it, undetected genes contribute nothing."""
    n_cells = indptr.shape[0] - 1
    n_sets = member.shape[0]
    n_genes = member.shape[1]
    out = np.zeros((n_cells, n_sets), dtype=np.float64)
    for i in nb.prange(n_cells):
        s, e = indptr[i], indptr[i + 1]
        k = e - s
        np.random.seed(seed + i)
        v = np.empty(k, dtype=np.float64)
        for t in range(k):
            v[t] = -(data[s + t] + 0.5 * np.random.random())
        order = np.argsort(v)
        top = k if k < max_rank else max_rank
        for r in range(top):
            g = indices[s + order[r]]
            w = max_rank - (r + 1)
            for j in range(n_sets):
                if member[j, g]:
                    out[i, j] += w
        if expected_zeros and k < max_rank:
            m = max_rank - k                       # window positions filled by randomly ranked zero-count genes
            area = m * (m - 1) / 2.0               # sum of (max_rank - r) over r = k+1 .. max_rank
            n_zero = n_genes - k
            for j in range(n_sets):
                hits = 0
                for t in range(k):
                    if member[j, indices[s + t]]:
                        hits += 1
                out[i, j] += area * (set_size[j] - hits) / n_zero
    return out


def aucell(C: sp.csr_matrix, var_names, gene_sets: dict[str, list[str]], seed: int = 0, zeros: str = "expected") -> pd.DataFrame:
    """AUCell-like score per nucleus (rows of the count matrix C) for every gene set.

    zeros="expected": zero-count genes are treated as AUCell does (random ranks below the detected genes), using
    the expectation of their contribution; zeros="ignore": only detected genes are ranked."""
    n_genes = C.shape[1]
    max_rank = int(np.ceil(AUC_MAX_RANK_FRAC * n_genes))
    pos = {g: i for i, g in enumerate(var_names)}
    member = np.zeros((len(gene_sets), n_genes), dtype=np.uint8)
    max_auc = np.ones(len(gene_sets))
    set_size = np.zeros(len(gene_sets), dtype=np.int64)
    for j, (_, genes) in enumerate(gene_sets.items()):
        idx = sorted({pos[g] for g in genes if g in pos})          # unique genes present in the matrix
        member[j, idx] = 1
        set_size[j] = len(idx)
        n = min(len(idx), max_rank)
        max_auc[j] = max(1.0, float(np.sum(max_rank - np.arange(1, n + 1))))
    C = C.tocsr()
    raw = _aucell(C.indptr.astype(np.int64), C.indices.astype(np.int64), C.data.astype(np.float64), member, set_size, max_rank, seed,
                  zeros == "expected")
    return pd.DataFrame((raw / max_auc).astype(np.float32), columns=list(gene_sets))


def auc_window(n_genes: int) -> int:
    """Number of top-ranked genes AUCell scores (5 % of the gene universe)."""
    return int(np.ceil(AUC_MAX_RANK_FRAC * n_genes))


def residualize(score: np.ndarray, logdepth: np.ndarray, groups: pd.Series, fixed=None) -> np.ndarray:
    """Remove the depth trend of a score within each group (cubic spline on log10 UMI).

    fixed=None   : the curve is fitted on all nuclei of the group pooled over libraries and the residual is
                   returned (what the original authors do with a GAM). If libraries of one condition are
                   systematically shallower, a real between-condition difference is partly absorbed by the curve.
    fixed=labels : the curve is fitted together with one intercept per label (library), i.e. it is estimated
                   from the depth variation WITHIN libraries, and only the depth component is subtracted, so
                   that differences between libraries are left in the corrected score."""
    out = np.zeros_like(score, dtype=np.float64)
    fx = None if fixed is None else np.asarray(fixed).astype(str)
    for _, idx in groups.groupby(groups, observed=True).indices.items():
        x = logdepth[idx][:, None]
        if len(idx) >= 300:
            B = SplineTransformer(n_knots=6, degree=3, knots="quantile", extrapolation="linear").fit_transform(x)
        else:
            B = x - x.mean()
        if fx is None:
            model = LinearRegression().fit(B, score[idx])
            out[idx] = score[idx] - model.predict(B)
            continue
        D = pd.get_dummies(fx[idx], drop_first=True).to_numpy(dtype=float)
        model = LinearRegression().fit(np.hstack([B, D]), score[idx])
        depth_part = B @ model.coef_[:B.shape[1]]
        out[idx] = score[idx] - (depth_part - depth_part.mean())
    return out


def _wquantile(v: np.ndarray, w: np.ndarray, q: float) -> float:
    o = np.argsort(v)
    cw = np.cumsum(w[o])
    return float(v[o][np.searchsorted(cw, q * cw[-1], side="left").clip(0, len(v) - 1)])


def reference_calls(adj: np.ndarray, groups: pd.Series, is_ref: np.ndarray, q: float = 0.99, min_ref: int = 200, balance=None):
    """Call a nucleus 'positive' when its score exceeds the q-quantile of the reference nuclei of the same group
    (global reference quantile when the group has fewer than `min_ref` reference nuclei).

    balance=labels (e.g. library): reference nuclei are weighted so that every label contributes equally to the
    quantile; otherwise the largest reference library dominates the threshold."""
    df = pd.DataFrame({"s": np.asarray(adj, dtype=float), "g": np.asarray(groups).astype(str), "ref": np.asarray(is_ref, dtype=bool)})
    df["w"] = 1.0
    if balance is not None:
        df["b"] = np.asarray(balance).astype(str)
        n = df[df.ref].groupby(["g", "b"]).s.transform("size")
        df.loc[df.ref, "w"] = 1.0 / n

    def thr_of(d):
        return _wquantile(d.s.values, d.w.values, q) if balance is not None else d.s.quantile(q)

    ref = df[df.ref]
    if balance is not None:   # global fallback: equal weight per library over all reference nuclei
        gw = ref.assign(w=1.0 / ref.groupby("b").s.transform("size"))
        global_thr = _wquantile(gw.s.values, gw.w.values, q)
    else:
        global_thr = ref.s.quantile(q)
    thr = {}
    for g, d in df.groupby("g"):
        r = d[d.ref]
        thr[g] = thr_of(r) if len(r) >= min_ref else global_thr
    t = df.g.map(thr).astype(float).values
    return df.s.values > t, t


def matched_random_gene_lists(det: pd.Series, reference: list[str], exclude, n_lists: int, rng) -> list[list[str]]:
    """Random gene lists with the size and the detection-rate distribution of `reference`.

    det: detection rate per gene (index = gene); the genes of `reference` are split at the deciles of their
    detection rate, and each random list takes as many genes per decile bin as `reference` has, drawn without
    replacement from the genes that are not in `exclude`."""
    pool = det[~det.index.isin(set(exclude))]
    edges = np.quantile(det[reference], np.linspace(0, 1, 11))   # the nine interior decile edges define ten bins
    ref_bin = np.digitize(det[reference], edges[1:-1])
    pool_bin = np.digitize(pool.values, edges[1:-1])
    lists = []
    for _ in range(n_lists):
        pick = []
        for b in range(10):
            cand = pool.index[pool_bin == b]
            pick += list(rng.choice(cand, min(int((ref_bin == b).sum()), len(cand)), replace=False))
        lists.append(pick)
    return lists


def thin(C: sp.csr_matrix, target: int, rng) -> tuple[sp.csr_matrix, np.ndarray]:
    """Down-sample every nucleus with >= target UMIs to exactly `target` UMIs (without replacement)."""
    tot = np.asarray(C.sum(axis=1)).ravel()
    keep = np.where(tot >= target)[0]
    C = C[keep].tocsr()
    data = C.data.astype(np.int64)
    new = np.empty_like(data)
    for i in range(C.shape[0]):
        s, e = C.indptr[i], C.indptr[i + 1]
        new[s:e] = rng.multivariate_hypergeometric(data[s:e], target)
    T = sp.csr_matrix((new.astype(np.float32), C.indices, C.indptr), shape=C.shape)
    T.eliminate_zeros()
    return T, keep
