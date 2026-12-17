#!/usr/bin/env python3
"""Dev check: why does sc.pp.scrublet fail? Run on the smallest sample."""
import time
import traceback

import numpy as np
import scanpy as sc
import scipy.sparse as sp

from common import GEO, sample_sheet

ss = sample_sheet()
row = ss[ss["sample"] == "D2_r2"].iloc[0]
t = time.time()
a = sc.read_10x_mtx(GEO / row.gsm, prefix=row.prefix, var_names="gene_symbols", make_unique=True)
print("read", a.shape, round(time.time() - t, 1), "s", type(a.X), a.X.dtype)
a.X = sp.csr_matrix(a.X, dtype=np.float32)
sc.pp.filter_cells(a, min_genes=200)
t = time.time()
try:
    sc.pp.scrublet(a, expected_doublet_rate=0.02, random_state=0, verbose=False)
    print("scanpy scrublet ok", a.uns["scrublet"].keys(), a.obs.predicted_doublet.mean())
except Exception:
    traceback.print_exc()
print(round(time.time() - t, 1), "s")
t = time.time()
try:
    import scrublet as scr
    s = scr.Scrublet(a.X.tocsc(), expected_doublet_rate=0.02, random_state=0)
    score, pred = s.scrub_doublets(verbose=False)
    print("standalone scrublet ok", score[:5], None if pred is None else pred.mean(), getattr(s, "threshold_", None))
except Exception:
    traceback.print_exc()
print(round(time.time() - t, 1), "s")
