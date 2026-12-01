#!/usr/bin/env python3
"""Step 91 - Export the annotated object for the R check of the original authors' workflow.

Writes results/r_check/input/:
  counts.{i,p,x}.bin, genes.txt, barcodes.txt, dims.txt   raw UMI counts as a genes x nuclei CSC matrix (binary, exact)
  meta.csv                                               library, condition (Day_N), cell type, Leiden clusters,
                                                         three 'permuted reference' labellings
  random_genes_<k>.txt                                   five random gene lists, matched to the detection-rate
                                                         distribution of the SenCat list, free of any senescence gene
  permuted_reference_libraries.tsv                       which libraries are 'Ref' in each permutation
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import scanpy as sc

from common import N_PERMUTED_REFERENCES as N_PERM
from common import TISSUE
from common import N_RANDOM_LISTS as N_RANDOM
from common import DAY_LABELS, P53_SET, RES, SEED, SENESCENCE_SIGNATURES
from scoring import matched_random_gene_lists

OUT = RES / "r_check" / "input"
OUT.mkdir(parents=True, exist_ok=True)

adata = sc.read_h5ad(RES / f"{TISSUE}_annotated.h5ad")
C = adata.layers["counts"].tocsr()
C.sort_indices()
assert C.nnz < 2 ** 31 and np.allclose(C.data, np.round(C.data))
C.indices.astype("<i4").tofile(OUT / "counts.i.bin")     # row (gene) index of every non-zero, nucleus by nucleus
C.indptr.astype("<i4").tofile(OUT / "counts.p.bin")
C.data.astype("<f8").tofile(OUT / "counts.x.bin")
(OUT / "genes.txt").write_text("\n".join(adata.var_names) + "\n")
(OUT / "barcodes.txt").write_text("\n".join(adata.obs_names) + "\n")
(OUT / "dims.txt").write_text(f"{C.shape[1]}\n{C.shape[0]}\n{C.nnz}\n")   # genes, nuclei, non-zeros

obs = adata.obs
meta = pd.DataFrame({"sample": obs["sample"].astype(str), "condition": "Day_" + obs["day"].astype(int).astype(str),
                     "cell_type": obs["cell_type"].astype(str), "total_counts": obs["total_counts"].astype(int)}, index=obs.index)
for c in obs.columns:   # leiden_1.0 is the frozen clustering; the other resolutions come from the current run of step 20
    if c.startswith("leiden_"):
        meta[c] = "c" + obs[c].astype(str)
# 'permuted reference': three libraries from three different days play the role of the reference condition
libs = obs.groupby("day_label", observed=True)["sample"].unique()
rows = []
for k in range(1, N_PERM + 1):
    rng = np.random.default_rng(SEED + 100 + k)
    days = rng.choice(DAY_LABELS, 3, replace=False)
    ref = [str(rng.choice(sorted(map(str, libs[d])))) for d in days]
    meta[f"cond_perm{k}"] = np.where(meta["sample"].isin(ref), "Ref", "Other")
    rows.append(dict(permutation=k, reference_libraries=",".join(sorted(ref))))
pd.DataFrame(rows).to_csv(OUT / "permuted_reference_libraries.tsv", sep="\t", index=False)
meta.to_csv(OUT / "meta.csv")

# random gene lists (same construction as in 55_refinement_circularity_check.py, independent draws): no gene of any
# senescence signature or p53 set, no mitochondrial / ribosomal gene
sigs = json.loads((RES / "signatures.json").read_text())
sen = [g for g in sigs["SenCat_ML_all"] if g in adata.var_names]
exclude = set().union(*[sigs[k] for k in SENESCENCE_SIGNATURES + [P53_SET, "HALLMARK_P53_PATHWAY"]])
exclude |= set(adata.var_names[adata.var["mt"].values | adata.var["ribo"].values])
det_all = pd.Series(np.asarray((C > 0).mean(0)).ravel(), index=adata.var_names)
rng = np.random.default_rng(SEED + 200)
for i, pick in enumerate(matched_random_gene_lists(det_all, sen, exclude, N_RANDOM, rng), start=1):
    (OUT / f"random_genes_{i}.txt").write_text("\n".join(pick) + "\n")
print("exported", C.shape, "nnz", C.nnz, "| meta columns", list(meta.columns), "| SenCat genes in matrix", len(sen))
print(pd.DataFrame(rows).to_string())
print("EXPORT_DONE")
