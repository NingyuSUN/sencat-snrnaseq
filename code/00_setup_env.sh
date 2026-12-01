#!/usr/bin/env bash
# Create the analysis environment (conda-forge + bioconda, linux-64).
# The newest releases of umap-learn / numba / scipy / scanpy were found to be mutually incompatible
# (kNN graph: csr_array.getnnz removed; UMAP: numba typing error), so a coherent, tested stack is used.
#
# If code/environment.explicit.txt is present (it is shipped), the environment is rebuilt from it: every
# package at exactly the version and build that produced the results. Without that file the environment is
# solved from the version list below (core packages pinned, the rest left to the solver) and the result is
# recorded in code/environment.explicit.txt and code/environment.yml.
# Usage: bash code/00_setup_env.sh [/path/to/env]    (default: $HOME/envs/sencat_sc)
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ENV="${1:-$HOME/envs/sencat_sc}"
LOCK="$ROOT/code/environment.explicit.txt"
if command -v conda > /dev/null 2>&1; then CONDA=conda
elif [ -x "$HOME/miniconda3/bin/conda" ]; then CONDA="$HOME/miniconda3/bin/conda"
elif [ -x "$HOME/.local/bin/micromamba" ]; then CONDA="$HOME/.local/bin/micromamba"
else echo "conda / micromamba not found"; exit 2; fi
if [ -d "$ENV/conda-meta" ]; then rm -rf "$ENV"; fi   # only ever replaces a previous conda env at that path
if [ -s "$LOCK" ]; then
  "$CONDA" create -y -q -p "$ENV" --file "$LOCK"
else
  "$CONDA" create -y -q -p "$ENV" -c conda-forge -c bioconda --override-channels \
    python=3.11 scanpy=1.10.4 anndata=0.10.9 numpy=1.26.4 scipy=1.14.1 pandas=2.2.3 numba=0.60.0 \
    umap-learn=0.5.7 pynndescent=0.5.13 scikit-learn=1.5.2 harmonypy=0.0.10 pydeseq2=0.5.4 gseapy=1.3.2 \
    leidenalg python-igraph scrublet matplotlib=3.9 seaborn scikit-misc adjusttext
  "$CONDA" list -p "$ENV" --explicit > "$LOCK"
  "$CONDA" env export -p "$ENV" | grep -v -E '^(name|prefix):' > "$ROOT/code/environment.yml"
fi
"$ENV/bin/python" - <<'EOF'
import importlib.metadata as m
import scanpy as sc
for p in ["scanpy", "anndata", "numpy", "scipy", "pandas", "numba", "umap-learn", "pynndescent", "scikit-learn",
          "harmonypy", "leidenalg", "igraph", "scrublet", "pydeseq2", "gseapy", "matplotlib"]:
    print(p, m.version(p))
a = sc.datasets.blobs(n_variables=30, n_observations=6000)
sc.pp.pca(a, n_comps=10); sc.pp.neighbors(a); sc.tl.umap(a)
sc.tl.leiden(a, flavor="igraph", n_iterations=2, directed=False)
print("neighbors / umap / leiden OK:", a.obs.leiden.nunique(), "clusters")
EOF
echo ENV_OK
