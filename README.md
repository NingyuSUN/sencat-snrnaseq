<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="SenCat snRNA-seq specificity audit on GSE302792 mouse lung and kidney time courses: 0/76 lung and 1/103 kidney SenCat GSEA contrasts positive versus 35/60 lung and 65/85 kidney p53-core GSEA hits, while random gene sets reproduce label-supervised R refinement calls." />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/sencat-snrnaseq/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/sencat-snrnaseq/ci.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="CI checks" /></a>
  <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302792"><img src="https://img.shields.io/badge/GEO-GSE302792-197A56?labelColor=03522D&amp;style=flat-square" alt="GEO GSE302792" /></a>
  <a href="code/README.md"><img src="https://img.shields.io/badge/Python_3.11-R_4.4-03522D?labelColor=03522D&amp;style=flat-square" alt="Python 3.11 and R 4.4" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-197A56?labelColor=03522D&amp;style=flat-square" alt="MIT code license" /></a>
</p>

Reproducible reanalysis of **33 single-nucleus RNA-seq libraries** (**98,852 lung** and **161,832 kidney** QC-retained nuclei across 43 annotated cell types) from doxorubicin-treated mice in [GSE302792](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302792) (Anerillas et al., *Molecular Cell* 2026, PMID 42276073). Across both organs, **acute p53 transcriptional activation is robust** (**35/60** lung and **65/85** kidney pseudobulk GSEA contrasts positive), whereas the published **SenCat** signature shows **no consistent time-course accumulation** (**0/76** lung and **1/103** kidney GSEA contrasts positive) and label-supervised R refinement is matched by random gene sets.

## Key Findings

| Audit question | Lung (`D0–D6`, 98,852 nuclei, 21 types) | Kidney (`D0–D12`, 161,832 nuclei, 22 types) |
|---|---|---|
| **QC & library design** | **14/15 libraries** kept (`145,410` barcodes; outlier `D1_r3` at `264` median UMI excluded) | **18/18 libraries** kept (`216,423` barcodes; `1,012–4,352` median UMI) |
| **Acute p53 target response** | **35/60** `p53_targets_core` GSEA positive (**0** neg.); *Cdkn1a* up in **18/18** testable types at `D1` (**6** sig.) | **65/85** `p53_targets_core` GSEA positive (**17/17** at `D1` → **3/17** at `D12`; **0** neg.) |
| **Published `SenCat_ML_all` (GSEA)** | **0/76** pseudobulk contrasts significantly positive (`BH FDR < 0.05`) | **1/103** pseudobulk contrasts significantly positive (`BH FDR < 0.05`) |
| **Depth-corrected SenCat+ nuclei** | **1.0%** (`D0`) → **1.9%** (`D1`) → **0.9%** (`D6`), trend *p* = **0.44** (`500`-UMI thinned *p* = **0.26**) | **1.0%** (`D0`) → **4.2%** (`D6`) → **1.4%** (`D12`), trend *p* = **0.82** (`500`-UMI thinned *p* = **0.64**) |
| **Raw depth confounding (Spearman ρ)** | **ρ = 0.65** (`0.05–0.87` by cell type) → **−0.01** after spline residualization | **ρ = 0.44** (`0.04–0.83` by cell type) → **0.00** after spline residualization |
| **Authors' R refinement (`ref = D0`)** | SenCat **1.1% → 7.4%** (`D4`, AUC **0.85**) vs random genes **1.1% → 8.1%** (AUC **0.85–0.86**) | SenCat **1.1% → 20.0%** (`D6`, AUC **0.76**) vs random genes **1.1% → 15.8%** (AUC **0.75–0.77**) |
| **Mirror-reference circularity check** | `ref = D6` flips `D0` to **5.6%** and `D1` to **11.8%** (`D6` forced to **1.0%**) | `ref = D12` makes `D12` lowest (**1.0%**) and shifts calls to `D4`/`D6` (**15.4% / 13.1%**) |
| **Bioconductor vs Python AUCell** | Pearson **r = 0.98**, **99.3%** identical binary calls (`n = 98,852`) | Pearson **r = 0.96**, **98.9%** identical binary calls (`n = 161,832`) |

Non-detection of a score trend does not prove senescent cells are absent; resolving senescence from acute DNA-damage stress requires orthogonal assays and run-balanced late designs. [Lung summary](results/summary.json) · [Kidney report](results_kidney/README.md) · [Limitations](docs/LIMITATIONS.md)

<details>
<summary>View label-supervised R workflow specificity checks (SenCat vs random gene lists &amp; mirror reference)</summary>

![Lung R workflow circularity audit](figures/sen_authors_workflow.png)
![Kidney R workflow circularity audit](figures_kidney/sen_authors_workflow.png)

</details>

## 30-Second Verification Quickstart

Run the offline verification suite against the committed summary JSONs, primary TSV tables, SHA-256 Zenodo code receipts, and public-hygiene rules:

```bash
git clone https://github.com/NingyuSUN/sencat-snrnaseq.git
cd sencat-snrnaseq
python -m pip install pytest ruff pyyaml numpy pandas scipy matplotlib
python tools/check_public_hygiene.py
ruff check .
pytest -q
```

To rerun the full GEO single-nucleus and Zenodo R pipelines from scratch (`SC_TISSUE=lung` by default; `SC_TISSUE=kidney` for kidney):

```bash
bash code/00_setup_env.sh
bash code/01_download_geo_lung.sh && bash code/01b_download_geo_kidney.sh
bash code/02e_fetch_zenodo_code.sh && bash code/02f_unpack_zenodo.sh && bash code/03_fetch_genesets.sh
bash code/run_steps.sh 04_prepare_signatures.py 10_qc.py 11_qc_plots.py 20_integrate_cluster.py 21_cluster_report.py 30_annotate.py 31_marker_evidence.py 40_pseudobulk_deg.py 50_senescence_scores.py 55_refinement_circularity_check.py 60_figures_atlas.py 61_figures_deg.py 62_figures_senescence.py 63_figures_timecourse.py
bash code/run_steps.sh 90_setup_r_env.sh 91_export_for_r.py 93b_run_authors_workflow_parallel.sh 95_r_check_summary.py
bash code/run_steps.sh 70_summary_numbers.py
```

Full step-by-step execution flags, memory footprints, and parallel R commands are documented in [code/README.md](code/README.md).

## Why Label-Supervised Signature Refinement Fails Null Controls

The published in vivo workflow filters out genes higher in `D0`, trains an elastic-net classifier (`alpha = 0.8`) to separate `D0` (`0`) from post-treatment nuclei (`1`), scores the top positive-coefficient genes with AUCell, and calls nuclei above the `99th` percentile of `D0` "senescent":

1. **Same-data feature selection and thresholding.** Using the `D0` vs non-`D0` label to select genes guarantees that any batch, sequencing-run, or depth difference between `D0` and later libraries inflates post-`D0` scores relative to the `D0` 99th-percentile cutoff.
2. **Indistinguishable from detection-matched random genes.** Replacing `SenCat_ML_all` with 5 random non-senescence gene sets matched on detection rate yields the same cross-validated AUC (**0.85–0.86** vs **0.85** in lung; **0.75–0.77** vs **0.76** in kidney) and comparable post-treatment call rates (**8.1%** vs **7.4%** at lung `D4`; **15.8%** vs **20.0%** at kidney `D6`).
3. **Reference inversion reverses time.** Setting the latest day (`D6` in lung, `D12` in kidney) as the negative reference forces that day to **~1.0%** and shifts "senescent" calls onto earlier time points (`D1` **11.8%** in lung; `D4` **15.4%** in kidney).

## Analytical Controls

- **Library as the unit of inference.** Pool counts within `library × cell type` before `PyDESeq2` and pre-ranked GSEA, using frozen `Leiden 1.0` cluster assignments (`ARI = 1.0000`) and ontology-grounded marker verification. [Pipeline scripts](code/README.md)
- **Three-way depth normalization.** Control for up to `7.6×` median-UMI differences across libraries via DESeq2 size factors, within-cell-type cubic spline residualization (plus within-library fixed-effect curves), and hypergeometric thinning to `500` UMI per nucleus. [Scoring module](code/scoring.py)
- **Dual R and Python circularity falsification.** Execute the unmodified Zenodo `02_senescence_classification.R` workflow (SHA-256 verified) and an independent Python reimplementation across random gene sets, mirror late-day references, and permuted reference libraries. [Lung R summary](results/r_check/summary.json) · [Kidney R summary](results_kidney/r_check/summary.json)
- **Pinned provenance & claim verification.** Recompute reported metrics directly from primary tables (`v1`) and verify table rows, Cell Ontology terms, and verbatim manuscript quotations offline (`v2–v4`). [Validation suite](validation/v1_recompute_slide_numbers.py)

## Repository Layout

| Path | Contents |
|---|---|
| [`code/`](code/) | Numbered Python (`00–80`) & R (`90–95`) steps, `scoring.py`, frozen clusterings, conda/R locks |
| [`results/`](results/), [`figures/`](figures/) | Lung (`D0–D6`) `summary.json`, QC/DEG/GSEA/senescence tables, Zenodo R audit, and 20 figures |
| [`results_kidney/`](results_kidney/), [`figures_kidney/`](figures_kidney/) | Kidney (`D0–D12`) report, `summary.json`, result tables, Zenodo R audit, and 20 figures |
| [`validation/`](validation/) | Independent table recomputation (`v1`) and pinned claim, ontology & quote checks (`v2–v4`) |
| [`tools/`](tools/), [`tests/`](tests/) | Public-hygiene guard (`check_public_hygiene.py`) and offline `pytest` contract suite |

## Documentation & Artifacts

| Resource | Entry point |
|---|---|
| End-to-end execution & script map | [Pipeline & environment guide](code/README.md) · [Conda lock](code/environment.explicit.txt) · [R lock](code/environment.r.txt) |
| Lung time course (`D0–D6`) | [Summary JSON](results/summary.json) · [Zenodo R audit](results/r_check/summary.json) · [Figures (`20 PNGs`)](figures/) |
| Kidney time course (`D0–D12`) | [Kidney report](results_kidney/README.md) · [Summary JSON](results_kidney/summary.json) · [Figures (`20 PNGs`)](figures_kidney/) |
| Provenance & claim validation | [Independent recomputation](validation/v1_recompute_slide_numbers.py) · [Claim audit](validation/slide_claims_summary.tsv) · [Cell Ontology audit](validation/celltype_summary.tsv) |
| Methodological caveats | [Sequencing runs, depth confounding, ambient RNA & scope](docs/LIMITATIONS.md) |
| Citation & licensing | [CITATION.cff](CITATION.cff) · [MIT License](LICENSE) |

Project code is released under the [MIT License](LICENSE). Source datasets ([GSE302792](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302792)) and third-party reference code ([Zenodo 19203645](reference/zenodo/receipt.tsv)) retain their original terms. Maintained by Ningyu Sun.
