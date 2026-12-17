<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="SenCat snRNA-seq specificity audit on GSE302792 mouse lung and kidney time courses: 0/76 lung and 1/103 kidney SenCat GSEA contrasts positive versus 35/60 lung and 65/85 kidney p53-core GSEA hits, while random gene sets reproduce label-supervised R refinement calls." />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/sencat-snrnaseq/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/sencat-snrnaseq/ci.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="CI checks" /></a>
  <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302792"><img src="https://img.shields.io/badge/GEO-GSE302792-197A56?labelColor=03522D&amp;style=flat-square" alt="GEO GSE302792" /></a>
  <a href="reference/zenodo/receipt.tsv"><img src="https://img.shields.io/badge/Zenodo_R-SHA--256-03522D?labelColor=03522D&amp;style=flat-square" alt="Zenodo R SHA-256 verified" /></a>
  <a href="code/README.md"><img src="https://img.shields.io/badge/Python_3.11-R_4.4-197A56?labelColor=03522D&amp;style=flat-square" alt="Python 3.11 and R 4.4" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-212427?labelColor=03522D&amp;style=flat-square" alt="MIT code license" /></a>
</p>

<p align="center">
  <a href="#headline-findings">Findings</a> · <a href="#30-second-verification-quickstart">Quickstart</a> · <a href="#how-the-audit-works">How It Works</a> · <a href="results/summary.json">Lung JSON</a> · <a href="results_kidney/README.md">Kidney Report</a> · <a href="docs/LIMITATIONS.md">Limitations</a>
</p>

Depth-controlled reanalysis of **33 single-nucleus RNA-seq libraries** (**98,852 lung** and **161,832 kidney** QC-retained nuclei across 43 cell types) from doxorubicin-treated mice in [GSE302792](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302792) (Anerillas et al., *Molecular Cell* 2026, PMID 42276073). Across both organs, **acute p53 transcriptional activation is robust** (**35/60** lung and **65/85** kidney pseudobulk GSEA contrasts positive), whereas the published **SenCat** signature shows **no consistent time-course accumulation** (**0/76** lung and **1/103** kidney contrasts positive) and `D0`-supervised R refinement is matched by detection-matched random gene sets.

## Headline Findings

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

Non-detection of a score trend does not prove senescent cells are absent; separating senescence from acute DNA-damage stress and run confounding requires orthogonal assays and run-balanced late designs ([docs/LIMITATIONS.md](docs/LIMITATIONS.md)).

<details>
<summary>View label-supervised R workflow specificity checks (SenCat vs random gene lists &amp; mirror reference)</summary>

![Lung R workflow circularity audit](figures/sen_authors_workflow.png)
![Kidney R workflow circularity audit](figures_kidney/sen_authors_workflow.png)

</details>

## 30-Second Verification Quickstart

Verify all committed summary JSONs, primary TSV tables, SHA-256 Zenodo R scripts, and public-hygiene contracts on CPU with no external downloads:

```bash
git clone https://github.com/NingyuSUN/sencat-snrnaseq.git && cd sencat-snrnaseq
python -m pip install pytest ruff pyyaml numpy pandas scipy matplotlib
python tools/check_public_hygiene.py && ruff check . && pytest -q
```

Expected output:

```text
Public hygiene passed (569 files checked, 0 findings).
All checks passed!
12 passed
```

<details>
<summary>Full from-scratch GEO single-nucleus &amp; Zenodo R pipeline rerun (<code>SC_TISSUE=lung</code> or <code>kidney</code>)</summary>

```bash
bash code/00_setup_env.sh
bash code/01_download_geo_lung.sh && bash code/01b_download_geo_kidney.sh
bash code/02e_fetch_zenodo_code.sh && bash code/02f_unpack_zenodo.sh && bash code/03_fetch_genesets.sh
bash code/run_steps.sh 04_prepare_signatures.py 10_qc.py 11_qc_plots.py 20_integrate_cluster.py 21_cluster_report.py 30_annotate.py 31_marker_evidence.py 40_pseudobulk_deg.py 50_senescence_scores.py 55_refinement_circularity_check.py 60_figures_atlas.py 61_figures_deg.py 62_figures_senescence.py 63_figures_timecourse.py
bash code/run_steps.sh 90_setup_r_env.sh 91_export_for_r.py 93b_run_authors_workflow_parallel.sh 95_r_check_summary.py
bash code/run_steps.sh 70_summary_numbers.py
```

Step-by-step flags, `SC_TISSUE=kidney` runs, and memory footprints are documented in [code/README.md](code/README.md).

</details>

## How the Audit Works

| Stage | Scripts &amp; Modules | Leak-Free &amp; Statistical Guarantee |
|---|---|---|
| **1. Library QC &amp; Frozen Atlas** | [`code/10_qc.py`](code/10_qc.py)–[`31_marker_evidence.py`](code/31_marker_evidence.py), [`code/frozen/`](code/frozen/) | Excludes low-complexity `D1_r3` (`264` median UMI), locks `Leiden 1.0` assignments (`ARI = 1.0000`), and verifies Cell Ontology markers across 43 types. |
| **2. Library Pseudobulk DESeq2 &amp; GSEA** | [`code/40_pseudobulk_deg.py`](code/40_pseudobulk_deg.py) | Treats the **sequencing library** (`library × cell type`)—not individual nuclei—as the unit of inference before `PyDESeq2` and pre-ranked `p53` / `SenCat` GSEA. |
| **3. 3-Way Depth Control** | [`code/scoring.py`](code/scoring.py), [`code/50_senescence_scores.py`](code/50_senescence_scores.py) | Removes up to `7.6×` median-UMI shifts via DESeq2 size factors, within-cell-type cubic spline + library fixed-effect residualization (`ρ → 0.00`), and `500`-UMI thinning. |
| **4. Dual R + Python Null Falsification** | [`code/55_refinement_circularity_check.py`](code/55_refinement_circularity_check.py), [`code/95_r_check_summary.py`](code/95_r_check_summary.py) | Executes SHA-256-pinned Zenodo `02_senescence_classification.R` and Python elastic-net (`α = 0.8`) across random gene sets, mirror late-day references, and permuted `D0` libraries. |
| **5. Primary-Table Provenance Audit** | [`validation/v1_recompute_slide_numbers.py`](validation/v1_recompute_slide_numbers.py), [`tests/`](tests/) | Recomputes headline metrics directly from primary TSVs (`v1`) and checks claim tables, Cell Ontology terms, and verbatim quotations offline (`v2–v4`). |

**Why `D0`-supervised signature refinement fails null controls:**
- **Same-data feature selection &amp; cutoff:** Filtering out `D0`-high genes, training an elastic-net classifier (`D0 = 0` vs post-`D0 = 1`), and thresholding at the `D0` 99th percentile guarantees that any library batch or UMI shift inflates post-`D0` calls.
- **Indistinguishable from random genes:** Five detection-matched random non-senescence gene sets yield the same CV AUC (`0.85–0.86` vs `0.85` lung; `0.75–0.77` vs `0.76` kidney) and comparable call rates (**8.1%** vs **7.4%** at lung `D4`; **15.8%** vs **20.0%** at kidney `D6`).
- **Mirror-reference time reversal:** Setting `D6` (lung) or `D12` (kidney) as the negative reference forces the latest day to `~1.0%` and shifts "senescent" calls onto earlier days (`D1` **11.8%** in lung; `D4` **15.4%** in kidney).

## Documentation &amp; Artifacts

| Resource | Entry point |
|---|---|
| Pipeline guide &amp; environment locks | [Execution &amp; script map](code/README.md) · [Python conda lock](code/environment.explicit.txt) · [R lock](code/environment.r.txt) |
| Lung time course (`D0–D6`) | [Summary JSON](results/summary.json) · [Zenodo R audit](results/r_check/summary.json) · [20 figures](figures/) |
| Kidney time course (`D0–D12`) | [Kidney report](results_kidney/README.md) · [Summary JSON](results_kidney/summary.json) · [Zenodo R audit](results_kidney/r_check/summary.json) · [20 figures](figures_kidney/) |
| Claim &amp; ontology verification | [Table recomputation (`v1`)](validation/v1_recompute_slide_numbers.py) · [Claim audit](validation/slide_claims_summary.tsv) · [Cell Ontology audit](validation/celltype_summary.tsv) |
| Methodological caveats &amp; citation | [Run confounding, depth &amp; ambient RNA (`docs/LIMITATIONS.md`)](docs/LIMITATIONS.md) · [CITATION.cff](CITATION.cff) · [MIT License](LICENSE) |

Research-only methodological reanalysis maintained by Ningyu Sun. Project code is licensed under [MIT](LICENSE); source data ([GSE302792](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302792)) and archived reference scripts ([Zenodo 19203645](reference/zenodo/receipt.tsv)) retain their original terms.
