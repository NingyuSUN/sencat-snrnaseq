# GSE302792 doxorubicin 投与マウス肺・腎 snRNA-seq 解析コード

SenCat 論文（Anerillas et al., Mol Cell 2026, PMID 42276073）の
「doxo-treated mice snRNA-seq data」（GEO GSE302792）のうち **肺 15 ライブラリ**（D0, D1, D2, D4, D6 × 3）および **腎臓 18 ライブラリ**（D0, D1, D2, D4, D6, D12 × 3）を解析する。

解析は Python 3.11（scanpy / harmonypy / PyDESeq2 / gseapy）。原著の R コードを実行する検証だけ R 4.4 を使う。
全工程をスクリプト化しており、以下の手順で入力の取得から図・要約統計の生成まで再現できる（入力・結果・図は `<project>/data`, `reference`, `results`, `figures` に作られる）。

## 同梱物

| 場所 | 内容 |
|---|---|
| `README.md` | 本ファイル |
| `code/` | 解析スクリプト、環境の記録、凍結したクラスタ割当 |
| `results/` | 肺の結果要約表（`summary.json`、QC・細胞種・DEG・GSEA・老化スコアの集計表） |
| `results/r_check/` | 原著 R コードの実行結果の要約（`summary.json`、ライブラリ別の判定割合、実行した著者ファイルの `SHA256SUMS`、精錬後の遺伝子 list、`sessionInfo`） |
| `results_kidney/` | 腎臓（`SC_TISSUE=kidney`）の結果要約表および `r_check/` |

## 実行手順

```bash
bash code/00_setup_env.sh                      # conda 環境 → ~/envs/sencat_sc（同梱の environment.explicit.txt から同じ版・build で再構築）
bash code/01_download_geo_lung.sh              # GEO から肺 15 サンプルの filtered matrix（receipt 付き）
bash code/02_fetch_paper.sh; bash code/02b_fetch_paper_pmc.sh   # 論文の書誌情報と全文 XML（PMC の無料公開分。読むためだけに使う）
bash code/02e_fetch_zenodo_code.sh; bash code/02f_unpack_zenodo.sh   # 著者の公開コードと遺伝子 list（Zenodo）
bash code/03_fetch_genesets.sh                 # MSigDB mouse Hallmark
bash code/run_steps.sh 04_prepare_signatures.py 10_qc.py 11_qc_plots.py 20_integrate_cluster.py 21_cluster_report.py \
     30_annotate.py 31_marker_evidence.py 40_pseudobulk_deg.py 50_senescence_scores.py 55_refinement_circularity_check.py \
     60_figures_atlas.py 61_figures_deg.py 62_figures_senescence.py 63_figures_timecourse.py
# 原著の R コード（Zenodo の 02_senescence_classification.R）を無改変で本解析のデータに実行する検証
# （93b は内部で 92_build_seurat.R と 94_r_unrefined_aucell.R も実行する）
bash code/run_steps.sh 90_setup_r_env.sh 91_export_for_r.py 93b_run_authors_workflow_parallel.sh 95_r_check_summary.py
bash code/run_steps.sh 70_summary_numbers.py   # スライド用の数値を results/summary.json に集約
SC_ENV=/path/to/slide_env bash code/run.sh 80_build_slides.py   # スライド生成
```

- `run.sh` は 1 ステップを実行して `logs/<step>.log` と実行時間・最大メモリ（`.time`）を残す。`run_steps.sh` は複数ステップを順に実行し、
  失敗した時点で停止する（進捗は `logs/pipeline.status`）。どちらも GNU time（`/usr/bin/time`）を使う。
- スライド生成（`80_build_slides.py`）は解析環境とは別の Python 環境で行った：pandas と python-pptx 1.0.2（Pillow・lxml を伴う）があればよい
  （例：`python3 -m venv slide_env && slide_env/bin/pip install pandas python-pptx==1.0.2`）。`SC_ENV` でその環境を指定する。
- `22_freeze_clustering.py` は実行手順に含めない。Leiden のクラスタ番号は実行ごとに変わりうるため、注釈に用いた割当を
  `code/frozen/cluster_assignments.tsv.gz` に凍結して同梱しており、`30_annotate.py` は常にこれを使う（新しいクラスタリングを採用して
  `annotation.py` を書き直すときだけ 22 を実行する）。
- 計算資源の目安：36 core / 31 GB の Linux サーバーで Python の全工程 約 40 分（8 GB メモリでは統合ステップが不足する）。
  原著 R コードの検証は 1 回あたり約 11 分（cv.glmnet を 10 並列）・約 10 GB で、11 回を 2 並列で回して約 1.5 時間。
  本リポジトリの実行結果では、最初の 2 回（`sencat_refD0`, `random1_refD0`）だけ cv.glmnet を逐次実行（`93_run_authors_workflow.sh`、各約 24 分）しており、
  残り 9 回が上の並列設定である（fold の割当は並列化の前に決まるので結果は同じ）。

## 腎臓（D0–D12）

同じパイプラインで腎臓 18 ライブラリ（D0, D1, D2, D4, D6, D12 × 3、GSM9111294–GSM9111311）も解析できる。
全ステップに環境変数 `SC_TISSUE=kidney` を付けて実行する（既定は `lung` で、肺の出力先は変わらない）。

```bash
bash code/01b_download_geo_kidney.sh           # 腎臓 18 サンプルの filtered matrix（receipt は肺と同じファイルに追記）
SC_TISSUE=kidney bash code/run_steps.sh 04_prepare_signatures.py 10_qc.py 11_qc_plots.py 20_integrate_cluster.py 21_cluster_report.py \
     30_annotate.py 31_marker_evidence.py 40_pseudobulk_deg.py 50_senescence_scores.py 55_refinement_circularity_check.py \
     60_figures_atlas.py 61_figures_deg.py 62_figures_senescence.py 63_figures_timecourse.py
SC_TISSUE=kidney JOBS=4 GLMNET_WORKERS=6 bash code/run_steps.sh 91_export_for_r.py 93_run_authors_workflow.sh 95_r_check_summary.py 70_summary_numbers.py
```

- 出力は `results_kidney/`, `figures_kidney/`, `logs_kidney/`。凍結したクラスタ割当は `code/frozen/kidney/`、
  クラスタ → 細胞種の対応と根拠は `annotation_kidney.py`、マーカーパネルは `markers_kidney.py`。
- 最終時点は D12（`common.py` の `LATE_DAY`）。除外ライブラリはない（`EXCLUDED_LIBRARIES`）。
- 結果の要約は `results_kidney/README.md`。

## ファイル構成（`code/`）

| ファイル | 内容 |
|---|---|
| `common.py` | パス、複数ステップで共有する解析パラメータ、サンプルシート（GEO SOFT から生成）、作図設定、one-vs-rest マーカー検定 `rank_markers` |
| `00_setup_env.sh` / `environment.explicit.txt` / `environment.yml` | 解析環境の構築と、使用した conda 環境の記録（全パッケージの版と build）。同梱の一覧から再構築できることを確認済み |
| `01`–`03_*.sh` / `02c_paper_xml_to_text.py` | 入力の取得（GEO 行列、論文、著者コード、MSigDB）。取得ごとに URL・HTTP status・bytes・sha256・時刻を receipt に記録し、200 以外は停止する。`02c` は論文 XML を読むためのテキストに変換するだけで、解析には使わない |
| `04_prepare_signatures.py` | 老化シグネチャー・Hallmark・p53 標的セットを `results/signatures.json` にまとめる |
| `10_qc.py` / `11_qc_plots.py` | ライブラリ別の深度適応型 QC（MAD）、Scrublet、QC 図 |
| `20_integrate_cluster.py` | log 正規化 → HVG 3,000 → PCA → Harmony（ライブラリ単位）→ UMAP / Leiden |
| `21_cluster_report.py` / `markers.py` | クラスタごとのマーカー・既知マーカーパネルの報告書（注釈の根拠） |
| `22_freeze_clustering.py` / `frozen/cluster_assignments.tsv.gz` | 注釈に用いたクラスタ割当の凍結（上記） |
| `annotation.py` / `30_annotate.py` | クラスタ → 細胞種の対応（根拠遺伝子を明記）、低品質クラスタの除外、組成の検定 |
| `31_marker_evidence.py` | 注釈の根拠として挙げた既知マーカーを 1 遺伝子ずつ検定した統計表（スライド補足 2 の出典） |
| `40_pseudobulk_deg.py` | ライブラリ × 細胞種の pseudobulk、PyDESeq2（各時点 vs D0）、pre-ranked GSEA |
| `scoring.py` / `50_senescence_scores.py` | AUCell 型スコア、深度補正、D0 参照による判定、感度分析（thinning、ゼロカウントの扱い、ライブラリ内深度補正、D0 ライブラリの leave-one-out） |
| `55_refinement_circularity_check.py` | 原著の「ラベル監督型シグネチャー精錬」の論理を再実装（近似）し、ランダム遺伝子・参照入替・未使用ライブラリで検証 |
| `60`–`63_figures_*.py` | 図の生成（`61` は図の元になる表も書き出す） |
| `70_summary_numbers.py` | スライドで引用する数値を `results/summary.json` に集約 |
| `80_build_slides.py` / `pptx_helpers.py` | 発表スライドの生成 |
| `90_setup_r_env.sh` / `environment.r.txt` | 原著コード実行用の R 環境（R 4.4 / Seurat 5 / glmnet / AUCell / mgcv ほか）と、使用した環境の記録 |
| `91_export_for_r.py` / `92_build_seurat.R` | カウント行列とメタデータの書き出し、ランダム遺伝子 list と参照ライブラリの置換の生成、Seurat オブジェクト化 |
| `93_run_authors_workflow.sh` / `93b_run_authors_workflow_parallel.sh` / `r_run_authors_02.R` / `r_make_config.R` | 原著の `02_senescence_classification.R` を無改変で実行（SenCat list、ランダム遺伝子 5 通り、参照 D6、参照ライブラリの置換 3 通り、粗い Leiden クラスタ） |
| `94_r_unrefined_aucell.R` / `95_r_check_summary.py` | 精錬なしの list を Bioconductor AUCell + 原著の GAM・閾値で評価、Python 実装との比較、集計と図 |
| `dev_ari_between_runs.py` / `dev_compare_runs.py` | 独立 2 回のクラスタリングの比較（ARI・細胞種ラベルの一致率）。開発中に 1 度だけ行った確認で、実行手順には含まれず、同梱物だけでは再実行できない（1 回目の完全な実行結果を退避しておく必要がある）。出力は `results/cluster/ari_between_runs.txt`, `comparison_between_runs.txt` |
| `run.sh` / `run_steps.sh` | 実行ラッパー |

## 解析上の主な判断

- **統計単位はライブラリ**（3 匹プール、n = 2–3 / 時点）。時点間の比較は pseudobulk とライブラリ平均で検定する。
  核を単位とする検定は、クラスタ・細胞種のマーカー遺伝子の順位付け（`rank_markers`）にのみ用いる。
- **D1 replicate 3（GSM9111317）は除外**：UMI 中央値 264、36% の核が 200 遺伝子未満（原著も D1 の 1 replicate を除外）。
- **深度の扱い**：ライブラリ間で UMI 中央値が最大 7.6 倍（解析した 14 ライブラリでは 4.9 倍）異なるため、(i) DESeq2 の size factor、
  (ii) 細胞種内のスプライン回帰残差、(iii) 500 UMI 以上の核を 500 UMI に thinning（500 UMI 未満の核はこの感度分析から外れる）、
  の 3 通りで深度の影響を制御した。
- **シーケンスラン**：D0・D1 と D2–D6 は別のランで、D2–D6 vs D0 の対比はラン差を含む。同一ラン内の対比は D1 vs D0 のみ。
- **老化シグネチャーは公開 list をそのまま使用**：条件ラベル（D0 か否か）を用いた精錬は行わない。精錬の影響は `55_…` と 90–95 で別途検証した。
  `p53_targets_core`（24 遺伝子）だけは文献知識から本解析で事前に定義したセットである（`04_prepare_signatures.py`）。
- **単一核スコアは AUCell の考え方を本解析で実装したもの**（`scoring.py`）。ゼロカウント遺伝子は AUCell と同じく検出遺伝子の下位に
  無作為に並ぶものとして期待値で扱う（`zeros="ignore"` との比較を出力）。Bioconductor AUCell との核ごとの比較は `94_…` / `95_…` で行い、
  `results/r_check/summary.json` の `aucell_r_vs_python` に記録している。
- **原著手法の検証は 2 系統**：(i) 原著の R スクリプトそのもの（`reference/zenodo/…/02_senescence_classification.R`。実行したコピーの sha256 を
  `results/r_check/authors_code/SHA256SUMS` に記録）を `r_run_authors_02.R` から source して実行する（ステップ 90–95）。設定は著者の
  `config_doxo_example.yaml` のままで、変えるのは参照条件・遺伝子 list・メタデータ列名のみ。計算上の変更は 3 点：AUCell を 5,000 核ごとに
  実行すること（核ごとに独立な計算なので同じ量。全核一括は 31 GB に収まらない）、巨大な Seurat オブジェクトの saveRDS を省くこと、
  cv.glmnet の fold を並列に回すこと。入力は本解析の QC 済みオブジェクト、「クラスタ」は本解析の細胞種（原著は Leiden 0.2）なので、
  原著の図の数値の再現ではない。粗い Leiden クラスタ（解像度 0.3）を使う 1 回は、凍結していない現在の実行のクラスタを使っている。
  (ii) `55_…` は同じ論理を独立に書いた Python 再実装で、elastic net のソルバー・罰則の探索・交差検証、事前フィルタの検定、深度補正が異なる
  （相違点はスクリプト冒頭に列挙）。未使用ライブラリでの評価はこちらでのみ行っている。両者の結果は一致した。
- **公開データは filtered matrix のみ**のため SoupX / CellBender による ambient RNA 補正は行っていない（DecontX は未実施）。
  「別の細胞種の top-100 マーカーである DEG」を集計し、ambient と区別できない変化の上限の目安としている。
- scanpy の Wilcoxon 検定は 12 万核規模では 30 分以上かかるため、マーカー検定は疎行列の群別総和から計算する Welch t 検定で代替した。
- pseudobulk の事前フィルタは「10 カウント以上のライブラリが 2 以上」（最小群 D1 の n = 2 に合わせた）。
- 最新版の scanpy / scipy / umap-learn / numba の組合せは互換性の問題（kNN グラフ・UMAP）があったため、動作確認済みの組合せを使っている。
- **スライドの数値**：主要な結果数値は `results/summary.json` と結果表から挿入する。手で書いた記述（どの細胞種か、方向、スピーカーノートの一部）のうち
  結果に依存するものは、`80_build_slides.py` 冒頭の assert で生成のたびに照合する。「独立 2 回のクラスタリングの ARI・一致率」は上記の
  一度きりの比較に由来し、その出力ファイルが無い場合スライドには載らない。

## 入力データと出典

- GEO GSE302792（GSM9111312–GSM9111326, 肺）：`data/geo/download_receipt.tsv` に
  URL・HTTP status・bytes・sha256・取得時刻。
- 論文全文：PMC13267859（NCBI E-utilities）。著者原稿でありオープンライセンスではないため、全文ファイルは本リポジトリに同梱していない。`code/02b_fetch_paper_pmc.sh` で取得でき、SHA-256 は `reference/papers/PMID42276073/receipt.tsv` に記録してある。
- 著者コード・遺伝子 list：Zenodo 10.5281/zenodo.19203645（snRNA-seq のコードとシグネチャー。解析に使用）。
  10.5281/zenodo.20008425（ML マーカーのワークフロー）と 10.5281/zenodo.19204600（プロテオミクスのコード）は内容の確認のために取得しただけで、解析には使っていない。
- MSigDB mouse Hallmark v2024.1.Mm。

## 生成 AI の利用

コード作成・図表作成・スライド作成に生成 AI を利用した。公開前に、記載数値を一次結果表から独立に再計算して照合し（`validation/`）、
複数モデルによる批判的レビューを経て解析・文書に反映した。
