#!/usr/bin/env python3
"""Step 80 - Build the presentation deck (PowerPoint, Japanese) from the figures and results/summary.json.

The main result numbers on the slides are read from results/summary.json or the result tables. Typed by hand
are the analysis parameters, software versions, qualitative statements (which cell types, which direction) and
part of the speaker notes; the typed statements that depend on results are checked by the assertions below, so
the build stops if a re-run no longer supports them.
Output: slides/GSE302792_lung_snRNAseq_SUN_NINGYU.pptx
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN

from pptx_helpers import (ACCENT, BLACK, GREY, LIGHT, NAVY, WHITE, base_slide, bullets, new_deck, notes, picture, rect,
                          table, textbox)

ROOT = Path(__file__).resolve().parents[1]
FIG, RES = ROOT / "figures", ROOT / "results"
S = json.loads((RES / "summary.json").read_text())
qc = pd.read_csv(RES / "qc" / "sample_qc_summary.tsv", sep="\t")
Q, A, D, G, SEN, RC = S["qc"], S["annotation"], S["deg"], S["gsea"], S["senescence"], S["refinement_check"]
SECTION = "GSE302792 doxorubicin 投与マウス肺 snRNA-seq 再解析｜SUN NINGYU"
prs = new_deck()
page = [0]


def slide(title, subtitle=None):
    page[0] += 1
    return base_slide(prs, title, subtitle, page=page[0], section=SECTION)


def key(s, text, y=6.42, h=0.6):
    """Take-home bar at the bottom of a slide."""
    rect(s, 0.45, y, 12.43, h, fill=NAVY)
    textbox(s, 0.6, y, 12.1, h, [text], size=13.5, bold=True, color=WHITE, anchor=MSO_ANCHOR.MIDDLE)


def B(t):
    return (t, dict(bold=True))


tot = D["total_by_contrast"]
ndeg = {c: tot[c]["up"] + tot[c]["down"] for c in tot}
psl = SEN["pct_sen_like_by_day"]
ref_sen = RC["SenCat ML all (ref = D0) | refined (label-supervised)"]   # Python re-implementation (step 55)
th = SEN["thinned"]
comp = A["composition"]
TWO_RUNS = A.get("two_run_comparison")   # one-off comparison of two clustering runs; None if it has not been made
PCT_DROPPED = 100 * A["n_dropped"] / Q["n_after_sample_exclusion"]
N_LIB, N_LIB_AN = Q["n_libraries"], Q["n_libraries_analysed"]
ho_sen, ho_rnd = RC["held_out_libraries"]["SenCat ML all (ref = D0)"], RC["held_out_libraries"]["random"]
loo = [v["held_out"] for v in SEN["d0_leave_one_out"].values()]          # D0 libraries that did not set their own threshold
LOO_RANGE = f"{min(loo):.1f}–{max(loo):.1f}%"
DEPTH_ALL = Q["median_umi_max"] / Q["median_umi_min"]
DEPTH_AN = Q["analysed_median_umi_max"] / Q["analysed_median_umi_min"]
trl = SEN["signature_trend_within_library_depth"]
thc = SEN["thinned_pct_called_by_day"]
# original authors' R workflow run on this object (steps 90-95)
RK = S["r_check"]
assert RK, "results/r_check/summary.json is missing: run steps 90-95 and 70_summary_numbers.py first"
rk_sen, rk_rnd, rk_mir = RK["by_day"]["sencat_refD0"], RK["by_day"]["random"], RK["by_day"]["sencat_refD6_mirror"]
rk_l03 = RK["by_day"].get("sencat_refD0_leiden03")
un_sen, un_rnd = RK["unrefined_r"]["SenCat_ML_all"], RK["unrefined_r"]["random_mean"]
RG, CMP = RK["refined_genes"], RK["aucell_r_vs_python"]


def pv(x):
    """p value for the slides: two decimals from 0.095, three from 0.001, four from 0.0001, else 1e-N."""
    return f"{x:.2f}" if x >= 0.095 else (f"{x:.3f}" if x >= 0.001 else (f"{x:.4f}" if x >= 0.0001 else f"{x:.0e}"))


def frac(gene, contrast):
    """'18/18' -> positive log2FC / tested cell types."""
    return D[gene]["n_up_by_contrast"][contrast + "_vs_D0"]


def nsig(gene, contrast):
    return D[gene]["n_sig_up_by_contrast"][contrast + "_vs_D0"]


# ---- typed statements on the slides that depend on results: stop the build if they no longer hold ----
_C4 = ["D1_vs_D0", "D2_vs_D0", "D4_vs_D0", "D6_vs_D0"]
assert (N_LIB, N_LIB_AN, A["n_cell_types"], len(A["dropped"])) == (15, 14, 21, 3), "library / cell-type / dropped-cluster counts"
assert all(D[g]["n_tested"] == 0 for g in ("Cdkn2a", "Il6", "Ccl2")), "slides 17 / 22: Cdkn2a, Il6, Ccl2 not testable"
assert all(D[g]["n_cell_types_tested"] == 1 and D[g]["max_lfc"]["cell_type"] == "Alveolar macrophage" for g in ("Mki67", "Top2a")), \
    "slides 17 / 22: Mki67 and Top2a testable in alveolar macrophages only"
assert all(v < 2 for v in psl.values()), "slide 14: called nuclei below 2 % at every time point"
assert min(loo) <= min(psl[d] for d in ("D1", "D2", "D4", "D6")) and max(psl[d] for d in ("D1", "D2", "D4", "D6")) <= max(loo), \
    "slide 14: treated days inside the range of the left-out D0 libraries"
assert all(comp[c]["trend_p"] < 0.05 for c in ("AT1", "Club", "Pericyte", "Smooth muscle", "Hhip+ myofibroblast")), "slide 10: trends"
assert all(v["trend_fdr"] > 0.05 for v in comp.values()), "slide 10: no composition trend survives FDR"
assert G["p53_targets_core"]["n_neg_sig"] == 0 and G["SenCat_ML_all"]["n_pos_sig"] == 0, "slides 2 / 13"
assert all(G[t]["by_contrast"][c]["pos_sig"] <= 1 for t in ("HALLMARK_P53_PATHWAY", "HALLMARK_INTERFERON_ALPHA_RESPONSE") for c in _C4[1:]), \
    "slide 13: Hallmark p53 / IFN-alpha significant at D1 only"
assert G["SenMayo"]["n_pos_sig"] == G["SenMayo"]["by_contrast"]["D1_vs_D0"]["pos_sig"], "slide 13: SenMayo positive at D1 only"
assert sorted(G["p53_core_sig_all_tested_days"]) == ["AT1", "Alveolar macrophage", "aCap EC", "gCap EC"], "slide 17 notes: cell types"
assert D["Eda2r"]["max_lfc"]["cell_type"] == D["Gdf15"]["max_lfc"]["cell_type"] == "aCap EC", "slides 12 / 17: aCap EC has the largest induction"
assert ndeg["D1_vs_D0"] > 2 * ndeg["D4_vs_D0"] and ndeg["D4_vs_D0"] > ndeg["D2_vs_D0"] < ndeg["D6_vs_D0"], "slide 11: order of DEG counts"

# ------------------------------------------------------------------ 1 title
page[0] += 1
s = prs.slides.add_slide(prs.slide_layouts[6])
rect(s, 0, 0, 13.333, 7.5, fill=NAVY)
rect(s, 0.6, 3.52, 1.6, 0.06, fill=ACCENT)
textbox(s, 0.6, 1.45, 12.2, 2.0, ["Doxorubicin 投与マウス肺 snRNA-seq の時系列解析",
                                  ("― SenCat (Anerillas et al., 2026) GSE302792 の再解析と「老化細胞検出」の検証 ―", dict(size=20, bold=False))],
        size=34, bold=True, color=WHITE, anchor=MSO_ANCHOR.BOTTOM)
textbox(s, 0.6, 3.8, 12, 1.4, ["GSE302792 再解析・老化スコア特異性検証", "SUN NINGYU"], size=18, color=WHITE)
textbox(s, 0.6, 6.6, 12.2, 0.5, [f"解析コード: Python (scanpy / harmonypy / PyDESeq2 / gseapy) + R（原著コードの実行）｜対象: 肺 {N_LIB} ライブラリ（D0, D1, D2, D4, D6）"], size=12, color=WHITE)
notes(s, "本日は SenCat 論文の doxorubicin 投与マウス snRNA-seq データのうち、肺のデータを解析した結果をご報告します。"
         "基本統計量と QC、クラスタリングと細胞種分類、時系列の DEG 解析、そして論文の主題である老化細胞の検出について、原著手法の検証も含めてお話しします。")

# ------------------------------------------------------------------ 2 summary
s = slide("結論：D6 までに頑健に検出されるのは p53 応答 ― SenCat スコアの一貫した上昇は検出されない")
items = [
    ("1", "データの質", f"{N_LIB} ライブラリ・{Q['n_barcodes']:,} 核 → QC 後 {A['n_nuclei']:,} 核・{A['n_cell_types']} 細胞種。"
          f"UMI 中央値は {Q['median_umi_min']:.0f}–{Q['median_umi_max']:,.0f}（{DEPTH_ALL:.1f} 倍。解析した {N_LIB_AN} 本では {DEPTH_AN:.1f} 倍）で時点と部分的に交絡。"
          "D2–D6 は D0 と別のシーケンスラン → 深度に頑健な設計にし、同一ランの D1 を最も重視"),
    ("2", "頑健なシグナル", f"p53 標的遺伝子（Cdkn1a, Eda2r, Ccng1, Aen, Trp53inp1）が D1 に正方向（Cdkn1a は検定可能な {frac('Cdkn1a', 'D1')} 細胞種で正、うち有意 {nsig('Cdkn1a', 'D1')}）。"
          f"p53 標的 24 遺伝子（本解析で定義）の GSEA は {G['p53_targets_core']['n_pos_sig']}/{G['p53_targets_core']['n']} 検定で有意に正、"
          f"{len(G['p53_core_sig_all_tested_days'])} 細胞種では全時点で有意"),
    ("3", "老化シグネチャー", f"SenCat ML all は pseudobulk GSEA で有意に正 {G['SenCat_ML_all']['n_pos_sig']}/{G['SenCat_ML_all']['n']}、深度補正後のスコア陽性核は "
          f"D0 {psl['D0']:.1f}% → D1 {psl['D1']:.1f}% → D6 {psl['D6']:.1f}%（閾値計算から外した D0 ライブラリ自身が {LOO_RANGE}）。"
          f"SenePy など一部は D1 に一過性に正（{G['SenePy']['by_contrast']['D1_vs_D0']['pos_sig']}/{G['SenePy']['by_contrast']['D1_vs_D0']['n']}）、D2 以降は負が優勢"),
    ("4", "原著手法の検証", f"原著の R コードをそのまま実行すると SenCat list で D0 {rk_sen['D0']:.1f}% → D4 {rk_sen['D4']:.1f}% の「増加」が出るが、"
          f"老化と無関係なランダム遺伝子でも同程度（{rk_rnd['D0']:.1f}% → {rk_rnd['D4']:.1f}%）→ 時点ラベルで list を精錬するこの読み出しは、老化に特異的とは言えない"),
]
y = 1.25
for num, head, body in items:
    rect(s, 0.45, y, 12.43, 1.1, fill=LIGHT)
    rect(s, 0.45, y, 0.09, 1.1, fill=ACCENT)
    textbox(s, 0.7, y, 0.6, 1.1, [num], size=30, bold=True, color=NAVY, anchor=MSO_ANCHOR.MIDDLE)
    textbox(s, 1.35, y + 0.05, 2.1, 1.0, [head], size=16, bold=True, color=NAVY, anchor=MSO_ANCHOR.MIDDLE)
    textbox(s, 3.45, y + 0.05, 9.3, 1.0, [body], size=12, anchor=MSO_ANCHOR.MIDDLE)
    y += 1.22
key(s, "示唆：D6 までの肺で確実に言えるのは p53 応答の誘導。老化細胞の同定には、条件ラベルに依存しない指標・後期時点・直交検証が必要", y=6.2, h=0.7)
notes(s, "最初に結論です。1 点目、データはライブラリ間で深度が大きく異なり、時点と部分的に交絡していました。また D2 以降は D0 と別のシーケンスランです。そのため解析全体を深度に頑健な設計にし、D0 と同じランの D1 の結果を最も重視しています。"
         "2 点目、頑健に検出できたのは p53 標的遺伝子の誘導です。3 点目、SenCat のスコアは一貫した上昇を示しませんでした。一部の老化シグネチャーは D1 に一過性に正になりますが、D2 以降は負です。"
         "4 点目、原著が公開している R コードをそのまま今回のデータに実行したところ、SenCat のリストでは陽性核が時間とともに増えましたが、老化と無関係なランダム遺伝子でも同程度に増えました。"
         "したがって、時点ラベルを使ってシグネチャーを精錬するこの読み出しだけでは、老化に特異的とは言えません。")

# ------------------------------------------------------------------ 3 background / design
s = slide("課題とデータ：SenCat 論文の doxorubicin 投与マウス肺 snRNA-seq", "Anerillas et al., Mol Cell 2026 (PMID 42276073) / GEO GSE302792")
bullets(s, 0.45, 1.4, 6.3, 3.2, [
    [("SenCat", dict(bold=True)), ("：ヒト初代細胞 14 種・30 以上の老化モデルの transcriptome / proteome から、機械学習で老化マーカー群（SenCat ML）を抽出", {})],
    "in vivo 検証：doxorubicin（10 mg/kg, i.p., 単回）を投与した 3 か月齢・雄 C57BL/6 マウスの肺・腎を snRNA-seq",
    "原著の主張（Fig. 4D–E）：SenCat スコア陽性の「老化細胞」が投与後に経時的・細胞種特異的に蓄積する",
    "原著の単一核解析：Seurat → Harmony → AUCell（精錬した SenCat list）→ 深度補正 → D0 の 99th percentile で老化細胞を判定",
], size=13)
# design schematic
rect(s, 7.0, 1.4, 5.88, 3.25, fill=LIGHT)
textbox(s, 7.15, 1.45, 5.6, 0.4, ["実験デザイン（肺：本解析の対象）"], size=13, bold=True, color=NAVY)
days = ["D0\n(未投与)", "D1", "D2", "D4", "D6"]
for i, dname in enumerate(days):
    x = 7.25 + i * 1.12
    rect(s, x, 2.05, 0.98, 0.75, fill=NAVY if i else GREY)
    textbox(s, x, 2.05, 0.98, 0.75, [dname], size=12, bold=True, color=WHITE, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
    textbox(s, x, 2.82, 0.98, 0.35, ["3 libs"], size=11, color=BLACK, align=PP_ALIGN.CENTER)
bullets(s, 7.15, 3.2, 5.6, 1.45, [
    "1 ライブラリ = 3 匹の肺核をプール（計 15 ライブラリ）",
    "10x Chromium GEM-X 3′ v4 / Cell Ranger 9.0（GRCm39, intron 含む）",
    "公開は filtered matrix のみ。肺の D12 は技術的問題で原著でも除外",
], size=11.5)
rect(s, 0.45, 4.85, 12.43, 1.45, fill=WHITE, line=NAVY)
textbox(s, 0.6, 4.9, 12.1, 0.4, ["本解析で答える問い"], size=13.5, bold=True, color=NAVY)
bullets(s, 0.6, 5.28, 12.1, 1.0, [
    "Q1. データ品質と交絡要因は何か（基本統計量・QC）　　Q2. どの細胞種が取れているか（クラスタリング・DEG による細胞種分類）",
    "Q3. 各細胞種は doxorubicin に何を・いつ応答するか（時系列 DEG）　　Q4.「老化細胞の蓄積」は頑健に検出できるか（原著手法の検証）",
], size=12.5)
key(s, "基本統計量 → 前処理・クラスタリング → 細胞種分類・DEG に加え、論文の老化蓄積主張そのものを検証する")
notes(s, "背景です。SenCat はヒト初代細胞 14 種類の老化モデルから機械学習で老化マーカーを抽出したカタログです。その in vivo 検証として、doxorubicin を投与したマウスの肺と腎臓の snRNA-seq が取得されています。"
         "今回は肺の 15 ライブラリを対象に、基本統計量、クラスタリング、細胞種分類に加えて、論文の主張である老化細胞の蓄積が頑健に検出できるかを検証しました。")

# ------------------------------------------------------------------ 4 pipeline
s = slide("解析パイプライン：統計単位はライブラリ、比較はすべて深度に頑健な方法で")
steps = [("1 取得", "GEO filtered matrix ×15\nURL・sha256 を記録"),
         ("2 QC", "ライブラリ別の深度適応\nフィルタ + Scrublet"),
         ("3 統合", "HVG 3,000 → PCA\n→ Harmony → Leiden"),
         ("4 注釈", "one-vs-rest DEG\n+ 既知マーカー\n→ 21 細胞種"),
         ("5 時系列 DEG", "pseudobulk\n→ PyDESeq2 → GSEA"),
         ("6 老化スコア", "AUCell → 深度補正\nthinning\n精錬手順の検証")]
for i, (h, b) in enumerate(steps):
    x = 0.45 + i * 2.09
    rect(s, x, 1.4, 1.95, 1.65, fill=NAVY)
    textbox(s, x, 1.45, 1.95, 0.5, [h], size=14, bold=True, color=WHITE, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
    rect(s, x + 0.06, 1.95, 1.83, 1.04, fill=WHITE)
    textbox(s, x + 0.06, 1.95, 1.83, 1.04, b.split("\n"), size=10.5, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE, space_after=1)
textbox(s, 0.45, 3.3, 6.2, 0.4, ["設計上の 3 原則"], size=14, bold=True, color=NAVY)
bullets(s, 0.45, 3.7, 6.2, 2.6, [
    [B("統計単位はライブラリ"), ("（n = 2–3 / 時点）。時点間の比較は pseudobulk とライブラリ平均で検定（核単位の検定はマーカー遺伝子の順位付けにのみ使用）", {})],
    [B("深度に依存しない比較"), ("：DESeq2 の size factor、細胞種内スプライン残差、核あたり 500 UMI への thinning（500 UMI 以上の核）", {})],
    [B("検定したい条件ラベルを特徴選択に使わない"), ("（double dipping の回避）。老化シグネチャーは公開 list をそのまま使用。p53 標的 24 遺伝子のみ文献知識から事前に定義", {})],
], size=12.5)
textbox(s, 6.95, 3.3, 5.9, 0.4, ["再現性"], size=14, bold=True, color=NAVY)
bullets(s, 6.95, 3.7, 5.9, 2.6, [
    "全工程を番号付きスクリプト化（code/00–95）、乱数 seed 固定。conda 環境は全パッケージの版と build を記録（再構築を確認済み）。クラスタ割当は凍結して同梱",
    "Python 3.11 / scanpy 1.10.4 / anndata 0.10.9 / harmonypy 0.0.10 / PyDESeq2 0.5.4 / gseapy 1.3.2。"
    f"原著コードの実行は R {RK['versions']['R']} / Seurat {RK['versions']['Seurat']} / glmnet {RK['versions']['glmnet']} / AUCell {RK['versions']['AUCell']}",
    "入力（GEO・論文 XML・Zenodo の著者コード・MSigDB）はすべてローカル保存し URL と sha256 を記録",
    "主要な結果数値は summary.json と結果表から自動挿入。手入力の記述は生成時に assert で照合",
    "生成 AI を利用（コード作成・図表作成・批判的レビュー）。解析方針・解釈は発表者が検証",
], size=11.5)
key(s, "時点間の比較は「n = ライブラリ数」で検定し、深度差を 3 つの方法（size factor・回帰・thinning）で制御する")
notes(s, "解析の流れです。取得、QC、統合とクラスタリング、注釈、pseudobulk による時系列 DEG、老化スコアの 6 段階です。"
         "設計上の原則は 3 つです。統計単位はライブラリであること、比較は深度に依存しない方法で行うこと、検定したい条件ラベルを特徴選択に使わないことです。全工程はスクリプト化し、再現可能にしています。")

# ------------------------------------------------------------------ 5 QC overview
d13 = Q["d1r3"]
s = slide(f"基本統計量：ライブラリ間で深度が最大 {Q['median_umi_max'] / Q['median_umi_min']:.1f} 倍異なり、時点と部分的に交絡している")
picture(s, FIG / "qc1_sample_overview.png", 0.45, 1.25, 12.43, 3.05)
bullets(s, 0.45, 4.4, 12.4, 1.95, [
    f"Cell Ranger が検出した核：{Q['n_barcodes']:,}（{N_LIB} ライブラリ、{min(Q['n_cellranger_by_sample'].values()):,}–{max(Q['n_cellranger_by_sample'].values()):,} 核 / ライブラリ）",
    f"UMI 中央値は {Q['median_umi_min']:.0f}–{Q['median_umi_max']:,.0f}。D0 の 2/3（{Q['median_umi_by_sample']['D0_r1']:.0f}, {Q['median_umi_by_sample']['D0_r2']:.0f}）と D4 の 3/3（{Q['median_umi_by_sample']['D4_r2']:.0f}–{Q['median_umi_by_sample']['D4_r3']:.0f}）が浅い → 「時点差」と「深度差」が区別しにくい（D1_r3 を除く 14 本では {Q['analysed_median_umi_min']:.0f}–{Q['analysed_median_umi_max']:,.0f}、{DEPTH_AN:.1f} 倍）",
    f"D1_r3 は UMI 中央値 {d13['median_umi']:.0f}、{d13['lt200']:,}/{d13['n']:,} 核（{100 * d13['lt200'] / d13['n']:.0f}%）が 200 遺伝子未満 → ライブラリごと除外（原著も D1 の 1 replicate を外れ値として除外）",
    "ミトコンドリア比率の中央値はほぼ 0%（核として clean）。シーケンスランは D0–D1 = SE9192、D2–D6 = SE9193 → D2–D6 vs D0 の差はラン差を含む（D1 vs D0 のみ同一ラン内）",
], size=12)
key(s, "以降の解析はすべて「深度」と「ライブラリ」を明示的に扱う。D0 が浅いことは老化スコアの解釈に直結する（後述）")
notes(s, f"基本統計量です。Cell Ranger が検出した核は合計 {Q['n_barcodes']:,} です。重要なのはライブラリ間の深度のばらつきで、"
         f"UMI の中央値が {Q['median_umi_min']:.0f} から {Q['median_umi_max']:,.0f} まで {DEPTH_ALL:.1f} 倍異なります。"
         "しかも対照の D0 は 3 本中 2 本、D4 は 3 本すべてが浅く、時点と深度が部分的に交絡しています。D1 の 3 本目は特に低品質だったためライブラリごと除外しました。原著でも D1 の 1 replicate が除外されています。")

# ------------------------------------------------------------------ 6 QC filters
s = slide("QC：UMI 分布は閾値で切断 → ライブラリ別・深度適応型フィルタを採用")
picture(s, FIG / "qc2_umi_histograms.png", 0.45, 1.25, 7.9, 3.85)
rows = [["フィルタ", "基準（ライブラリ別）", "該当核数"],
        ["検出遺伝子数", "< 200", f"{int(qc.n_lt200_genes.sum()):,}"],
        ["高深度の外れ値", "log10 UMI > median + 5 MAD（上位 0.5% まで）", f"{int(qc.n_high_depth.sum()):,}"],
        ["低 complexity", "genes ~ UMI 回帰残差 < −4 MAD", f"{int(qc.n_low_complexity.sum()):,}"],
        ["ミトコンドリア比率", "> 1%", f"{int(qc.n_high_mt.sum()):,}"],
        ["リボソーム比率", "> 5%（リンパ球を落とさない緩い上限）", f"{int(qc.n_high_ribo.sum()):,}"],
        ["Doublet", "Scrublet、期待率 0.4% / 1,000 核（同点スコアは除外側）", f"{int(qc.n_doublet.sum()):,}"]]
table(s, 8.5, 1.3, 4.38, 2.75, rows, col_widths=[1.5, 2.4, 0.9], font=9.5)
textbox(s, 8.5, 4.12, 4.38, 0.3, ["※ 1 核が複数の基準に該当する場合あり"], size=9, color=GREY)
rect(s, 8.5, 4.45, 4.38, 0.65, fill=LIGHT)
textbox(s, 8.55, 4.45, 4.3, 0.65, [f"{Q['n_barcodes']:,} → フィルタ通過 {Q['n_pass_filters']:,} → doublet 除去 {Q['n_after_qc']:,} → D1_r3 除外 {Q['n_after_sample_exclusion']:,} → 低品質クラスタ除外 {A['n_nuclei']:,} 核"],
        size=10, bold=True, color=NAVY, anchor=MSO_ANCHOR.MIDDLE)
bullets(s, 0.45, 5.2, 12.4, 1.15, [
    "浅いライブラリ（D0_r1/r2, D1_r3, D4）は分布の最頻値が閾値上にあり「細胞のピーク」が見えない → 固定閾値や単純な MAD 上限は良質な核を捨てるため、上限は上位 0.5% までに制限",
    "Scrublet の自動閾値は浅い snRNA-seq で二峰性が出ず機能しないため、期待 doublet 率の分位点で判定。公開が filtered matrix のみのため raw matrix を要する SoupX / CellBender は使えない（filtered matrix で動く DecontX は未実施）",
], size=12)
key(s, "QC の閾値はライブラリごとに決め、判断理由と除外数をすべて記録した（results/qc/）")
notes(s, "QC です。左の図は各ライブラリの UMI 分布です。浅いライブラリでは分布が Cell Ranger の細胞判定の閾値で切断されており、細胞のピークが見えません。"
         "そのため固定閾値は使わず、ライブラリごとに中央値と MAD に基づく閾値を決めました。doublet は Scrublet で判定しています。"
         "なお公開されているのは filtered matrix のみなので、raw matrix を必要とする SoupX や CellBender は使えず、今回は ambient RNA の補正を行っていません。これは後の DEG の解釈に影響します。")

# ------------------------------------------------------------------ 7 integration
s = slide("統合：低深度の核が細胞種を問わず集まる構造を Harmony で解消")
picture(s, FIG / "umap_integration.png", 0.45, 1.2, 8.3, 5.15)
bullets(s, 8.95, 1.35, 3.95, 5.0, [
    [B("前処理"), ("：CP10K → log1p、HVG 3,000（seurat_v3、ライブラリごとに選択して統合。mt / ribo / Hb 遺伝子を除いた 2,983 を使用）、PCA 50", {})],
    [B("上段（未統合）"), ("：低深度の核が中央に集まり、時点（＝ライブラリ品質）で分離。生物学ではなく技術的構造", {})],
    [B("下段（Harmony）"), ("：ライブラリを共変量に 30 PCs を補正。時点が混ざり、細胞種で分離", {})],
    [B("クラスタリング"), (f"：kNN（k = 15）→ Leiden resolution 1.0 で {A['n_clusters']} クラスタ", {})],
    "統合は可視化とクラスタリングにのみ使用。DEG と老化スコアは生カウントから計算",
], size=12)
key(s, "統合後の埋め込みは細胞種の同定に使い、定量比較には使わない")
notes(s, "統合です。上段が統合前で、真ん中の色は深度です。低深度の核が細胞種に関係なく中央に集まり、時点で分かれてしまっています。"
         f"下段が Harmony でライブラリ単位の補正を行った後で、時点が混ざり、細胞種ごとに分かれるようになりました。Leiden クラスタリングで {A['n_clusters']} クラスタを得ています。"
         "統合した埋め込みは細胞種の同定だけに使い、発現の比較はすべて生カウントから行っています。")

# ------------------------------------------------------------------ 8 annotation UMAP
dr = A["dropped"]
dmu = A["dropped_median_umi"]
dp = A["dropped_pct_by_sample"]
s = slide(f"細胞種分類：{A['n_nuclei']:,} 核を {A['n_cell_types']} 細胞種に注釈（上皮 5・内皮 5・間葉 7・免疫 4）")
picture(s, FIG / "umap_celltype.png", 0.45, 1.2, 6.6, 5.15)
bullets(s, 7.25, 1.35, 5.65, 5.0, [
    f"{A['n_clusters']} クラスタ → {A['n_cell_types']} 細胞種。各クラスタは one-vs-rest の DEG 上位遺伝子と、既知マーカーパネルの発現核割合の両方で判定",
    [B(f"除外した {len(A['dropped'])} クラスタ（{A['n_dropped']:,} 核、{PCT_DROPPED:.0f}%）"), ("", {})],
    (f"low-information {dr['DROP: low-information']:,} 核：UMI 中央値 {dmu['DROP: low-information']:.0f}、クラスタ特異的遺伝子なし（ambient 転写物のみ）", 1),
    (f"ambient-high {dr['DROP: ambient-high']:,} 核：内皮 + AT1 + 線維芽 + Hb + mt 転写物を同一クラスタで共検出", 1),
    (f"multiplet {dr['DROP: multiplet']:,} 核：複数系統マーカー、UMI 中央値 {dmu['DROP: multiplet']:,.0f}（他クラスタの約 {dmu['DROP: multiplet'] / A['kept_cluster_median_umi_median']:.0f} 倍）", 1),
    f"除外率は浅いライブラリで高い（D0_r2 {dp['D0_r2']:.0f}% vs D6_r1 {dp['D6_r1']:.0f}%）→ 細胞組成の比較では要注意",
    "snRNA-seq の特徴：上皮・間葉が多く免疫細胞が少ない。肺静脈の心筋（Myh6+）、中皮、神経内分泌細胞（Calca+, Ascl1+）も検出",
    "Myeloid は単球 / 好中球 / 間質マクロファージが未分離（核数不足）→ 解釈は保守的に",
], size=12)
key(s, "主要な肺実質・血管・間質の細胞種を網羅。低品質クラスタは根拠を明示して除外した")
notes(s, f"細胞種分類です。{A['n_nuclei']:,} 核を {A['n_cell_types']} の細胞種に注釈しました。上皮は AT1、AT2、Club、線毛細胞、神経内分泌。内皮は gCap、aCap、動脈、静脈、リンパ管。間葉は肺胞線維芽細胞、外膜線維芽細胞、周皮細胞、平滑筋など。免疫は肺胞マクロファージ、骨髄系、T、B です。"
         "特異的な遺伝子を持たない低情報量クラスタ、ambient が多いクラスタ、multiplet の 3 つは根拠を示した上で除外しました。除外率が浅いライブラリで高い点は、組成比較の注意点です。")

# ------------------------------------------------------------------ 9 dotplot
s = slide("DEG による細胞種分類の根拠：各細胞種に特異的なマーカー遺伝子")
picture(s, FIG / "dotplot_markers.png", 0.45, 1.2, 8.1, 5.15)
bullets(s, 8.75, 1.35, 4.15, 5.0, [
    "マーカー検出：log 正規化値の one-vs-rest Welch t 検定（BH 補正）+ 発現核割合の差。全核を使用（核単位の検定であり、遺伝子の順位付けが目的）",
    [B("近縁細胞種の区別"), ("", {})],
    ("gCap（Kit, Gpihbp1）vs aCap（Car4, Ednrb）", 1),
    ("肺胞線維芽（Col13a1, Fgf10）vs 外膜線維芽（Col14a1, Dcn）", 1),
    ("動脈（Bmx, Gja5）vs 静脈（Slc6a2）vs リンパ管（Mmrn1, Reln）", 1),
    [B("Scgb1a1 が全細胞種で検出"), ("：分泌細胞由来の ambient RNA の典型。snRNA-seq では核内に多い長い遺伝子（Rtkn2, Cfap299, Trpc6 など）がマーカーとして頑健", {})],
    "注釈の根拠遺伝子はコード（annotation.py）にクラスタごとに記載",
], size=12)
key(s, "ambient RNA の存在は、後の「細胞種をまたいで共通に変動する遺伝子」の解釈で重要になる")
notes(s, "細胞種分類の根拠となるマーカー遺伝子です。縦が細胞種、横がマーカーで、対角線上にきれいに並んでいます。"
         "近縁の細胞種、例えば 2 種類の毛細血管内皮や 2 種類の線維芽細胞も区別できています。"
         "一点注目していただきたいのは Scgb1a1 で、全ての細胞種で検出されています。これは ambient RNA の典型で、後の DEG の解釈で重要になります。")

# ------------------------------------------------------------------ 10 composition
s = slide("細胞組成：リンパ球の割合が低下傾向。ただしばらつきが大きく「示唆」に留まる")
picture(s, FIG / "composition.png", 0.45, 1.2, 12.43, 3.75)
bullets(s, 0.45, 5.0, 12.4, 1.35, [
    f"T/NK：{comp['T/NK cell']['pct_D0']:.1f}% → {comp['T/NK cell']['pct_D6']:.1f}%（trend p = {pv(comp['T/NK cell']['trend_p'])}）、B：{comp['B cell']['pct_D0']:.1f}% → {comp['B cell']['pct_D6']:.1f}%（p = {pv(comp['B cell']['trend_p'])}）（D0 → D6）。doxorubicin によるリンパ球減少と方向は整合。"
    f"AT1・Club の割合増、pericyte・平滑筋・Hhip+ 筋線維芽の減少（trend p < 0.05）、gCap 内皮 {comp['gCap EC']['pct_D0']:.1f}% → {comp['gCap EC']['pct_D6']:.1f}%（p = {pv(comp['gCap EC']['trend_p'])}）も見られるが、{A['n_cell_types']} 細胞種の補正後はいずれも FDR > 0.05",
    "検定：ライブラリ単位の logit(割合) ~ day の線形回帰（replicate を単位とする簡易法。propeller そのものではなく、非単調な変化は捉えない）。核数ベースの検定は行わない",
    "注意点：① 組成は相対値（ある細胞種の減少は他の増加に見える）② 約 50 mg の組織片ごとに気道 / 実質の比が変動（例：D2_r2 は線毛細胞が突出）③ 浅いライブラリほど除外核が多い",
], size=12)
key(s, "組成変化の確定には組織学・FACS による絶対数の評価が必要")
notes(s, f"細胞組成です。T/NK 細胞の割合が D0 の {comp['T/NK cell']['pct_D0']:.1f}% から D6 の {comp['T/NK cell']['pct_D6']:.1f}% に、"
         f"B 細胞が {comp['B cell']['pct_D0']:.1f}% から {comp['B cell']['pct_D6']:.1f}% に低下する傾向があり、doxorubicin によるリンパ球減少と方向は整合します。"
         "ただし replicate 間のばらつきが大きく、多重検定補正後に有意なものはありません。組成は相対値であること、組織片ごとに気道と実質の比が変わることから、ここでは示唆に留めます。")

# ------------------------------------------------------------------ 11 DEG counts
amb = D["ambient_suspect"]
s = slide(f"時系列 DEG：応答は D1 が最大。ただし約 {amb['all']['pct']:.0f}% は「他細胞種のマーカー」で ambient RNA と区別できない")
picture(s, FIG / "deg_counts.png", 0.45, 1.2, 5.0, 5.15)
top = D["top_cell_types_D1"]
c = D["Cdkn1a"]
bullets(s, 5.65, 1.35, 7.25, 5.0, [
    f"方法：ライブラリ × 細胞種で UMI を合算（30 核以上）→ PyDESeq2（~ day）→ 各時点 vs D0。{D['n_cell_types_tested']} 細胞種・{D['n_tests']} 対比（10 カウント以上が 2 ライブラリ以上の遺伝子）",
    f"DEG 数（padj < 0.05, |log2FC| ≥ 0.585）：D1 {ndeg['D1_vs_D0']:,} ≫ D4 {ndeg['D4_vs_D0']:,} ≈ D6 {ndeg['D6_vs_D0']:,} > D2 {ndeg['D2_vs_D0']:,}（D1 は D0 と同一ラン、D2–D6 はラン差を含む）",
    "D1 で応答が大きい細胞種：" + "、".join(f"{k} {v}" for k, v in list(top.items())[:4]) + " → 毛細血管内皮と肺胞上皮",
    f"D2 は注釈後 {A['n_annotated_by_day']['D2']:,} 核と最少で検出力が低い。ただし効果量自体も D2 で縮小しており（Cdkn1a の log2FC 中央値 "
    f"{c['median_lfc_by_contrast']['D1_vs_D0']} → {c['median_lfc_by_contrast']['D2_vs_D0']} → {c['median_lfc_by_contrast']['D4_vs_D0']}）、検出力だけでは説明できない。原因は本データでは切り分けられない",
    [B("他細胞種マーカーとの重なり"), (f"：有意な DEG {amb['all']['n']:,} 件のうち {amb['all']['n_suspect']:,} 件（{amb['all']['pct']:.0f}%）は「別の細胞種の top-100 マーカー」"
                                    f"（検定した全遺伝子では {amb['background_pct_all_tested']:.0f}%）。D1 の down では {amb['D1_vs_D0|down']['pct']:.0f}%（例：内皮で Rtkn2・Cfap299 が低下）", {})],
    f"→ ライブラリ間の ambient 量の差で説明できる可能性があり、細胞内在的な変化と区別できない（系統間で共有される遺伝子も含むため上限の目安）。"
    f"S100a8 / S100a9 は D1 に {nsig('S100a8', 'D1')}/{frac('S100a8', 'D1').split('/')[1]}・{nsig('S100a9', 'D1')}/{frac('S100a9', 'D1').split('/')[1]} 細胞種で有意に上昇 ＝ 好中球由来 RNA の混入を示唆",
    "この重なりを除いた共通上昇遺伝子：Cdkn1a, Ccng1, Trp53inp1, Bcl2l1（p53 標的）/ Fkbp5, Hif3a, Cry1, Cebpd（glucocorticoid・概日系）/ Xdh, Gsta3, Txnrd1（酸化ストレス）",
], size=11)
key(s, "DEG の「数」ではなく、ambient で説明しにくい遺伝子群（p53 標的・ストレス応答）に注目する")
notes(s, "時系列の DEG です。ライブラリと細胞種ごとに UMI を合算した pseudobulk を作り、DESeq2 で各時点を D0 と比較しました。"
         f"DEG 数は D1 が最大で、毛細血管内皮と肺胞上皮で特に多いです。ただし注意が必要で、有意な DEG の約 {amb['all']['pct']:.0f}% は別の細胞種のマーカー遺伝子でした。検定した全遺伝子での同じ割合は約 {amb['background_pct_all_tested']:.0f}% です。"
         "これはライブラリ間の ambient RNA の量の違いで説明できる可能性があり、細胞内在的な変化とは区別できません。ambient そのものを測ったわけではないので、上限の目安とお考えください。そこで、この重なりで説明しにくい遺伝子群に注目します。")

# ------------------------------------------------------------------ 12 time course
c, e, gd = D["Cdkn1a"], D["Eda2r"], D["Gdf15"]
gdl = gd["lfc_by_contrast_at_max_cell_type"]
s = slide("p53 標的遺伝子は D1 に検定可能な全細胞種で正方向に動き、一部の細胞種では D6 まで持続する")
picture(s, FIG / "timecourse_genes.png", 0.45, 1.2, 12.43, 3.75)
bullets(s, 0.45, 5.0, 12.4, 1.35, [
    f"Cdkn1a (p21)：D1 に検定可能な {frac('Cdkn1a', 'D1')} 細胞種で log2FC > 0（うち padj < 0.05 は {nsig('Cdkn1a', 'D1')}。中央値 {c['median_lfc_by_contrast']['D1_vs_D0']}、最大は {c['max_lfc']['cell_type']} の {c['max_lfc']['lfc']}。図は主要 12 細胞種のみ）。"
    f"D6 でも {frac('Cdkn1a', 'D6')} で正だが有意は {nsig('Cdkn1a', 'D6')}（中央値 {c['median_lfc_by_contrast']['D6_vs_D0']}）",
    f"Eda2r：D1 {frac('Eda2r', 'D1')}・D2 {frac('Eda2r', 'D2')}・D4 {frac('Eda2r', 'D4')}・D6 {frac('Eda2r', 'D6')} 細胞種で正（有意は {nsig('Eda2r', 'D1')} / {nsig('Eda2r', 'D2')} / {nsig('Eda2r', 'D4')} / {nsig('Eda2r', 'D6')}、"
    f"log2FC 中央値 {e['median_lfc_by_contrast']['D1_vs_D0']} → {e['median_lfc_by_contrast']['D6_vs_D0']}）。{gd['max_lfc']['cell_type'].replace(' EC', ' 内皮')}では Gdf15 も D1 に log2FC {gdl['D1_vs_D0']}（D6 {gdl['D6_vs_D0']}）",
    f"Fkbp5 / Zbtb16 / Tsc22d3 / Per1（glucocorticoid 応答性・概日性）：D1 と D4 でほぼ全細胞種が正（Fkbp5 は D4 に {nsig('Fkbp5', 'D4')}/{frac('Fkbp5', 'D4').split('/')[1]} で有意。Tsc22d3 の D6 は {frac('Tsc22d3', 'D6')}）、"
    f"D2 のみ大半が負（Fkbp5 の正は {frac('Fkbp5', 'D2')}）→ 全身性ストレス・採材時刻（記載なし）・シーケンスランの違いのいずれも候補。時点間比較の交絡要因",
], size=11.5)
key(s, "Cdkn1a の上昇は、この時期では「老化」よりも「p53 依存の DNA 損傷応答」として読むのが妥当")
notes(s, f"ambient で説明しにくい遺伝子の時間推移です。上段は p53 標的遺伝子で、Cdkn1a すなわち p21 は D1 に検定できた {frac('Cdkn1a', 'D1').split('/')[1]} 細胞種すべてで正方向に動き、そのうち {nsig('Cdkn1a', 'D1')} 細胞種で有意でした。D6 でも方向は正のままですが、有意なのは {nsig('Cdkn1a', 'D6')} 細胞種です。"
         "Eda2r は p53 活性の鋭敏な指標で、D6 まで正の値が続きます。特に aCap 内皮、つまり aerocyte で誘導が最大でした。"
         "下段は glucocorticoid 応答性で概日リズムにも支配される遺伝子群で、D2 だけ逆方向という不自然なパターンを示します。全身性のストレス、採材時刻の違い、あるいはシーケンスランの違いによる交絡の可能性があります。")

# ------------------------------------------------------------------ 13 GSEA
g53, gsm, gsc, gemt = G["p53_targets_core"], G["SenMayo"], G["SenCat_ML_all"], G["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
gh53, gifn, gtnf, gspy, ge2f = (G["HALLMARK_P53_PATHWAY"], G["HALLMARK_INTERFERON_ALPHA_RESPONSE"], G["HALLMARK_TNFA_SIGNALING_VIA_NFKB"],
                                G["SenePy"], G["HALLMARK_E2F_TARGETS"])


def bc(g, d, k="pos_sig"):
    return g["by_contrast"][d + "_vs_D0"][k]


s = slide("GSEA：p53 標的は全時点で正に濃縮。老化シグネチャーは D1 に一部が正、D2 以降は負")
picture(s, FIG / "gsea_heatmap.png", 0.45, 1.2, 8.6, 5.15)
bullets(s, 9.2, 1.35, 3.7, 5.0, [
    f"pseudobulk の Wald 統計量で pre-ranked GSEA（Hallmark 50 + 老化シグネチャー 7 + p53 標的の計 {G['n_gene_sets_tested']} セット。FDR は対比ごと）",
    [B("p53 標的（文献から本解析で定義した 24 遺伝子）"), (f"：{g53['n']} 検定中 {g53['n_pos_sig']} で有意に正、負は {g53['n_neg_sig']}。D6 でも {bc(g53, 'D6')}/{bc(g53, 'D6', 'n')} 細胞種で有意", {})],
    f"Hallmark p53（200 遺伝子）と IFN-α は D1 のみ（{bc(gh53, 'D1')}/{bc(gh53, 'D1', 'n')}・{bc(gifn, 'D1')}/{bc(gifn, 'D1', 'n')}、D2 以降は各 0–1）。TNFα/NF-κB は D1 {bc(gtnf, 'D1')}・D4 {bc(gtnf, 'D4')}",
    f"E2F targets の有意な低下は {ge2f['n_neg_sig']}/{ge2f['n']} 検定のみ（肺胞マクロファージの全時点）。定常肺は増殖細胞が少なく、増殖停止は評価しにくい",
    [B("老化シグネチャー"), (f"：SenCat ML all が有意に正なのは {gsc['n_pos_sig']}/{gsc['n']}。SenePy は D1 に {bc(gspy, 'D1')}/{bc(gspy, 'D1', 'n')} で正、D2 以降は負が優勢（正 {sum(bc(gspy, d) for d in ['D2', 'D4', 'D6'])}・負 {sum(bc(gspy, d, 'neg_sig') for d in ['D2', 'D4', 'D6'])}）。SenMayo は正 {gsm['n_pos_sig']}（D1）・負 {gsm['n_neg_sig']}。"
                         f"EMT は {gemt['n_neg_sig']}/{gemt['n']} で有意に負", {})],
    "注：D2–D6 の負の濃縮は、D0 との深度・ambient・ラン差の影響を受けうる（分泌・ECM 遺伝子は ambient に多い）",
], size=11)
key(s, "既報の老化シグネチャーの持続的な上昇は D6 までの肺では検出されない（D1 の一過性の正は急性応答と区別できない）")
notes(s, f"遺伝子セットレベルの結果です。縦が遺伝子セット、横が細胞種と時点です。一番上の p53 標的は、文献をもとに本解析で事前に定義した 24 遺伝子のセットで、{g53['n']} 検定中 {g53['n_pos_sig']} で有意に正、負は 1 つもありません。"
         "より広い Hallmark の p53 セットが有意なのは D1 だけである点は、正直に申し添えます。"
         f"一方、下の老化シグネチャー群は、D1 で SenePy などが正になるものの、D2 以降は負が優勢です。EMT も {gemt['n']} 検定中 {gemt['n_neg_sig']} で有意に負でした。"
         "ただし D2 以降の負の濃縮には、深度や ambient、シーケンスランの違いが影響している可能性があります。言えるのは、老化シグネチャーの持続的な上昇は検出されなかった、ということです。")

# ------------------------------------------------------------------ 14 single-nucleus scores
tr = SEN["signature_trend"]
s = slide(f"老化スコアは深度に強く依存する（ρ = {SEN['rho_raw_all']}）― 補正後の陽性核は全時点で 2% 未満")
picture(s, FIG / "sen_depth_correction.png", 0.45, 1.2, 12.43, 2.2)
picture(s, FIG / "sen_signature_benchmark.png", 0.45, 3.45, 7.6, 2.9)
bullets(s, 8.2, 3.5, 4.7, 2.85, [
    f"SenCat ML all（マウス {SEN['coverage']['SenCat_ML_all']['in_matrix']:,} 遺伝子）の AUCell 型スコア（本解析の実装。Bioconductor AUCell と核ごとに r = {CMP['pearson_auc']:.2f}）は UMI 数と相関（全体 ρ = {SEN['rho_raw_all']}、細胞種内 {SEN['rho_raw_range'][0]}–{SEN['rho_raw_range'][1]}）。"
    f"{SEN['pct_nuclei_below_window']:.0f}% の核は検出遺伝子数が AUCell の窓（上位 5% = {SEN['aucell_window_genes']:,} 遺伝子）に満たない",
    f"細胞種内で log10 UMI のスプライン回帰残差に補正（ρ = {SEN['rho_adj_all']}）",
    f"D0 の 99th percentile（細胞種別）を超える核：D0 {psl['D0']:.1f} / D1 {psl['D1']:.1f} / D2 {psl['D2']:.1f} / D4 {psl['D4']:.1f} / D6 {psl['D6']:.1f}%（trend p = {pv(SEN['sen_like_trend_p'])}、D1 vs D0 p = {pv(SEN['sen_like_p_D1_vs_D0'])}）",
    f"D0 の約 1% は定義上の値。D0 ライブラリを 1 本ずつ閾値計算から外すと、外した D0 自身が {' / '.join(f'{x:.1f}' for x in loo)}% → 処理群はこの変動幅の内側",
    f"他の老化シグネチャーは D6 に向けて低下（SenMayo trend p = {pv(tr['SenMayo']['trend_p'])}、7 シグネチャー内 FDR {pv(tr['SenMayo']['trend_fdr_7_signatures'])}）。list は公開版のまま使用",
], size=11)
key(s, "公開シグネチャーをそのまま使うと、「老化様」核の一貫した増加は検出されない（D1 の高めの値も D0 ライブラリ間の変動幅の内側）")
notes(s, f"次に論文と同じ単一核レベルのスコアです。SenCat のシグネチャーで AUCell 型のスコアを計算すると、左上のように UMI 数と相関係数 {SEN['rho_raw_all']} で相関します。"
         "D0 は浅いライブラリが多いので、補正しなければ D0 のスコアは見かけ上低くなります。細胞種内で深度の影響を回帰で除くと、SenCat スコアに一貫した時間変化はありません。"
         f"原著と同じく D0 の 99 パーセンタイルを閾値にすると、陽性核は全時点で 2% 未満でした。D1 は {psl['D1']:.1f}% とやや高めですが、D0 のライブラリを 1 本ずつ閾値の計算から外すと、その D0 自身が {LOO_RANGE.replace('–', ' から ')} になりますので、D0 のライブラリ間変動の範囲内です。"
         f"なお、このスコアは AUCell の考え方を Python で実装したものです。Bioconductor の AUCell で計算した値との核ごとの相関は {CMP['pearson_auc']:.2f} で、"
         f"深度との相関も R 版で {CMP['rho_depth_r']:.2f} とほぼ同じでしたので、深度依存性は実装ではなく AUCell という指標そのものの性質です。")

# ------------------------------------------------------------------ 15 thinning + per cell type
tp, thp = th["p53_targets_core"], th["HALLMARK_P53_PATHWAY"]
s = slide("感度分析：核あたり 500 UMI に揃えても同じ ― 上昇するのは p53 関連セットのみ")
picture(s, FIG / "sen_thinned_sensitivity.png", 0.45, 1.2, 12.43, 2.15)
picture(s, FIG / "sen_fraction_by_celltype.png", 0.45, 3.4, 7.0, 2.95)
bullets(s, 7.6, 3.5, 5.3, 2.85, [
    f"各核の UMI を非復元抽出で 500 に thinning（500 UMI 以上の {SEN['n_thinned']:,} 核。浅い D0_r1・D0_r2・D4_r2 は 40–60% のみ対象）→ 回帰に頼らず深度を揃える",
    f"SenCat ML all：ライブラリ平均 D0 {th['SenCat_ML_all']['mean_D0']:.4f} → D6 {th['SenCat_ML_all']['mean_D6']:.4f}（p = {pv(th['SenCat_ML_all']['welch_p_D6_vs_D0'])}）。"
    f"thinning 後の陽性核も D0 {thc['D0']:.1f} / D1 {thc['D1']:.1f} / D6 {thc['D6']:.1f}%",
    f"p53 標的（24 遺伝子）：D1 に {tp['mean_D1'] / tp['mean_D0']:.1f} 倍（p = {pv(tp['welch_p_D1_vs_D0'])}）、D6 も {tp['mean_D6'] / tp['mean_D0']:.1f} 倍（p = {pv(tp['welch_p_D6_vs_D0'])}）。"
    f"Hallmark p53 は D1 のみ上昇（p = {pv(thp['welch_p_D1_vs_D0'])}、D6 p = {pv(thp['welch_p_D6_vs_D0'])}）",
    f"別法（深度曲線をライブラリ内の変動だけから推定）でも p53 標的は D1・D6 とも上昇（p = {pv(trl['p53_targets_core']['p_D1_vs_D0'])}・{pv(trl['p53_targets_core']['p_D6_vs_D0'])}）、"
    f"SenCat は不変（p = {pv(trl['SenCat_ML_all']['p_D6_vs_D0'])}）",
    "細胞種別（左下）でも SenCat 陽性核の一貫した増加はない",
], size=11)
key(s, "回帰補正・thinning・pseudobulk が同じ方向の結論を支持する（いずれも n = 2–3 ライブラリの名目 p 値である点に注意）")
notes(s, "深度補正が回帰に依存しているという懸念に答えるため、500 UMI 以上の核について UMI を 500 に揃える thinning を行いました。500 UMI に満たない核はこの解析から外れるため、浅いライブラリでは対象が 4 割から 6 割になります。"
         f"それでも SenCat スコアは変化せず、p53 標的のセットは D1 で {tp['mean_D1'] / tp['mean_D0']:.1f} 倍に上昇し、D6 でも D0 より高い値でした。より広い Hallmark の p53 セットは D1 だけ上昇しています。細胞種別に見ても SenCat 陽性核の一貫した増加はありません。"
         "回帰補正、thinning、pseudobulk が同じ方向の結論を支持しています。ただし、いずれも 2 から 3 ライブラリに基づく名目上の p 値ですので、効果の方向の一致を重視しています。")

# ------------------------------------------------------------------ 16 circularity
def days4(d):
    return " / ".join(f"{d[k]:.1f}" for k in ["D1", "D2", "D4", "D6"])


VER = RK["versions"]
PERM_OTHER = [v["pct_other"] for v in RK["permuted_reference"].values()]
s = slide("原著手法の検証：原著の R コードでも、ランダム遺伝子で同じ「蓄積」が生じる")
picture(s, FIG / "sen_authors_workflow.png", 0.45, 1.2, 12.43, 2.6)
bullets(s, 0.45, 3.9, 6.3, 2.45, [
    [B("原著ワークフロー（Zenodo 公開コード）"), ("：① D0 で高い遺伝子を除外 → ② “D0 = 0 / 他の時点 = 1” の elastic net で正係数の遺伝子を選択（≤ 400）→ ③ AUCell・深度補正 → ④ D0 の 99th pct を閾値", {})],
    [B("原著の R コードを無改変で実行"), (f"：02_senescence_classification.R（sha256 を記録）を本解析の {A['n_nuclei']:,} 核に適用"
                                   f"（R {VER['R']} / Seurat {VER['Seurat']} / glmnet {VER['glmnet']} / AUCell {VER['AUCell']}）。設定は著者の config_doxo_example.yaml のまま、"
                                   f"クラスタは本解析の {A['n_cell_types']} 細胞種。計算上の変更は AUCell の分割実行・Seurat オブジェクトの保存省略・交差検証の並列化の 3 点のみ", {})],
    "②は評価に使う時点ラベルを特徴選択に使う（学習と評価が独立でない）→ 増加が老化を反映するかは、この手順の中では判定できない",
], size=10.5)
bullets(s, 6.9, 3.9, 6.0, 2.45, [
    f"SenCat list（公開設定）：D0 {rk_sen['D0']:.1f}% → {days4(rk_sen)}%。精錬なし（AUCell + 原著の GAM・閾値）は {un_sen['D0']:.1f} → {days4(un_sen)}%",
    [B(f"老化と無関係なランダム遺伝子（検出率を一致、{RK['n_random_runs']} 通り）でも {rk_rnd['D0']:.1f}% → {days4(rk_rnd)}%"),
     (f"（精錬なしは {un_rnd['D0']:.1f} → {days4(un_rnd)}%）", {})],
    f"参照を D6 に入れ替えると D0 の {rk_mir['D0']:.1f}%、D1 の {rk_mir['D1']:.1f}% が「老化」。異なる 3 時点の 3 ライブラリを参照にしても"
    f"（{len(PERM_OTHER)} 通り）、参照外ライブラリの陽性率は平均 {min(PERM_OTHER):.1f}–{max(PERM_OTHER):.1f}%",
    f"独立に書いた Python 再実装も一致（SenCat {ref_sen['D0']:.1f} → {days4(ref_sen)}%、精錬後 {RG['n_r']} 遺伝子中 {RG['n_shared']} が共通）。"
    f"精錬にも閾値にも使わないライブラリ（Python）でも SenCat {ho_sen['D0']:.1f} → {days4(ho_sen)}%、ランダム {ho_rnd['D0']:.1f} → {days4(ho_rnd)}%",
    "精錬後 list の上位（R）：" + ", ".join(RG["top_r"][:6]) + " …",
], size=10.5)
key(s, "原著コードそのものでも、精錬後のスコアが数えているのは「参照と異なる核」。ランダム遺伝子と区別できず、老化に特異的な読み出しとは言えない")
notes(s, "では原著ではなぜ老化細胞が増えて見えたのか。公開されている著者のコードを確認すると、SenCat のリストをそのまま使うのではなく、D0 とそれ以外の時点を判別する elastic net で遺伝子を選び直していました。"
         "これは評価に使うラベルを特徴選択に使うことになります。そこで著者の R スクリプトを一切書き換えずに、今回の解析のデータに対して実行しました。"
         f"左から 2 番目が公開設定どおりの結果で、陽性核は D0 の {rk_sen['D0']:.1f}% から D4 の {rk_sen['D4']:.1f}% まで増えます。"
         f"ところが 3 番目のように、老化と無関係なランダムな遺伝子で同じスクリプトを実行しても、D4 で {rk_rnd['D4']:.1f}% と同程度の増加が得られます。"
         "参照を D6 に入れ替えると D0 や D1 の核が老化と判定され、時点の異なる 3 つのライブラリを参照にした場合も、参照以外のライブラリで陽性核が増えます。"
         "つまりこの手順が数えているのは参照と異なる核であり、老化に特異的とは言えません。"
         "私が独立に書いた Python の再実装でも同じ結果になり、精錬にも閾値にも使っていないライブラリでも同じでしたので、単なる過学習ではなく、時点の間に実在する差、つまり急性応答やラン、深度の差を拾っていると考えています。"
         "なお、クラスタは原著の Leiden クラスタではなく今回注釈した細胞種を使っており、入力も今回の QC を通したデータですので、原著の図の数値そのものを再現したわけではありません。")

# ------------------------------------------------------------------ 17 discussion
P53_ALL = "・".join(x.replace(" EC", " 内皮").replace("Alveolar macrophage", "肺胞マクロファージ") for x in sorted(G["p53_core_sig_all_tested_days"]))
s = slide("考察：D6 までの肺で確実に見えるのは「p53 依存の急性応答」")
bullets(s, 0.45, 1.3, 6.2, 5.0, [
    [B("生物学的解釈"), ("", {})],
    ("Cdkn1a (p21) の誘導は多くの老化モデルで見られるが、それだけでは老化を意味しない。D6 までに見えるのは p53 標的の誘導で、既報の老化シグネチャー・EMT の持続的な上昇は伴わない", 1),
    ("老化表現型の確立には一般に日〜週の単位を要するとされる（原著の組織学的評価も投与 8 日後）。肺では D12 が欠けており、移行の有無は判定できない", 1),
    ("Cdkn2a (p16)・Il6・Ccl2 はカウントが少なく検定対象外、Mki67・Top2a は肺胞マクロファージでのみ検定可能 → snRNA-seq 単独では「増殖停止」も「SASP」も評価しにくい", 1),
    [B("注目すべき細胞種"), ("", {})],
    (f"{P53_ALL}：p53 標的の GSEA が全 4 時点で有意 → 持続的な応答の候補（aCap 内皮は Eda2r・Gdf15 の誘導が最大）", 1),
    ("肺胞マクロファージ：E2F targets が全時点で低下。リンパ球：割合の低下傾向（有意ではない）", 1),
    ("全細胞種：glucocorticoid 応答性遺伝子の上昇 ＝ 全身性ストレス、または採材時刻・ランの交絡。glucocorticoid は SASP・炎症遺伝子を抑制しうるため、老化シグネチャー低下の一因かもしれない（仮説）", 1),
], size=13)
bullets(s, 6.9, 1.3, 6.0, 5.0, [
    [B("原著との関係"), ("", {})],
    ("SenCat の価値（多細胞種・多刺激を同一条件で測ったカタログ、p53・NF-κB など経路レベルの共通性）は in vitro データで明確", 1),
    ("in vivo snRNA-seq への適用部分は、深度・ambient RNA・バッチに敏感で、精錬後スコアの特異性が未検証。p53 経路の上昇という点では本解析と一致", 1),
    [B("老化細胞を in vivo で同定するために必要なこと"), ("", {})],
    ("持続性：後期時点（D12 以降）でも残る状態か", 1),
    ("直接証拠：増殖停止（EdU など）、SA-β-gal、p16 / p21 レポーター", 1),
    ("ラベル非依存の指標と独立データでの評価（学習と評価の分離）", 1),
    ("細胞種ごとの senotype：共通シグネチャーではなく細胞種内の状態として定義", 1),
], size=13)
key(s, "「老化細胞か、急性ストレス応答細胞か」を区別できる実験・解析デザインが次の課題")
notes(s, "考察です。D1 から D6 の肺で確実に見えるのは、p53 依存の急性応答と、全身性のストレス応答を示唆する遺伝子群の変化です。p21 の誘導は多くの老化モデルで見られますが、それだけでは老化を意味しません。"
         "老化の表現型が確立するには一般に日から週の単位が必要とされ、肺では D12 のデータが欠けているため、老化へ移行したかどうかは判定できません。老化が起きていないと主張するものではありません。"
         "p53 標的の濃縮が全ての時点で有意だった aCap 内皮、gCap 内皮、AT1、肺胞マクロファージは、持続的な応答を示す候補として注目しています。"
         "SenCat の in vitro カタログとしての価値は明確ですが、in vivo の単一核データへの適用には、ラベルに依存しない指標と独立した検証が必要だと考えます。")

# ------------------------------------------------------------------ 18 limitations
s = slide("本解析の限界")
rows = [["区分", "限界", "影響と対処"],
        ["実験デザイン", "n = 2–3 ライブラリ / 時点（各 3 匹プール）。深度不均一。D2–D6 は D0 と別のシーケンスラン。採材時刻など未記載", "個体差は評価不能。D1（同一ラン）以外の対比はラン差を含む。検定はライブラリ単位"],
        ["公開データ", "filtered matrix のみ（raw / FASTQ 未使用）", f"SoupX / CellBender・empty droplet 再判定が不可 → DEG の約 {amb['all']['pct']:.0f}% が他細胞種マーカーと重なることを明示"],
        ["snRNA-seq", "細胞質 mRNA（SASP など）の感度が低い。低発現遺伝子（Cdkn2a など）は dropout", "「検出されない」は「発現していない」を意味しない"],
        ["注釈・組成", "免疫細胞の注釈が粗い（Myeloid は混合集団で、その DEG は組成変化を含みうる）。低品質クラスタ除外（" + f"{PCT_DROPPED:.0f}" + "%）が組成に影響", "組成変化は示唆に留めた"],
        ["統計手法", "ライブラリ単位の検定は名目 p 値（単一核スコア・組成は探索的）。マーカー検定は核単位の Welch t。doublet は期待率ベース。GSEA は遺伝子間相関を無視", "効果の方向と複数手法の一致で判断"],
        ["スコアの実装", "AUCell 型スコア・深度補正は本解析の Python 実装。p53 標的 24 遺伝子は文献知識から本解析で定義",
         f"Bioconductor AUCell と核ごとに r = {CMP['pearson_auc']:.2f}、R（AUCell + GAM）でも SenCat 陽性核は D0 {un_sen['D0']:.1f} → D6 {un_sen['D6']:.1f}%。感度分析で結論は不変。Hallmark p53 は D1 のみ有意"],
        ["クラスタリング", "Leiden は実行ごとに番号と境界がわずかに変動しうる"
         + (f"（独立 2 回の実行を一度比較：ARI = {TWO_RUNS['ari']:.2f}、両方の解析に残った核の細胞種ラベルは {TWO_RUNS['celltype_agreement_pct']:.1f}% 一致）" if TWO_RUNS else ""),
         "注釈に用いた割当を凍結して同梱" + ("。2 回の解析で主要な結論は不変" if TWO_RUNS else "")],
        ["原著手法の検証", "原著の R コードは無改変で実行したが、入力は本解析の QC 済みデータ、クラスタは本解析の細胞種（原著は Leiden 0.2）。未使用ライブラリでの検証は Python 再実装のみ",
         "原著の図の数値の再現ではない。list 間の相対比較を解釈" + (f"。粗い Leiden クラスタでも同様（D4 {rk_l03['D4']:.1f}%）" if rk_l03 else "")],
        ["対象", "肺のみ・D6 まで。D1_r3 と 3 クラスタの除外に対する感度分析は未実施", "腎臓（D12 あり）は次頁の第一候補"]]
table(s, 0.45, 1.3, 12.43, 4.95, rows, col_widths=[1.5, 5.9, 5.0], font=10)
key(s, "結論は「D6 まで・肺・この深度で検出できる範囲」に限定される")
notes(s, "限界です。最も大きいのは実験デザインで、時点あたり 2 から 3 ライブラリしかなく、深度のばらつきがあり、D2 以降は D0 と別のシーケンスランです。"
         "また filtered matrix しか使っていないため ambient RNA を十分に補正できていません。snRNA-seq は細胞質の mRNA の感度が低く、検出されないことは発現していないことを意味しません。"
         "原著手法の検証では著者の R コードをそのまま実行しましたが、入力データとクラスタは今回の解析のものですので、原著の図の数値を再現したわけではありません。結論は、D6 までの肺でこの深度で検出できる範囲に限定されます。")

# ------------------------------------------------------------------ 19 further analyses
s = slide("更に時間があれば解析・考察すること")
left = [
    [B("1. 腎臓データ（18 ライブラリ、D12 あり）"), ("：同一パイプラインで解析し、後期時点で老化シグネチャーが立ち上がるか、臓器間で応答の kinetics が異なるかを検証", {})],
    [B("2. ラベル非依存の老化様状態の同定"), ("：細胞種内サブクラスタリング（aCap 内皮の Cdkn1a-high 状態、AT2 → AT1 移行状態など）、「p53 標的の持続 + 増殖遺伝子の低下」の複合基準", {})],
    [B("3. 時系列モデリング"), ("：細胞種別の LRT / spline で一過性・持続性の応答を分類。転写因子活性（p53, GR, NF-κB, IRF）を decoupleR / SCENIC で推定", {})],
    [B("4. ambient RNA の補正"), ("：まず filtered matrix で DecontX、次に FASTQ から raw matrix を作り CellBender / SoupX、EmptyDrops の再判定、飽和度の評価 → マーカー重複 DEG の決着", {})],
]
right = [
    [B("5. 交絡の切り分け"), ("：glucocorticoid・概日遺伝子モジュールを共変量化。著者への採材時刻・ライブラリ作製バッチの確認", {})],
    [B("6. 細胞間相互作用"), ("：p53 応答細胞由来のリガンド（Gdf15 など）と受け手の推定（LIANA / CellPhoneDB）", {})],
    [B("7. 独立データでの benchmark"), ("：自然加齢（原著 Fig. 4H の公開データ）、p16 レポーターマウスの標識細胞などを正解ラベルに、老化シグネチャーを学習と評価を分離して比較", {})],
    [B("8. 手法の定量評価"), ("：原著の前処理（scDblFinder・Leiden 0.2）から通した再現、R 側でのライブラリ単位の交差検証、深度 down-sampling の感度曲線、pseudobulk の検出力評価", {})],
    [B("9. 実験への提案"), ("：後期時点（D12–D28）、EdU・SA-β-gal・p21 / p16 免疫染色との対応付け、空間トランスクリプトームで aCap 内皮の局在確認", {})],
]
bullets(s, 0.45, 1.3, 6.2, 5.0, left, size=13)
bullets(s, 6.9, 1.3, 6.0, 5.0, right, size=13)
key(s, "最優先は 1（腎臓・D12）と 4（ambient 補正）：今回の結論の一般性と頑健性を直接検証できる")
notes(s, "最後に、さらに時間があれば行いたい解析です。最優先は 2 つで、1 つ目は D12 を含む腎臓データを同じパイプラインで解析し、後期時点で老化シグネチャーが立ち上がるかを確認することです。"
         "2 つ目は ambient RNA を補正し、DEG のうち他の細胞種のマーカーと重なるものに決着をつけることです。"
         "そのほか、ラベルに依存しない老化様状態の同定、転写因子活性の推定、独立データでのシグネチャーの benchmark などを考えています。以上です。ご清聴ありがとうございました。")

# ------------------------------------------------------------------ appendix
s = slide("補足 1：解析環境と再現手順")
rows = [["ステップ", "スクリプト", "内容"],
        ["環境", "00_setup_env.sh, environment.explicit.txt", "conda 環境（同梱の一覧から全パッケージを同じ版・build で再構築）"],
        ["取得", "01–04", "GEO 行列、論文 XML（PMC）、著者コード・遺伝子 list（Zenodo）、MSigDB Hallmark。receipt に URL / sha256 / 取得時刻"],
        ["QC", "10_qc.py, 11_qc_plots.py", "ライブラリ別フィルタ、Scrublet、QC 図"],
        ["統合", "20_integrate_cluster.py, 21_cluster_report.py, 22_freeze_clustering.py", "HVG → PCA → Harmony → UMAP / Leiden、クラスタ報告書、クラスタ割当の凍結（22 は採用時に 1 回だけ実行。結果を同梱）"],
        ["注釈", "annotation.py, 30_annotate.py, 31_marker_evidence.py", "クラスタ → 細胞種の対応（根拠遺伝子付き）、マーカー、組成、根拠遺伝子の統計表"],
        ["DEG", "40_pseudobulk_deg.py", "pseudobulk、PyDESeq2、GSEA"],
        ["老化", "50_senescence_scores.py, 55_refinement_circularity_check.py", "AUCell 型スコア、深度補正、thinning、感度分析、精錬手順の検証（Python 再実装）"],
        ["原著コード", "90–95, r_run_authors_02.R", "R 環境の構築、Seurat オブジェクト化、原著 02 スクリプトの無改変実行（SenCat / ランダム / 参照入替）、Python との比較"],
        ["図・集計", "60–63, 70_summary_numbers.py", "全図、スライド用数値（summary.json）"],
        ["資料", "80_build_slides.py", "本スライドの生成（python-pptx）"]]
table(s, 0.45, 1.3, 12.43, 4.3, rows, col_widths=[1.2, 4.3, 6.9], font=11)
bullets(s, 0.45, 5.75, 12.4, 0.6, ["実行：bash code/run_steps.sh 10_qc.py 11_qc_plots.py 20_integrate_cluster.py …（Python の全工程で約 40 分、原著 R コードの実行 11 回に約 1.5 時間。36 core / 31 GB の Linux サーバーを使用）"], size=12)
notes(s, "補足資料です。コードの構成と再現手順をまとめています。")

s = slide("補足 2：クラスタ → 細胞種の対応と根拠遺伝子")
ann = [["細胞種", "核数", "根拠遺伝子", "細胞種", "核数", "根拠遺伝子"]]
# only the cited genes that pass the test in 31_marker_evidence.py (one-vs-rest log2FC > 1 and BH-adjusted p < 0.01)
ev = {k: ", ".join(v["supported"]) for k, v in A["marker_evidence"].items()}
n_ev = sum(len(v["supported"]) for v in A["marker_evidence"].values())
n_ev_all = n_ev + sum(len(v["not_supported"]) for v in A["marker_evidence"].values())
names = list(A["n_by_type"])
half = (len(names) + 1) // 2
for i in range(half):
    a = names[i]
    b = names[i + half] if i + half < len(names) else ""
    ann.append([a, f"{A['n_by_type'][a]:,}", ev[a], b, f"{A['n_by_type'][b]:,}" if b else "", ev.get(b, "")])
table(s, 0.45, 1.3, 12.43, 4.9, ann, col_widths=[2.0, 0.8, 3.4, 2.0, 0.8, 3.4], font=10.5)
textbox(s, 0.45, 6.3, 12.43, 0.6, [f"根拠遺伝子は、その細胞種 vs 他の全注釈核で log2FC > 1 かつ BH 補正 p < 0.01 を満たすもののみ掲載（候補 {n_ev_all} 遺伝子中 {n_ev}。"
                                   "全統計は results/annotation/celltype_marker_evidence.tsv）"], size=10.5, color=GREY)
notes(s, "各細胞種の核数と、注釈の根拠にした遺伝子の一覧です。挙げた遺伝子はすべて、その細胞種とそれ以外の核との比較で統計的に支持されることを確認しています。")

s = slide("補足 3：代表遺伝子の pseudobulk log2FC（細胞種 × 時点）")
picture(s, FIG / "deg_curated_genes.png", 0.45, 1.2, 7.4, 5.75)
bullets(s, 8.1, 1.35, 4.8, 4.5, [
    "灰色：発現が低く検定対象外（10 カウント以上のライブラリが 2 未満）",
    "Cdkn2a (p16)、Il6、Ccl2 は全細胞種で検定対象外、Mki67・Top2a は肺胞マクロファージでのみ検定可能 → snRNA-seq の感度の限界",
    "Igfbp3 は大半の細胞種で負方向（有意な低下は D1 に 3、D6 に 1 細胞種）。Igfbp7 も D2 以降は負方向が多い",
    "中皮細胞で interferon 応答遺伝子（Isg15, Ifit1, Ifit3）が全時点で正方向（log2FC 1.1–5.0、ただし有意ではない）",
    "肺胞マクロファージで細胞周期遺伝子が低下（Diaph3 は全時点で有意、Knl1・Mki67 は D2 で有意）",
], size=12)
notes(s, "代表的な遺伝子の log2 fold change の一覧です。")

s = slide("補足 4：SenCat スコア陽性（senescent-like）核の UMAP 上の分布")
picture(s, FIG / "sen_umap_by_day.png", 0.45, 1.2, 12.43, 2.8)
picture(s, FIG / "umap_by_day.png", 0.45, 4.0, 12.43, 2.7)
textbox(s, 0.45, 6.72, 12.43, 0.32, ["上段：色付きの点が SenCat スコア陽性核（色は細胞種）。図中の割合は各時点の全ライブラリの核をプールした値で、本文のライブラリ平均とはわずかに異なる。"
                                    "下段：時点別の全核（D1 は 2 ライブラリ）"], size=10.5, color=GREY)
notes(s, "SenCat スコア陽性核の分布と、時点別の UMAP です。陽性核は特定の細胞種や時点に集積していません。")

out = ROOT / "slides"
out.mkdir(exist_ok=True)
dst = out / "GSE302792_lung_snRNAseq_SUN_NINGYU.pptx"
cp = prs.core_properties
cp.author = cp.last_modified_by = "SUN NINGYU"
cp.title = "Doxorubicin 投与マウス肺 snRNA-seq の時系列解析（GSE302792）"
cp.subject, cp.keywords, cp.comments = "GSE302792 snRNA-seq reanalysis", "snRNA-seq; senescence; doxorubicin; lung", ""
cp.created = cp.modified = datetime.now(timezone.utc).replace(microsecond=0)   # the blank template carries its own (2013) dates
cp.revision = 1
# extended properties: the blank template of python-pptx still says "Macintosh PowerPoint, On-screen Show (4:3), 0 slides"
_app = [p for p in prs.part.package.iter_parts() if str(p.partname) == "/docProps/app.xml"]
assert len(_app) == 1, "docProps/app.xml not found in the template"
_app[0]._blob = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                 '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties">'
                 "<Application>python-pptx</Application><PresentationFormat>Widescreen</PresentationFormat>"
                 f"<Slides>{len(prs.slides)}</Slides><Notes>{len(prs.slides)}</Notes></Properties>").encode("utf-8")
prs.save(dst)
print("saved", dst, "slides:", len(prs.slides))
