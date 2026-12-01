"""Offline contract tests for committed results, scripts, SVG assets, and public hygiene."""
from __future__ import annotations

import ast
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load_hygiene_module():
    spec = importlib.util.spec_from_file_location(
        "check_public_hygiene", ROOT / "tools" / "check_public_hygiene.py"
    )
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _read_tsv(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_public_hygiene_zero_findings():
    hygiene = _load_hygiene_module()
    scanned, findings = hygiene.scan_repo(ROOT, check_links=True)
    assert scanned >= 100
    assert findings == [], f"Unexpected hygiene findings: {findings}"


def test_hygiene_guard_catches_leaks_and_broken_links(tmp_path: Path):
    hygiene = _load_hygiene_module()
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    (tmp_path / "README.md").write_text(
        "See [missing](docs/NOPE.md) and path /" + "home/alice/secret.txt\n",
        encoding="utf-8",
    )
    (tmp_path / ("env_" + "sv" + "002.txt")).write_text("clean\n", encoding="utf-8")
    _, findings = hygiene.scan_repo(tmp_path, check_links=True)
    codes = {str(item["code"]) for item in findings}
    assert "personal-path" in codes
    assert "filename-private-identifier" in codes
    assert any(c.startswith("broken-link:") for c in codes)


def test_lung_summary_matches_committed_tables():
    summary = json.loads((ROOT / "results" / "summary.json").read_text(encoding="utf-8"))
    r_summary = json.loads((ROOT / "results" / "r_check" / "summary.json").read_text(encoding="utf-8"))
    assert summary["r_check"] == r_summary

    qc_rows = _read_tsv(ROOT / "results" / "qc" / "sample_qc_summary.tsv")
    assert len(qc_rows) == summary["qc"]["n_libraries"] == 15
    assert summary["qc"]["n_libraries_analysed"] == 14
    assert sum(int(r["n_cellranger"]) for r in qc_rows) == summary["qc"]["n_barcodes"] == 145410
    assert sum(int(r["n_kept"]) for r in qc_rows) == summary["qc"]["n_after_qc"] == 127744

    ct_rows = _read_tsv(ROOT / "results" / "annotation" / "celltype_qc.tsv")
    assert len(ct_rows) == summary["annotation"]["n_cell_types"] == 21
    assert sum(int(r["n"]) for r in ct_rows) == summary["annotation"]["n_nuclei"] == 98852

    deg_rows = _read_tsv(ROOT / "results" / "deg" / "deg_summary.tsv")
    assert len(deg_rows) == summary["deg"]["n_tests"] == 76
    assert summary["deg"]["Cdkn1a"]["n_up_by_contrast"]["D1_vs_D0"] == "18/18"
    assert summary["deg"]["Cdkn1a"]["n_sig_up_by_contrast"]["D1_vs_D0"] == 6

    gsea_rows = _read_tsv(ROOT / "results" / "deg" / "gsea_all.tsv")
    p53_pos = [
        r for r in gsea_rows
        if r["Term"] == "p53_targets_core" and float(r["NES"]) > 0 and float(r["FDR q-val"]) < 0.05
    ]
    sencat_pos = [
        r for r in gsea_rows
        if r["Term"] == "SenCat_ML_all" and float(r["NES"]) > 0 and float(r["FDR q-val"]) < 0.05
    ]
    assert len(p53_pos) == summary["gsea"]["p53_targets_core"]["n_pos_sig"] == 35
    assert summary["gsea"]["p53_targets_core"]["n"] == 60
    assert summary["gsea"]["p53_targets_core"]["n_neg_sig"] == 0
    assert len(sencat_pos) == summary["gsea"]["SenCat_ML_all"]["n_pos_sig"] == 0
    assert summary["gsea"]["SenCat_ML_all"]["n"] == 76

    sen = summary["senescence"]
    assert math.isclose(sen["rho_raw_all"], 0.65, abs_tol=1e-6)
    assert math.isclose(sen["rho_adj_all"], -0.01, abs_tol=1e-6)
    assert math.isclose(sen["pct_sen_like_by_day"]["D0"], 1.0175, abs_tol=1e-4)
    assert math.isclose(sen["pct_sen_like_by_day"]["D1"], 1.8611, abs_tol=1e-4)
    assert math.isclose(sen["pct_sen_like_by_day"]["D6"], 0.9387, abs_tol=1e-4)
    assert sen["sen_like_trend_p"] > 0.4

    assert math.isclose(r_summary["by_day"]["sencat_refD0"]["D0"], 1.117, abs_tol=1e-3)
    assert math.isclose(r_summary["by_day"]["sencat_refD0"]["D4"], 7.415, abs_tol=1e-3)
    assert math.isclose(r_summary["by_day"]["random"]["D4"], 8.0878, abs_tol=1e-3)
    assert math.isclose(r_summary["by_day"]["sencat_refD6_mirror"]["D0"], 5.5926, abs_tol=1e-3)
    assert math.isclose(r_summary["by_day"]["sencat_refD6_mirror"]["D1"], 11.7535, abs_tol=1e-3)
    assert math.isclose(r_summary["aucell_r_vs_python"]["pct_calls_identical"], 99.3, abs_tol=1e-2)


def test_kidney_summary_matches_committed_tables():
    summary = json.loads((ROOT / "results_kidney" / "summary.json").read_text(encoding="utf-8"))
    r_summary = json.loads((ROOT / "results_kidney" / "r_check" / "summary.json").read_text(encoding="utf-8"))
    assert summary["r_check"] == r_summary

    qc_rows = _read_tsv(ROOT / "results_kidney" / "qc" / "sample_qc_summary.tsv")
    assert len(qc_rows) == summary["qc"]["n_libraries"] == 18
    assert summary["qc"]["n_libraries_analysed"] == 18
    assert sum(int(r["n_cellranger"]) for r in qc_rows) == summary["qc"]["n_barcodes"] == 216423
    assert sum(int(r["n_kept"]) for r in qc_rows) == summary["qc"]["n_after_qc"] == 181879

    ct_rows = _read_tsv(ROOT / "results_kidney" / "annotation" / "celltype_qc.tsv")
    assert len(ct_rows) == summary["annotation"]["n_cell_types"] == 22
    assert sum(int(r["n"]) for r in ct_rows) == summary["annotation"]["n_nuclei"] == 161832

    deg_rows = _read_tsv(ROOT / "results_kidney" / "deg" / "deg_summary.tsv")
    assert len(deg_rows) == summary["deg"]["n_tests"] == 103

    gsea_rows = _read_tsv(ROOT / "results_kidney" / "deg" / "gsea_all.tsv")
    p53_pos = [
        r for r in gsea_rows
        if r["Term"] == "p53_targets_core" and float(r["NES"]) > 0 and float(r["FDR q-val"]) < 0.05
    ]
    sencat_pos = [
        r for r in gsea_rows
        if r["Term"] == "SenCat_ML_all" and float(r["NES"]) > 0 and float(r["FDR q-val"]) < 0.05
    ]
    assert len(p53_pos) == summary["gsea"]["p53_targets_core"]["n_pos_sig"] == 65
    assert summary["gsea"]["p53_targets_core"]["by_contrast"]["D1_vs_D0"]["pos_sig"] == 17
    assert summary["gsea"]["p53_targets_core"]["by_contrast"]["D12_vs_D0"]["pos_sig"] == 3
    assert len(sencat_pos) == summary["gsea"]["SenCat_ML_all"]["n_pos_sig"] == 1
    assert summary["gsea"]["SenCat_ML_all"]["n"] == 103

    sen = summary["senescence"]
    assert math.isclose(sen["rho_raw_all"], 0.44, abs_tol=1e-6)
    assert math.isclose(sen["rho_adj_all"], 0.0, abs_tol=1e-6)
    assert math.isclose(sen["pct_sen_like_by_day"]["D0"], 1.0166, abs_tol=1e-4)
    assert math.isclose(sen["pct_sen_like_by_day"]["D12"], 1.444, abs_tol=1e-4)
    assert math.isclose(sen["sen_like_trend_p"], 0.8170, abs_tol=1e-3)

    assert math.isclose(r_summary["by_day"]["sencat_refD0"]["D0"], 1.0713, abs_tol=1e-3)
    assert math.isclose(r_summary["by_day"]["sencat_refD0"]["D6"], 19.9795, abs_tol=1e-3)
    assert math.isclose(r_summary["by_day"]["random"]["D6"], 15.7773, abs_tol=1e-3)
    assert math.isclose(r_summary["by_day"]["sencat_refD12_mirror"]["D12"], 1.0093, abs_tol=1e-3)
    assert math.isclose(r_summary["aucell_r_vs_python"]["pct_calls_identical"], 98.85, abs_tol=1e-2)


def test_authors_zenodo_code_sha256_integrity():
    zenodo_dir = ROOT / "reference" / "zenodo" / "19203645" / "unpacked" / "SenCat_snRNAseq_code" / "snRNAseq"
    for res_dir in (ROOT / "results" / "r_check", ROOT / "results_kidney" / "r_check"):
        sha_lines = (res_dir / "authors_code" / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        assert len(sha_lines) == 3
        for line in sha_lines:
            expected_sha, fname = line.split()
            copied_sha = hashlib.sha256((res_dir / "authors_code" / fname).read_bytes()).hexdigest()
            zenodo_sha = hashlib.sha256((zenodo_dir / fname).read_bytes()).hexdigest()
            assert copied_sha == expected_sha == zenodo_sha


def test_frozen_clusterings_and_figures_present():
    for rel, expected_rows in [
        ("code/frozen/cluster_assignments.tsv.gz", 117938),
        ("code/frozen/kidney/cluster_assignments.tsv.gz", 181879),
    ]:
        with gzip.open(ROOT / rel, "rt", encoding="utf-8") as fh:
            header = fh.readline().strip().split("\t")
            n_rows = sum(1 for _ in fh)
        assert {"barcode", "cluster", "umap1", "umap2"}.issubset(header)
        assert n_rows == expected_rows

    lung_figs = sorted(p.name for p in (ROOT / "figures").glob("*.png"))
    kidney_figs = sorted(p.name for p in (ROOT / "figures_kidney").glob("*.png"))
    assert len(lung_figs) == 20
    assert lung_figs == kidney_figs
    for folder in ("figures", "figures_kidney"):
        for name in lung_figs:
            raw = (ROOT / folder / name).read_bytes()
            assert raw.startswith(b"\x89PNG\r\n\x1a\n") and len(raw) > 1024


def test_python_and_shell_scripts_syntax():
    py_dirs = [ROOT / "code", ROOT / "validation", ROOT / "tools", ROOT / "tests"]
    py_files = [p for d in py_dirs for p in sorted(d.glob("*.py"))]
    assert len(py_files) >= 25
    for py_file in py_files:
        ast.parse(py_file.read_text(encoding="utf-8"), filename=str(py_file))

    sh_files = sorted((ROOT / "code").glob("*.sh")) + sorted((ROOT / "validation").glob("*.sh"))
    assert len(sh_files) >= 10
    for sh_file in sh_files:
        proc = subprocess.run(["bash", "-n", str(sh_file)], capture_output=True, text=True, check=False)
        assert proc.returncode == 0, f"bash -n failed for {sh_file}: {proc.stderr}"


def test_common_tissue_cli_contract():
    assert len(_read_tsv(ROOT / "results" / "qc" / "sample_sheet.tsv")) == 15
    assert len(_read_tsv(ROOT / "results_kidney" / "qc" / "sample_sheet.tsv")) == 18

    # Verify SC_TISSUE contract in code/common.py when scientific base deps are installed.
    pytest.importorskip("pandas")
    pytest.importorskip("scipy")
    pytest.importorskip("matplotlib")

    for tissue, expected_late, expected_res in [
        ("lung", "D6", "results"),
        ("kidney", "D12", "results_kidney"),
    ]:
        env = {**os.environ, "SC_TISSUE": tissue}
        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                "import common; print(common.TISSUE, common.LATE_DAY, common.RES.name, len(common.EXCLUDED_LIBRARIES))",
            ],
            cwd=ROOT / "code",
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        expected_excl = "1" if tissue == "lung" else "0"
        assert proc.stdout.strip() == f"{tissue} {expected_late} {expected_res} {expected_excl}"

    bad_proc = subprocess.run(
        [sys.executable, "-c", "import common"],
        cwd=ROOT / "code",
        env={**os.environ, "SC_TISSUE": "liver"},
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad_proc.returncode != 0
    assert "SC_TISSUE must be lung or kidney" in bad_proc.stderr


def test_hero_svg_and_public_docs_contracts():
    svg_path = ROOT / "docs" / "assets" / "hero-overview.svg"
    assert svg_path.is_file(), "Missing docs/assets/hero-overview.svg"
    svg_text = svg_path.read_text(encoding="utf-8")
    assert "<foreignObject" not in svg_text
    assert "@import" not in svg_text
    cleaned_svg = svg_text.replace('xmlns="http://www.w3.org/2000/svg"', "")
    assert "http://" not in cleaned_svg and "https://" not in cleaned_svg

    tree = ET.fromstring(svg_text)
    assert tree.attrib.get("viewBox") == "0 0 960 460"
    assert tree.attrib.get("width") == "960"
    assert tree.attrib.get("height") == "460"

    font_sizes = [float(m) for m in re.findall(r'font-size="([0-9.]+)"', svg_text)]
    assert font_sizes, "Expected explicit font-size attributes in hero-overview.svg"
    assert min(font_sizes) >= 13.0, f"Font size below 13px floor found: {min(font_sizes)}"

    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    readme_lines = readme.splitlines()
    assert 95 <= len(readme_lines) <= 125, f"Expected README ~95-120 lines, got {len(readme_lines)}"
    assert "docs/assets/hero-overview.svg" in readme
    assert "docs/LIMITATIONS.md" in readme
    for verified_token in ("98,852", "161,832", "35/60", "65/85", "0/76", "1/103", "7.4%", "8.1%", "20.0%", "15.8%"):
        assert verified_token in readme, f"Missing verified metric {verified_token} in README.md"
    assert (ROOT / "docs" / "LIMITATIONS.md").is_file()
    assert "MIT License" in (ROOT / "LICENSE").read_text(encoding="utf-8")
    assert "cff-version: 1.2.0" in (ROOT / "CITATION.cff").read_text(encoding="utf-8")
