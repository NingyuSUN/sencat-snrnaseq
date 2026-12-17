#!/usr/bin/env python3
"""Check the cell-type annotation with BioAI Evidence Validator: every annotated cell type is one record
"cluster group has_cell_type <Cell Ontology term>", supported by the marker genes the deck lists for it
(appendix slide 21). Grounders:
  * OntologyGrounder  - the CL term exists, is current, is a cell type and carries the stated label;
  * TableGrounder     - each listed marker has a row for that cell type in the pinned evidence table
                        (results/annotation/celltype_marker_evidence.tsv, written by 31_marker_evidence.py from
                        the complete one-vs-rest test) and that row says supported=True
                        (log2FC > 1 and BH-adjusted p < 0.01). The first version of this check used the
                        top-100 marker table, in which 22 cited canonical markers could not be found;
  * SourceBytesGrounder.
Genes are mouse symbols; the validator's GeneGrounder covers human HGNC symbols only and is not used.

The CL identifiers in ATTEMPTS[0] were proposed from memory; later attempts apply the validator's feedback.
Output: validation/celltype_report.json, celltype_summary.tsv
"""
import csv
import hashlib
import json
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

from bioevidence_validator import build_record
from bioevidence_validator.engine import RecordValidator
from bioevidence_validator.grounding import SnapshotStore, SourceBytesGrounder
from bioevidence_validator.identifiers import Ontology, OntologyGrounder
from bioevidence_validator.tables import TableGrounder

V = Path(__file__).resolve().parent
P = V.parent
NOW = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
SCOPE = ["NCBITaxon:10090"]
MARKERS = P / "results" / "annotation" / "celltype_marker_evidence.tsv"
CL = P / "reference" / "ontology" / "cl.obo"

# cell type -> (CL id, CL label) ; first attempt = proposal from memory
ATTEMPT1 = {
    "AT1": ("CL:0002062", "pulmonary alveolar type 1 cell"), "AT2": ("CL:0002063", "pulmonary alveolar type 2 cell"),
    "Club": ("CL:0000158", "club cell"), "Ciliated": ("CL:1000271", "lung ciliated cell"),
    "Neuroendocrine/neural": ("CL:1000223", "lung neuroendocrine cell"),
    "gCap EC": ("CL:4028002", "alveolar capillary type 1 endothelial cell"), "aCap EC": ("CL:4028003", "alveolar capillary type 2 endothelial cell"),
    "Arterial EC": ("CL:1001568", "pulmonary artery endothelial cell"), "Venous EC": ("CL:0002543", "vein endothelial cell"),
    "Lymphatic EC": ("CL:0002138", "endothelial cell of lymphatic vessel"),
    "Alveolar fibroblast": ("CL:4028004", "alveolar type 1 fibroblast cell"), "Adventitial fibroblast": ("CL:4028006", "alveolar adventitial fibroblast"),
    "Hhip+ myofibroblast": ("CL:0000186", "myofibroblast cell"), "Pericyte": ("CL:0000669", "pericyte"),
    "Smooth muscle": ("CL:0000192", "smooth muscle cell"), "Mesothelial": ("CL:0000077", "mesothelial cell"),
    "Cardiomyocyte (PV)": ("CL:0000746", "cardiac muscle cell"), "Alveolar macrophage": ("CL:0000583", "alveolar macrophage"),
    "Myeloid (mono/neut/IM)": ("CL:0000763", "myeloid cell"), "T/NK cell": ("CL:0000542", "lymphocyte"), "B cell": ("CL:0000236", "B cell"),
}
# markers listed on appendix slide 21 (transcribed from the slide text)
SLIDE_MARKERS = {
    "AT1": "Rtkn2, Col4a3, Hopx, Clic5, Ager", "AT2": "Lamp3, Slc34a2, Sftpb, Etv5, Abca3", "Club": "Cyp2f2, Scgb1a1, Scgb3a2, Bpifa1",
    "Ciliated": "Cfap299, Dnah12, Dnah5, Foxj1", "Neuroendocrine/neural": "Calca, Ascl1, Nrxn1, Piezo2", "gCap EC": "Kit, Gpihbp1, Cd93, Sema3c",
    "aCap EC": "Car4, Ednrb, Kdr, Kitl", "Arterial EC": "Bmx, Gja5, Efnb2", "Venous EC": "Slc6a2, Vwf, Vegfc", "Lymphatic EC": "Reln, Mmrn1, Prox1, Flt4",
    "Alveolar fibroblast": "Col13a1, Fgf10, Itga8, Inmt", "Adventitial fibroblast": "Col14a1, Dcn, Dpt, Col1a1", "Hhip+ myofibroblast": "Hhip, Aspn, Grem2",
    "Pericyte": "Trpc6, Pde5a, Gucy1a1, Cspg4", "Smooth muscle": "Acta2, Myh11, Tagln, Cnn1", "Mesothelial": "Muc16, Gpm6a, Bnc2, Wt1",
    "Cardiomyocyte (PV)": "Myh6, Myl7, Myl4, Tnnt2", "Alveolar macrophage": "Pparg, Mrc1, Chil3, Itgax", "Myeloid (mono/neut/IM)": "F13a1, Ccr2, Csf3r, Lyn",
    "T/NK cell": "Skap1, Themis, Bcl11b, Cd247", "B cell": "Bank1, Pax5, Ebf1, Cd79a",
}
PROFILE = """id: lung-celltype
version: 0.1.0
description: Cell-type annotation of a group of snRNA-seq clusters from its marker genes; a marker counts only when the
  table grounder has found it among the group's significant markers in the pinned marker table.
predicates:
- has_cell_type
subject_types:
- cell_cluster
object_types:
- cell_type
uses:
  research_summary:
    required_evidence_types:
    - marker_gene
    verified_evidence_types:
    - marker_gene
    require_human_acceptance: false
    allow_llm_only: true
    allow_string_match_only: false
"""


def run(mapping, tag, validator):
    out = []
    for ct, (cid, label) in mapping.items():
        genes = [g.strip() for g in SLIDE_MARKERS[ct].split(",")]
        draft = {
            "id": "lung:" + "".join(c if c.isalnum() else "-" for c in ct), "profile": "lung-celltype", "uses": ["research_summary"],
            "statement": {"subject": {"id": "lung:group-" + "".join(c if c.isalnum() else "-" for c in ct), "label": f"annotated group '{ct}'", "type": "cell_cluster"},
                          "predicate": "has_cell_type", "object": {"id": cid, "label": label, "type": "cell_type"}, "scope": SCOPE},
            "sources": [{"id": "markers", "title": "Evidence table of the cited canonical markers (31_marker_evidence.py)", "type": "dataset_snapshot",
                         "version": "2026-11-18", "retrieved_at": NOW, "file": str(MARKERS)}],
            "evidence": [{"source": "markers", "locator": f"cell_type={ct};gene={g}", "text": "supported=True", "type": "marker_gene", "method": "llm_extraction", "scope": SCOPE} for g in genes],
        }
        rep = validator.validate(build_record(draft, base_dir="/"))
        bad = [f for f in rep["findings"] if f["severity"] != "warning"]
        out.append(dict(attempt=tag, cell_type=ct, cl_id=cid, cl_label=label, status=rep["overall_status"], n_markers=len(genes),
                        findings=" || ".join(f"{f['rule_id']}: {f['message']}" for f in bad)))
        print(f"[{tag}] [{rep['overall_status']:>15}] {ct:24s} {cid} {label}")
        for f in bad:
            print(f"        {f['rule_id']} {f['field_path']}: {f['message']}")
    return out


def main():
    snap = V / "snapshots"
    snap.mkdir(exist_ok=True)
    shutil.copy(MARKERS, snap / (hashlib.sha256(MARKERS.read_bytes()).hexdigest() + ".tsv"))
    (V / "lung-celltype.yaml").write_text(PROFILE)
    onto = Ontology.from_obo(CL.read_bytes())
    store = SnapshotStore.from_directory(snap)
    validator = RecordValidator(profile=V / "lung-celltype.yaml", grounders=[
        SourceBytesGrounder(store), TableGrounder(store, ["marker_gene"]), OntologyGrounder([onto], roots={"cell_type": ["CL:0000000"]})])
    print("ontology:", validator.grounders[2].name, "| cl.obo sha256", hashlib.sha256(CL.read_bytes()).hexdigest()[:16])
    rows = run(ATTEMPT1, "attempt1", validator)
    fix = V / "celltype_attempt2.json"
    if fix.exists():   # corrections written after reading the validator's feedback on attempt 1
        d = json.loads(fix.read_text())
        global SLIDE_MARKERS
        SLIDE_MARKERS = {**SLIDE_MARKERS, **d.get("markers", {})}
        rows += run({**ATTEMPT1, **{k: tuple(v) for k, v in d.get("terms", {}).items()}}, "attempt2", validator)
    with open(V / "celltype_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    for tag in sorted({r["attempt"] for r in rows}):
        print(tag, dict(Counter(r["status"] for r in rows if r["attempt"] == tag)))


if __name__ == "__main__":
    sys.exit(main())
