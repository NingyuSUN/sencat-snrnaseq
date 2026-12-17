#!/usr/bin/env python3
"""Check what the deck says ABOUT THE PAPER with BioAI Evidence Validator's literature grounder.

Each statement the slides attribute to Anerillas et al. 2026 becomes one record (profile `general`) with a
verbatim quotation as evidence. `ground` (network step, NCBI E-utilities) resolves the publication and pins the
PMC JATS full text into validation/lit_snapshots; validation then checks offline that the identifier resolves,
that the paper is not retracted, that the title matches, and that every quotation occurs in the pinned text.

Usage: python v4_validate_paper_quotes.py ground|validate
"""
import csv
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

from bioevidence_validator import build_record
from bioevidence_validator.engine import RecordValidator
from bioevidence_validator.grounding import SnapshotStore, SourceBytesGrounder
from bioevidence_validator.literature import LiteratureGrounder, ground_record, http_fetch

V = Path(__file__).resolve().parent
SNAP = V / "lit_snapshots"
NOW = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
TITLE = "SenCat: Cataloging human cell senescence through multi-omic profiling of multiple senescent primary cell types"
URI = "pmcid:PMC13267859"
SCOPE_H, SCOPE_M = ["NCBITaxon:9606"], ["NCBITaxon:10090"]

# (slides, what the deck states, verbatim quotation from the paper, scope)
QUOTES = [
    ("3", "SenCat profiles transcriptomes and proteomes of 14 primary human cell types in over 30 senescence paradigms",
     "we profiled the transcriptomes and proteomes in 14 different primary human cell types undergoing over 30 senescence paradigms", SCOPE_H),
    ("3,17", "single dose of doxorubicin, 10 mg/kg, 3-month-old male mice; studied 8 days later",
     "Doxorubicin-induced senescence was triggered by a single dose of doxorubicin (10 mg/kg, Selleckchem) in 3-month-old male mice and studied 8 days later.", SCOPE_M),
    ("3", "drugs were given intraperitoneally", "All drugs used in the study were administered intraperitoneally with a maximum volume of 80 μL.", SCOPE_M),
    ("3", "C57BL/6 mice", "C57BL/6JN mice were provided the Inotiv 2018SX diet ad libitum", SCOPE_M),
    ("3", "one library is a pool of three mice", "Homogenates from three mice were combined to generate a pooled sample.", SCOPE_M),
    ("3", "10x Chromium GEM-X 3' v4 chemistry", "Chromium GEM-X Single Cell 3’ Kit v4", SCOPE_M),
    ("3", "Cell Ranger 9.0 with introns included", "Sequencing data were processed using Cell Ranger v9.0.0 (10x Genomics) with the --include-introns option enabled to support nuclear transcript detection.", SCOPE_M),
    ("3,5", "lung day-12 samples were excluded for technical issues and one day-1 replicate was removed as an outlier",
     "all Day 12 samples were excluded from downstream analyses because of technical issues, and one Day 1 replicate was additionally removed as an outlier after sample-level preprocessing", SCOPE_M),
    ("3", "the authors integrate with Harmony by sample", "integrated using Harmony, using sample identity as the integration variable", SCOPE_M),
    ("3", "the authors report accumulation of senescent cells over time, globally and per cell type (Fig. 4D-E)",
     "we visualized the dynamics of senescent cell accumulation in lung at both global and cell type-specific levels", SCOPE_M),
    ("3,16", "senescent cells are called above the 99th percentile of the reference (Day 0) cells of the same cluster",
     "the threshold was defined as the 99th percentile of corrected AUCell scores in the reference-condition cells from that same cluster", SCOPE_M),
    ("16", "genes up-regulated in Day 0 in any cluster are removed first", "retaining only genes that were not significantly upregulated in Day 0 in any cluster", SCOPE_M),
    ("16", "the refinement labels Day-0 cells non-senescent and all other cells senescent",
     "Reference-condition cells were labeled as non-senescent, whereas all other cells were initially labeled as senescent.", SCOPE_M),
    ("16", "only positively weighted predictors are kept", "only positively weighted predictors were retained", SCOPE_M),
    ("16", "the refined signature has up to 400 genes", "This strategy yielded a refined senescence signature of up to 400 genes.", SCOPE_M),
    ("3,16", "AUCell scores are depth-corrected with a GAM within each cluster",
     "we corrected these values using generalized additive models fitted separately within each cluster, using nCount_RNA as the sole covariate", SCOPE_M),
    ("13", "the authors report higher EMT (and p53, NF-kB, apoptosis, hypoxia) scores in senescent cells in vivo",
     "senescent cells displayed increased scores for pathways including p53, EMT, NF-κB, apoptosis, and hypoxia", SCOPE_M),
    ("5", "about 50 mg of lung tissue per sample", "approximately 50 mg of frozen tissue was processed per sample", SCOPE_M),
]


def drafts():
    for i, (slides, statement, quote, scope) in enumerate(QUOTES, 1):
        yield i, slides, statement, {
            "id": f"paper:claim-{i:02d}", "profile": "general", "uses": ["research_summary"],
            "statement": {"subject": {"id": "pmid:42276073", "label": "Anerillas et al. 2026 (SenCat)", "type": "publication"},
                          "predicate": "reports", "object": {"id": f"paper:claim-{i:02d}-text", "label": statement, "type": "reported_statement"},
                          "scope": scope},
            "sources": [{"id": "paper", "title": TITLE, "type": "publication", "uri": URI, "version": "PMC13267859", "retrieved_at": NOW,
                         "sha256": "0" * 64}],
            "evidence": [{"source": "paper", "locator": "full text", "text": quote, "type": "publication_result", "method": "llm_extraction", "scope": scope}],
        }


def main(mode):
    SNAP.mkdir(exist_ok=True)
    pinned_path = V / "paper_records_pinned.json"
    if mode == "ground":
        fetch = http_fetch()
        out = []
        for i, slides, statement, d in drafts():
            rec = build_record(d, base_dir=V)
            rec, _ = ground_record(rec, SNAP, fetch, NOW, resolver="ncbi")
            out.append(dict(i=i, slides=slides, statement=statement, record=rec))
        pinned_path.write_text(json.dumps(out, indent=1, ensure_ascii=False))
        cat = json.loads((SNAP / "literature.json").read_text())
        print("catalog keys:", list(cat)[:5])
        print(json.dumps(cat, indent=1)[:1500])
        return
    store = SnapshotStore.from_directory(SNAP)
    validator = RecordValidator(profile="general", grounders=[SourceBytesGrounder(store), LiteratureGrounder.from_directory(SNAP)])
    rows = []
    for item in json.loads(pinned_path.read_text()):
        rep = validator.validate(item["record"])
        bad = [f for f in rep["findings"] if f["severity"] != "warning"]
        verified = set()
        for g in validator.grounders:
            if hasattr(g, "verified_items"):
                verified |= set(g.verified_items(item["record"]))
        rows.append(dict(i=item["i"], slides=item["slides"], status=rep["overall_status"], quote_verified=bool(verified),
                         findings=" || ".join(f"{f['rule_id']}: {f['message']}" for f in bad), statement=item["statement"]))
        print(f"[{rep['overall_status']:>15}] verified={bool(verified)!s:5} slides {item['slides']:>5} #{item['i']:02d} {item['statement'][:80]}")
        for f in bad:
            print(f"      {f['rule_id']} {f['field_path']}: {f['message']}")
    with open(V / "paper_quotes_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print("TOTAL", dict(Counter(r["status"] for r in rows)), "| quotes verified:", sum(r["quote_verified"] for r in rows), "of", len(rows))

    # Outside the admission route: the validator pins full text only for openly licensed papers, and this one is a
    # PMC author manuscript without an open licence. The same matcher (`quote_in`, after `jats_blocks`) is therefore
    # also run on the PMC JATS XML saved locally with a receipt (reference/papers/PMID42276073/PMC13267859.efetch.xml).
    from bioevidence_validator.literature import jats_blocks, quote_in
    xml_path = V.parent / "reference" / "papers" / "PMID42276073" / "PMC13267859.efetch.xml"
    if not xml_path.exists():
        # The author manuscript is not redistributed with this repository.
        print("local PMC XML not present; fetch it with code/02b_fetch_paper_pmc.sh to repeat the local quotation check")
        return
    xml = xml_path.read_bytes()
    blocks = jats_blocks(xml)
    text = "\n".join(b[-1] for b in blocks)
    found = [(i, quote_in(q[2], text)) for i, q in enumerate(QUOTES, 1)]
    print(f"local PMC XML (sha256 {__import__('hashlib').sha256(xml).hexdigest()[:16]}, {len(blocks)} blocks): "
          f"{sum(ok for _, ok in found)} of {len(found)} quotations found verbatim; missing: {[i for i, ok in found if not ok]}")
    (V / "paper_quotes_local_check.tsv").write_text("i\tslides\tfound_in_local_pmc_xml\tquote\n" + "\n".join(
        f"{i}\t{QUOTES[i - 1][0]}\t{ok}\t{QUOTES[i - 1][2]}" for i, ok in found), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1])
