#!/usr/bin/env bash
# Full text of the SenCat paper from the NCBI PMC services (free copy PMC13267859), with a receipt.
# PMC13267859.efetch.xml is the copy that was read (02c_paper_xml_to_text.py turns it into plain text).
# The Europe PMC full-text XML and PDF routes answered HTTP 500 / 403 when this was set up (2026-11-18),
# so they are not used.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/reference/papers/PMID42276073"
mkdir -p "$OUT"
REC="$OUT/receipt.tsv"
[ -s "$REC" ] || printf 'file\turl\thttp_status\tbytes\tsha256\tutc\n' > "$REC"
get() { # url dest
  local st
  st=$(curl -sS -L -m 300 -A "Mozilla/5.0 (research-client)" -o "$OUT/$2" -w '%{http_code}' "$1")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$2" "$1" "$st" "$(stat -c %s "$OUT/$2")" \
    "$(sha256sum "$OUT/$2" | cut -d' ' -f1)" "$(date -u +%FT%TZ)" >> "$REC"
  [ "$st" = 200 ] || { echo "download failed (HTTP $st): $1" >&2; exit 1; }
  echo "$2 -> $st $(stat -c %s "$OUT/$2") bytes"
}
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=13267859&retmode=xml" PMC13267859.efetch.xml
python3 "$ROOT/code/02c_paper_xml_to_text.py" "$OUT/PMC13267859.efetch.xml" "$OUT/PMC13267859.text.md"
