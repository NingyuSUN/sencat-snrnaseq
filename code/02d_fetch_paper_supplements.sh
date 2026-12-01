#!/usr/bin/env bash
# Download the supplementary tables of the SenCat paper needed for the mouse snRNA-seq analysis
# (Table S4: ML markers, S5: published senescence signatures, S7: cluster markers) from the free PMC copy.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/reference/papers/PMID42276073"
REC="$OUT/receipt.tsv"
UA="Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/126.0 Safari/537.36"
get() { # url dest
  local st
  st=$(curl -sS -L -m 300 -A "$UA" -o "$OUT/$2" -w '%{http_code}' "$1")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$2" "$1" "$st" "$(stat -c %s "$OUT/$2" 2>/dev/null)" \
    "$(sha256sum "$OUT/$2" 2>/dev/null | cut -d' ' -f1)" "$(date -u +%FT%TZ)" >> "$REC"
  echo "$2 -> $st $(stat -c %s "$OUT/$2" 2>/dev/null) bytes; $(file -b "$OUT/$2" | cut -c1-60)"
}
for n in 5 6 8 1; do
  ext=xlsx; [ "$n" = 1 ] && ext=pdf
  f="NIHMS2180541-supplement-${n}.${ext}"
  get "https://pmc.ncbi.nlm.nih.gov/articles/instance/13267859/bin/${f}" "$f"
  sleep 1
done
# Europe PMC mirror of the same supplementary files (fallback)
get "https://europepmc.org/articles/PMC13267859/bin/NIHMS2180541-supplement-5.xlsx" "epmc_NIHMS2180541-supplement-5.xlsx"
