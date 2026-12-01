#!/usr/bin/env bash
# Download the bibliographic records of the SenCat paper (PMID 42276073 = PMC13267859) into
# reference/papers/PMID42276073/ with a receipt (URL, HTTP status, bytes, sha256, UTC).
# The paper is used for reading only (methods, sample description); no analysis step parses it.
# The full text itself is fetched by 02b_fetch_paper_pmc.sh.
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
get "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:42276073%20AND%20SRC:MED&resultType=core&format=json" epmc_core.json
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=42276073&retmode=xml" pubmed.xml
get "https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?ids=42276073&format=json" idconv.json
