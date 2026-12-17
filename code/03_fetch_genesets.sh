#!/usr/bin/env bash
# Download the MSigDB mouse Hallmark collection (MH, gene symbols) with a receipt.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/reference/genesets"
mkdir -p "$OUT"
REC="$OUT/receipt.tsv"
[ -s "$REC" ] || printf 'file\turl\thttp_status\tbytes\tsha256\tutc\n' > "$REC"
for f in mh.all.v2024.1.Mm.symbols.gmt; do
  url="https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/$f"
  st=$(curl -sS -L -m 300 -o "$OUT/$f" -w '%{http_code}' "$url")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$f" "$url" "$st" "$(stat -c %s "$OUT/$f")" \
    "$(sha256sum "$OUT/$f" | cut -d' ' -f1)" "$(date -u +%FT%TZ)" >> "$REC"
  [ "$st" = 200 ] || { echo "download failed (HTTP $st): $url" >&2; exit 1; }
  echo "$f -> $st, $(wc -l < "$OUT/$f") gene sets"
done
