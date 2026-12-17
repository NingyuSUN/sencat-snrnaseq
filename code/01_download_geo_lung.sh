#!/usr/bin/env bash
# Download the lung snRNA-seq count matrices of GSE302792 (GSM9111312-GSM9111326)
# from the NCBI GEO HTTPS mirror and write a receipt (URL, HTTP status, bytes, sha256, UTC).
# Usage: bash code/01_download_geo_lung.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/data/geo"
RECEIPT="$OUT/download_receipt.tsv"
mkdir -p "$OUT"
[ -s "$RECEIPT" ] || printf 'gsm\tfile\turl\thttp_status\tbytes\tsha256\tutc\n' > "$RECEIPT"

# series-level metadata (sample annotation) is kept next to the data
META_URL="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302792&targ=gsm&form=text&view=brief"
if [ ! -s "$OUT/GSE302792_gsm_brief.soft.txt" ]; then
  st=$(curl -sS -L -m 180 -o "$OUT/GSE302792_gsm_brief.soft.txt" -w '%{http_code}' "$META_URL")
  printf 'GSE302792\tGSE302792_gsm_brief.soft.txt\t%s\t%s\t%s\t%s\t%s\n' "$META_URL" "$st" \
    "$(stat -c %s "$OUT/GSE302792_gsm_brief.soft.txt")" \
    "$(sha256sum "$OUT/GSE302792_gsm_brief.soft.txt" | cut -d' ' -f1)" "$(date -u +%FT%TZ)" >> "$RECEIPT"
  [ "$st" = 200 ] || { echo "download failed (HTTP $st): $META_URL" >&2; exit 1; }
fi

for i in $(seq 312 326); do
  gsm="GSM9111${i}"
  base="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9111nnn/${gsm}/suppl/"
  mkdir -p "$OUT/$gsm"
  files=$(curl -sS -m 60 "$base" | grep -oE "${gsm}_[^\"<]+\.gz" | sort -u)
  for f in $files; do
    dest="$OUT/$gsm/$f"
    if [ -s "$dest" ] && grep -q "	${f}	" "$RECEIPT"; then
      echo "skip $f"; continue
    fi
    st=$(curl -sS -L -m 1800 --retry 3 -o "$dest" -w '%{http_code}' "${base}${f}")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$gsm" "$f" "${base}${f}" "$st" \
      "$(stat -c %s "$dest")" "$(sha256sum "$dest" | cut -d' ' -f1)" "$(date -u +%FT%TZ)" >> "$RECEIPT"
    [ "$st" = 200 ] || { echo "download failed (HTTP $st): ${base}${f}" >&2; exit 1; }
    echo "done $f ($st)"
  done
done
echo "ALL DONE"; wc -l "$RECEIPT"; du -sh "$OUT"
