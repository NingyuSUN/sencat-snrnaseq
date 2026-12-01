#!/usr/bin/env bash
# Download the kidney snRNA-seq count matrices of GSE302792 (the 18 samples titled "Kidney N" in the GEO SOFT
# file written by 01_download_geo_lung.sh) from the NCBI GEO HTTPS mirror, with a receipt line per file
# (URL, HTTP status, bytes, sha256, UTC) appended to data/geo/download_receipt.tsv.
# Usage: bash code/01b_download_geo_kidney.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/data/geo"
RECEIPT="$OUT/download_receipt.tsv"
SOFT="$OUT/GSE302792_gsm_brief.soft.txt"
[ -s "$SOFT" ] || { echo "missing $SOFT: run code/01_download_geo_lung.sh first" >&2; exit 1; }
[ -s "$RECEIPT" ] || printf 'gsm\tfile\turl\thttp_status\tbytes\tsha256\tutc\n' > "$RECEIPT"

GSMS=$(tr -d '\r' < "$SOFT" | awk '/^\^SAMPLE = /{g=$3} /^!Sample_title = Kidney/{print g}' | sort -u)   # the SOFT file has CRLF line ends
echo "kidney samples: $(echo "$GSMS" | wc -w)"
[ "$(echo "$GSMS" | wc -w)" -eq 18 ] || { echo "expected 18 kidney samples" >&2; exit 1; }

for gsm in $GSMS; do
  base="https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:7}nnn/${gsm}/suppl/"
  mkdir -p "$OUT/$gsm"
  files=$(curl -sS -m 60 "$base" | grep -oE "${gsm}_[^\"<]+\.gz" | sort -u)
  [ -n "$files" ] || { echo "no files listed for $gsm at $base" >&2; exit 1; }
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
