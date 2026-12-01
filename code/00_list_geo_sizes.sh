#!/usr/bin/env bash
# List per-sample supplementary file sizes on the GEO FTP mirror (GSE302792).
set -euo pipefail
for i in $(seq 294 326); do
  curl -sS -m 60 "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9111nnn/GSM9111${i}/suppl/" \
    | grep -oE 'GSM[^"<]+(matrix.mtx|barcodes.tsv).gz</a> +[0-9-]+ +[0-9:]+ +[0-9.]+[KMG]?' \
    | sed -E 's/<\/a> +[0-9-]+ +[0-9:]+ +/ /' | tr '\n' ' '
  echo
done
