#!/usr/bin/env bash
# Unpack the authors' Zenodo archives. Nothing is executed here. From the snRNA-seq archive (record 19203645),
# 04_prepare_signatures.py reads the gene lists and steps 93 / 94 run 00_helpers.R and 02_senescence_classification.R;
# the ML-marker workflow (record 20008425) was only read to understand how the SenCat lists were derived.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
Z="$ROOT/reference/zenodo"
mkdir -p "$Z/19203645/unpacked" "$Z/20008425/unpacked"
python3 -I -m zipfile -e "$Z/19203645/SenCat_snRNAseq_code.zip" "$Z/19203645/unpacked"
rm -rf "$Z/19203645/unpacked/__MACOSX"
find "$Z/19203645/unpacked" \( -name '._*' -o -name '.DS_Store' \) -delete
tar -xzf "$Z/20008425/wf-ml-markers-senescence-1.0.1.tar.gz" -C "$Z/20008425/unpacked"
echo "== snRNAseq code"; find "$Z/19203645/unpacked" -type f -printf '%s\t%P\n' | sort -k2
echo "== ML repo: $(find "$Z/20008425/unpacked" -type f | wc -l) files"
