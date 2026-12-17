#!/usr/bin/env bash
# Download the authors' public analysis code / gene lists (Zenodo records cited in the paper)
# into reference/zenodo/<record>/ with a receipt:
#   19203645  snRNA-seq code and signature files   (used: gene lists in step 04, R scripts in steps 93 / 94)
#   20008425  ML-marker workflow                    (read only, to see how the SenCat lists were derived)
#   19204600  proteomics code                       (read only, not used by this analysis)
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/reference/zenodo"
mkdir -p "$OUT"
REC="$OUT/receipt.tsv"
[ -s "$REC" ] || printf 'file\turl\thttp_status\tbytes\tsha256\tutc\n' > "$REC"
ok() { [ "$1" = 200 ] || { echo "download failed (HTTP $1): $2" >&2; exit 1; }; }
for rec in 19203645 19204600 20008425; do
  mkdir -p "$OUT/$rec"
  st=$(curl -sS -L -m 120 -o "$OUT/$rec/record.json" -w '%{http_code}' "https://zenodo.org/api/records/$rec")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$rec/record.json" "https://zenodo.org/api/records/$rec" "$st" \
    "$(stat -c %s "$OUT/$rec/record.json")" "$(sha256sum "$OUT/$rec/record.json" | cut -d' ' -f1)" "$(date -u +%FT%TZ)" >> "$REC"
  ok "$st" "record $rec"
  python3 - "$OUT/$rec/record.json" > "$OUT/$rec/files.tsv" <<'EOF'
import json, sys
r = json.load(open(sys.argv[1]))
print("#", r.get("metadata", {}).get("title"), file=sys.stderr)
for f in r.get("files", []):
    print(f["key"], f["size"], f["links"]["self"], sep="\t")
EOF
  cat "$OUT/$rec/files.tsv"
  while IFS=$'\t' read -r key size url; do
    [ -n "$key" ] || continue
    if [ "$size" -gt 300000000 ]; then echo "skip large $key ($size)"; continue; fi
    dest="$OUT/$rec/$(basename "$key")"
    st=$(curl -sS -L -m 1800 -o "$dest" -w '%{http_code}' "$url")
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$rec/$(basename "$key")" "$url" "$st" "$(stat -c %s "$dest")" \
      "$(sha256sum "$dest" | cut -d' ' -f1)" "$(date -u +%FT%TZ)" >> "$REC"
    ok "$st" "$key"
    echo "got $key ($st)"
  done < "$OUT/$rec/files.tsv"
  sleep 1
done
