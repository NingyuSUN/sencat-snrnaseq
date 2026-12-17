#!/usr/bin/env bash
# Pin the Cell Ontology release (with a receipt) and run the cell-type validation.
cd "$(dirname "$0")" || exit 1
PY="${BIOEVIDENCE_PYTHON:-python3}"
P="$(cd .. && pwd)"
O="$P/reference/ontology"; mkdir -p "$O"
if [ ! -s "$O/cl.obo" ]; then
  url="https://purl.obolibrary.org/obo/cl.obo"
  st=$(curl -sS -L -m 600 -o "$O/cl.obo" -w '%{http_code}' "$url")
  printf 'file\turl\thttp_status\tbytes\tsha256\tutc\n%s\t%s\t%s\t%s\t%s\t%s\n' cl.obo "$url" "$st" "$(stat -c %s "$O/cl.obo")" \
    "$(sha256sum "$O/cl.obo" | cut -d' ' -f1)" "$(date -u +%FT%TZ)" > "$O/receipt.tsv"
fi
cat "$O/receipt.tsv" | cut -c1-200; grep -m2 -E '^(data-version|ontology):' "$O/cl.obo"
"$PY" v3_validate_celltypes.py > v3_celltypes.log 2>&1
echo "exit=$?"; cut -c1-300 v3_celltypes.log | tail -80
