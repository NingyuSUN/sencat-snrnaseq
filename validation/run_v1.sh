#!/usr/bin/env bash
cd "$(dirname "$0")" || exit 1
"$HOME/envs/bioevidence/bin/python" -m pip install -q scipy 2>&1 | tail -1
"$HOME/envs/bioevidence/bin/python" v1_recompute_slide_numbers.py > v1_recompute.log 2>&1
echo "exit=$?"; tail -5 v1_recompute.log | cut -c1-200; wc -l tables/recomputed.tsv 2>/dev/null
