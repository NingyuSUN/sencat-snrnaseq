#!/usr/bin/env bash
cd "$(dirname "$0")" || exit 1
PY="$HOME/envs/bioevidence/bin/python"
"$PY" v1_recompute_slide_numbers.py > v1_recompute.log 2>&1 || { tail -8 v1_recompute.log; exit 1; }
"$PY" v2_validate_slide_claims.py > v2_validate.log 2>&1
echo "exit=$?"; grep -v -E '^\[ +admitted\]' v2_validate.log | cut -c1-330 | tail -70
grep -c -E '^\[ +admitted\]' v2_validate.log
