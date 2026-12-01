#!/usr/bin/env bash
cd "$(dirname "$0")" || exit 1
PY="$HOME/envs/bioevidence/bin/python"
grep -n -A22 "^def ground_record" "$HOME/envs/bioevidence/lib/python3.12/site-packages/bioevidence_validator/literature.py" | head -40
"$PY" v4_validate_paper_quotes.py ground > v4_ground.log 2>&1; echo "ground exit=$?"; tail -30 v4_ground.log | cut -c1-400
"$PY" v4_validate_paper_quotes.py validate > v4_validate.log 2>&1; echo "validate exit=$?"; cut -c1-330 v4_validate.log | tail -50
ls -la lit_snapshots | head
