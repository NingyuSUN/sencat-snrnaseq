#!/usr/bin/env bash
cd "$(dirname "$0")" || exit 1
PY="${BIOEVIDENCE_PYTHON:-python3}"
"$PY" v4_validate_paper_quotes.py ground > v4_ground.log 2>&1; echo "ground exit=$?"; tail -30 v4_ground.log | cut -c1-400
"$PY" v4_validate_paper_quotes.py validate > v4_validate.log 2>&1; echo "validate exit=$?"; cut -c1-330 v4_validate.log | tail -50
ls -la lit_snapshots | head
