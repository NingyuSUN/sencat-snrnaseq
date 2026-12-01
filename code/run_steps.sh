#!/usr/bin/env bash
# Run several steps in order (stops at the first failure) and record progress in logs/pipeline.status.
# Usage: bash code/run_steps.sh 10_qc.py 11_qc_plots.py 20_integrate_cluster.py ...
#        (an argument ending in .sh is run with bash, e.g. 00_setup_env.sh)
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
LOGDIR="$ROOT/logs"; [ "${SC_TISSUE:-lung}" = lung ] || LOGDIR="$ROOT/logs_${SC_TISSUE}"
mkdir -p "$LOGDIR"
ST="$LOGDIR/pipeline.status"
echo "START $(date -u +%FT%TZ) $*" > "$ST"
for step in "$@"; do
  echo "RUN   $(date -u +%FT%TZ) $step" >> "$ST"
  if [[ "$step" == *.sh ]]; then
    bash "$ROOT/code/$step" > "$LOGDIR/${step%.sh}.log" 2>&1
  else
    bash "$ROOT/code/run.sh" "$step" >> "$ST" 2>&1
  fi
  rc=$?
  if [ $rc -ne 0 ]; then echo "FAIL  $(date -u +%FT%TZ) $step rc=$rc" >> "$ST"; exit $rc; fi
  echo "OK    $(date -u +%FT%TZ) $step" >> "$ST"
done
echo "ALLDONE $(date -u +%FT%TZ)" >> "$ST"
