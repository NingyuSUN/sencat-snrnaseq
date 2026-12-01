#!/usr/bin/env bash
# Run one analysis step inside the project environment and keep a log.
# Usage: bash code/run.sh 10_qc.py [args...]
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
step="$1"; shift
LOGDIR="$ROOT/logs"; [ "${SC_TISSUE:-lung}" = lung ] || LOGDIR="$ROOT/logs_${SC_TISSUE}"
mkdir -p "$LOGDIR"
log="$LOGDIR/${step%.py}.log"
PY=""
for env in "${SC_ENV:-}" "$HOME/envs/sencat_sc"; do
  if [ -n "$env" ] && [ -x "$env/bin/python" ]; then PY="$env/bin/python"; export PATH="$env/bin:$PATH"; break; fi
done
[ -n "$PY" ] || { echo "analysis environment not found (see code/00_setup_env.sh)"; exit 2; }
N="${SC_THREADS:-8}"
export OMP_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N MKL_NUM_THREADS=$N NUMBA_NUM_THREADS=$N
export MPLCONFIGDIR="$LOGDIR/.mpl" PYTHONUNBUFFERED=1 PYTHONWARNINGS="ignore::FutureWarning"
cd "$ROOT/code"
/usr/bin/time -v -o "$log.time" "$PY" "$step" "$@" > "$log" 2>&1
status=$?
grep -E "Maximum resident|Elapsed" "$log.time" | sed 's/^\s*//'
echo "exit=$status log=$log"
exit $status
