#!/usr/bin/env bash
# Same as 93_run_authors_workflow.sh, with cv.glmnet fitting its folds in parallel (10 workers) and two runs at a time.
export GLMNET_WORKERS=10 JOBS=2
exec bash "$(cd "$(dirname "$0")" && pwd)/93_run_authors_workflow.sh"
