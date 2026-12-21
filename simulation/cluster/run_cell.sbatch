#!/usr/bin/env bash
# One array task = one cell.  Arguments: RUN REPS CELL_LIST_FILE OUT  (submitted by cluster/submit.sh)
set -euo pipefail
source cluster/env.sh
cell=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$3")
Rscript --vanilla cluster/run_cell.R "$1" "$cell" "$2" "$4"
