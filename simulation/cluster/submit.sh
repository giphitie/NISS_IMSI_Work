#!/usr/bin/env bash
# Run the simulation on a Slurm cluster.  From the simulation folder:
#   bash cluster/submit.sh check   RUN          # ~2 min on the login node: packages, data, one quick fit
#   bash cluster/submit.sh test    RUN          # 2 cells x 4 replications on compute nodes (timing)
#   bash cluster/submit.sh run     RUN [REPS]   # every cell of RUN (default REPS = 200)
#   bash cluster/submit.sh status  RUN
#   bash cluster/submit.sh collect RUN          # -> results/RUN/  (same as Rscript scripts/03_collect.R RUN)
# RUN = main | dmlsy | smalleffect | dmlcheck  (see R/runs.R).  Edit cluster/env.sh first.
# Resources per array task (override before calling): CPUS=16 MEM=64G WALLTIME=24:00:00 CONCURRENCY=20
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source cluster/env.sh
mkdir -p logs runs
action="${1:?action: check|test|run|status|collect}"; run="${2:?RUN: main|dmlsy|smalleffect|dmlcheck}"
common=(--parsable --account="$ACCOUNT" --partition="$PARTITION" --chdir="$PWD")
cells_of() { Rscript --vanilla -e "source('R/runs.R'); def <- load_run('$run'); cat(def\$cells())" | tail -n 1; }
submit_cells() {   # ID REPS CELLS...
  local id="$1" reps="$2"; shift 2
  mkdir -p "runs/$id"; printf "%s\n" "$@" > "runs/$id/cells_requested.txt"
  sbatch "${common[@]}" --job-name="sim_$id" --array="1-$#%${CONCURRENCY:-20}" \
    --cpus-per-task="${CPUS:-16}" --mem="${MEM:-64G}" --time="${WALLTIME:-24:00:00}" \
    --output="logs/sim_${id}_%A_%a.out" --error="logs/sim_${id}_%A_%a.err" \
    cluster/run_cell.sbatch "$run" "$reps" "runs/$id/cells_requested.txt" "$id"
}
case "$action" in
  check)
    FAST=1 Rscript --vanilla scripts/01_quick_check.R ;;
  test)
    # quick forests (FAST=1), first and last cell, 4 replications -> runs/<RUN>_test/ (not used for results)
    cells=($(cells_of)); rm -rf "runs/${run}_test"; export FAST=1; submit_cells "${run}_test" 4 "${cells[0]}" "${cells[-1]}" ;;
  run)
    submit_cells "$run" "${3:-200}" $(cells_of) ;;
  status)
    n_req=$(wc -l < "runs/$run/cells_requested.txt"); n_done=$( (ls runs/$run/cells/cell_*.rds 2>/dev/null || true) | wc -l)
    echo "$n_done / $n_req cells done"; squeue --me --name="sim_$run" -h -o "%T" | sort | uniq -c || true ;;
  collect)
    sbatch "${common[@]}" --job-name="collect_$run" --cpus-per-task=1 --mem=32G --time=02:00:00 \
      --output="logs/collect_${run}_%j.out" --error="logs/collect_${run}_%j.err" \
      --wrap="source cluster/env.sh && Rscript --vanilla scripts/03_collect.R $run" ;;
  *) echo "Unknown action $action" >&2; exit 1 ;;
esac
