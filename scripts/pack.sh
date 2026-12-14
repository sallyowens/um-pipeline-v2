#!/usr/bin/env bash
# Submit an "array" script as ONE exclusive-node job that runs its tasks in parallel.
#   scripts/pack.sh <script> <n_tasks> <parallel> <hours> [extra sbatch args...]
#   e.g. BATCH=b01 scripts/pack.sh scripts/11_mutect2_scatter.sh 96 32 8 --dependency=afterok:123
# Threads per task = NODE_CORES / parallel. Rerun only failed tasks with TASKS="3 17" (ids).
# Prints the job id.
set -euo pipefail
export PIPE_DIR="${PIPE_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"
export PLATFORM="${PLATFORM:-wgs}"
# shellcheck source=../config/config.sh
source "$PIPE_DIR/config/config.sh"
script="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; n="$2"; par="$3"; hours="$4"; shift 4
(( par > n )) && par="$n"
tasks="${TASKS:-$(seq -s ' ' 0 $(( n - 1 )))}"
export PACK_SCRIPT="$script" PACK_TASKS="$tasks" PACK_PAR="$par" PACK_THR=$(( NODE_CORES / par ))
"$PIPE_DIR/scripts/submit.sh" "$PIPE_DIR/scripts/lib/pack_runner.sh" \
  -J "$(basename "$script" .sh)" --time="$(printf '%02d:00:00' "$hours")" "$@"
