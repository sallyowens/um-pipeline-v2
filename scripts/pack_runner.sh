#!/usr/bin/env bash
#SBATCH -J pack
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --exclusive
# Runs many small "array tasks" of one pipeline script INSIDE a single exclusive node
# (MeluXina bills whole nodes: OverSubscribe=EXCLUSIVE). Submitted by scripts/pack.sh.
# Env from pack.sh: PACK_SCRIPT, PACK_TASKS (space-separated task ids), PACK_PAR, PACK_THR
set -uo pipefail
: "${PACK_SCRIPT:?}" "${PACK_TASKS:?}" "${PACK_PAR:?}" "${PACK_THR:?}"
source "$PIPE_DIR/config/config.sh"
name=$(basename "$PACK_SCRIPT" .sh)
logd="$OUT/logs/${name}_${SLURM_JOB_ID:-local}"; mkdir -p "$logd"
failed="$logd/FAILED_TASKS"; : > "$failed"

# memory per task (GB) for Java tools, from the node's memory
mem_gb=$(( NODE_MEM_GB / PACK_PAR )); (( mem_gb > 31 )) && mem_gb=31
export GATK_JAVA="-Xmx$(( mem_gb > 4 ? mem_gb - 2 : 2 ))g"
export PACK_THREADS="$PACK_THR"

echo "[$(date '+%F %T')] $name: tasks [$PACK_TASKS] - $PACK_PAR in parallel x $PACK_THR threads, Java $GATK_JAVA"
run_one() {
  local i="$1"
  if SLURM_ARRAY_TASK_ID="$i" bash "$PACK_SCRIPT" > "$logd/task_$i.log" 2>&1; then
    echo "[$(date '+%F %T')] task $i ok"
  else
    echo "[$(date '+%F %T')] task $i FAILED (see $logd/task_$i.log)"; echo "$i" >> "$failed"
  fi
}
export -f run_one; export PACK_SCRIPT logd failed
tr ' ' '\n' <<< "$PACK_TASKS" | grep -v '^$' | xargs -P "$PACK_PAR" -I{} bash -c 'run_one {}'

if [[ -s "$failed" ]]; then
  echo "FAILED tasks: $(sort -n "$failed" | tr '\n' ' ')"
  echo "rerun only those:  TASKS=\"$(sort -n "$failed" | tr '\n' ' ')\" bash scripts/pack.sh $PACK_SCRIPT ..."
  exit 1
fi
echo "[$(date '+%F %T')] $name: all tasks done"
