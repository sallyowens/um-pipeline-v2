#!/usr/bin/env bash
# Submit any pipeline script with the account/partition from config.
#   PLATFORM=wgs scripts/submit.sh scripts/10_bam_stage.sh --array=0-3 [more sbatch args]
# Prints the job id (so it can be chained with --dependency).
set -euo pipefail
export PIPE_DIR="${PIPE_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"
export PLATFORM="${PLATFORM:-wgs}"
# shellcheck source=../config/config.sh
source "$PIPE_DIR/config/config.sh"
script="$1"; shift
mkdir -p "$OUT/logs"
args=(--parsable --export=ALL,PIPE_DIR="$PIPE_DIR",PLATFORM="$PLATFORM"
      -o "$OUT/logs/%x_%A_%a.out" -e "$OUT/logs/%x_%A_%a.err")
[[ -n "$SLURM_ACCOUNT"   ]] && args+=(-A "$SLURM_ACCOUNT")
[[ -n "$SLURM_PARTITION" ]] && args+=(-p "$SLURM_PARTITION")
[[ -n "$SLURM_QOS"       ]] && args+=(-q "$SLURM_QOS")
sbatch "${args[@]}" "$@" "$script"
