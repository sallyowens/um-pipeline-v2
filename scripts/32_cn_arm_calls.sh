#!/usr/bin/env bash
#SBATCH -J cn_calls
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
# Cohort arm-level CN table -> $OUT/cn_arm_calls.tsv (+ fish_concordance.tsv if FISH file given)
# FISH columns (fish_chr3, fish_8q) are read from $CLINICAL if it exists (override with FISH=...)
source "${PIPE_DIR:?}/scripts/lib/common.sh"
FISH="${FISH:-}"; [[ -z "$FISH" && -s "$CLINICAL" ]] && FISH="$CLINICAL"
use_env "$R_ENV"
Rscript "$PIPE_DIR/scripts/R/cn_arm_calls.R" "$OUT" \
  "$CN_MONO3_FRAC" "$CN_PARTIAL_MIN" "$CN_GAIN8Q_FRAC" "$CN_ARM_FRAC" "$CN_SUBCLONAL_RATIO" \
  ${FISH:+"$FISH"} ${FISH:+"$FISH_PROBES"}
