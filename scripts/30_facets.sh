#!/usr/bin/env bash
#SBATCH -J facets
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
# FACETS per matched pair. array = 0..(# paired - 1)
source "${PIPE_DIR:?}/scripts/lib/common.sh"
row=$(row_n '.*' 'paired' "${SLURM_ARRAY_TASK_ID:-0}")
pid=$(col "$row" 1); ts=$(basename "$(col "$row" 2)" .bam)
need "$OUT/snp_pileup/$pid.snp_pileup.gz"
use_env "$R_ENV"
Rscript "$PIPE_DIR/scripts/R/facets_run.R" "$OUT/snp_pileup/$pid.snp_pileup.gz" \
  "$OUT/facets" "$ts" "$FACETS_CVAL" "$FACETS_NBHD"
