#!/usr/bin/env bash
#SBATCH -J normals
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Per blood normal x shard:
#   Mutect2 normal-only mode -> input for the cohort panel of normals (21_cohort_pon.sh)
# array size = (# paired + normal_only rows in BATCH) x N_SHARDS
source "${PIPE_DIR:?}/scripts/lib/common.sh"
source "$PIPE_DIR/scripts/lib/somatic.sh"
: "${BATCH:?}"

i=${SLURM_ARRAY_TASK_ID:-0}
row=$(row_n "$BATCH" 'paired|normal_only' $(( i / N_SHARDS )))
shard=$(( i % N_SHARDS ))
[[ -n "$row" ]] || die "no row for task $i"
nb=$(bam_path "$(col "$row" 3)"); sm=$(basename "$nb" .bam)
iv=$(shard_n "$shard"); s=$(printf %03d "$shard")

pd="$OUT/pon_normals/$sm"; mkdir -p "$pd"

[[ -s "$pd/shard_$s.pon.vcf.gz.tbi" ]] || m2_normal_for_pon "$nb" "$iv" "$pd/shard_$s"

log "normal $sm shard $s done"
