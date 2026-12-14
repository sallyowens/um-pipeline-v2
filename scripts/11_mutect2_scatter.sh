#!/usr/bin/env bash
#SBATCH -J mutect2
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Mutect2 tumour vs normal (or tumour-only), one array task per (patient x shard).
# array size = (# paired + tumour_only rows in BATCH) x N_SHARDS   (run_batch.sh works this out)
source "${PIPE_DIR:?}/scripts/lib/common.sh"
source "$PIPE_DIR/scripts/lib/somatic.sh"
: "${BATCH:?}"

i=${SLURM_ARRAY_TASK_ID:-0}
row=$(row_n "$BATCH" 'paired|tumour_only' $(( i / N_SHARDS )))
shard=$(( i % N_SHARDS ))
[[ -n "$row" ]] || die "no row for task $i"
pid=$(col "$row" 1); tb=$(bam_path "$(col "$row" 2)"); nb=$(bam_path "$(col "$row" 3)")
iv=$(shard_n "$shard")
o="$OUT/mutect2/shards/$pid"; mkdir -p "$o"
pre="$o/shard_$(printf %03d "$shard")"
[[ -s "$pre.vcf.gz.stats" ]] && { log "$pre done"; exit 0; }

nsm=""
[[ -n "$nb" ]] && nsm=$(cat "$OUT/sm/$(basename "$nb" .bam).txt")
log "Mutect2 $pid shard $shard normal=${nsm:-none}"
m2_call "$tb" "$nb" "$nsm" "$iv" "$pre"
