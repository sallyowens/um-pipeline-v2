#!/usr/bin/env bash
#SBATCH -J m2_filter
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Per tumour (all batches): merge shards -> orientation model -> contamination -> FilterMutectCalls.
# No BAMs needed. array = 0..(# paired + tumour_only - 1) [within BATCH if set].
# run_batch.sh runs it per batch so the bulky shard files (F1R2 counts) can be deleted straight after.
source "${PIPE_DIR:?}/scripts/lib/common.sh"
source "$PIPE_DIR/scripts/lib/somatic.sh"

row=$(row_n "${BATCH:-.*}" 'paired|tumour_only' "${SLURM_ARRAY_TASK_ID:-0}")
pid=$(col "$row" 1); t=$(col "$row" 2); n=$(col "$row" 3)
tp="$OUT/pileups/$(basename "$t" .bam).pileups.table"
np=""; [[ "$n" != "-" ]] && np="$OUT/pileups/$(basename "$n" .bam).pileups.table"
need "$tp"
o="$OUT/mutect2/filtered"
[[ -s "$o/$pid.filtered.vcf.gz.tbi" ]] && { log "$pid already filtered"; exit 0; }
m2_filter "$OUT/mutect2/shards/$pid" "$pid" "$tp" "$np" "$o"
log "$pid contamination: $(tail -n1 "$o/$pid.contamination.table")"
# merged VCF + stats + orientation model are kept; the per-shard files are no longer needed
if [[ -s "$o/$pid.filtered.vcf.gz.tbi" ]]; then rm -rf "$OUT/mutect2/shards/$pid"; fi
