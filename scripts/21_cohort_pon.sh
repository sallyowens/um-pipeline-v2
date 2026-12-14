#!/usr/bin/env bash
#SBATCH -J cohort_pon
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# Cohort panel of normals from every blood normal (paired + normal_only), GATK recipe:
# GenomicsDBImport -> CreateSomaticPanelOfNormals, scattered by shard.
#   array=0..N_SHARDS-1, then run once with GATHER=1 (no array) to merge the shards.
source "${PIPE_DIR:?}/scripts/lib/common.sh"
source "$PIPE_DIR/scripts/lib/somatic.sh"
o="$OUT/cohort_pon"; mkdir -p "$o"

if [[ "${GATHER:-0}" == "1" ]]; then
  args=(); for v in "$o"/pon_shard_*.vcf.gz; do args+=(-I "$v"); done
  gk SortVcf "${args[@]}" -O "$o/cohort_pon.sorted.vcf.gz" && bcftools norm -d exact -Oz -o "$o/cohort_pon.vcf.gz" "$o/cohort_pon.sorted.vcf.gz" && bcftools index -f -t "$o/cohort_pon.vcf.gz"
  log "cohort PoN: $(bcftools view -H "$o/cohort_pon.vcf.gz" | wc -l) sites from $(rows '.*' 'paired|normal_only' | wc -l) normals"
  exit 0
fi

shard=${SLURM_ARRAY_TASK_ID:-0}; s=$(printf %03d "$shard"); iv=$(shard_n "$shard")
args=()
while IFS=$'\t' read -r _ _ n _ _; do
  args+=(-V "$OUT/pon_normals/$(basename "$n" .bam)/shard_$s.pon.vcf.gz")
done < <(rows '.*' 'paired|normal_only')
db="$o/gdb_$s"; rm -rf "$db"
gk GenomicsDBImport -R "$REF" -L "$iv" --merge-input-intervals true \
   --genomicsdb-workspace-path "$db" "${args[@]}"
gk CreateSomaticPanelOfNormals -R "$REF" --germline-resource "$GNOMAD" \
   -V "gendb://$db" -O "$o/pon_shard_$s.vcf.gz"
rm -rf "$db"
