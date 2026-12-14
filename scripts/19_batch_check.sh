#!/usr/bin/env bash
#SBATCH -J batch_check
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
# Verifies every BAM-dependent output of a batch exists. Only if ALL are present
# and DELETE_BAMS=1 does it delete that batch's BAMs from $BAM_DIR (the originals
# on your external drive are never touched).
#   BATCH=b01 DELETE_BAMS=1 scripts/submit.sh scripts/19_batch_check.sh
source "${PIPE_DIR:?}/scripts/lib/common.sh"
: "${BATCH:?}"
missing=0
miss() { [[ -s "$1" ]] || { echo "MISSING $1"; missing=$((missing+1)); }; }

while IFS=$'\t' read -r pid t n mode _; do
  for b in "$t" "$n"; do
    [[ "$b" == "-" ]] && continue
    s=$(basename "$b" .bam)
    miss "$OUT/sm/$s.txt"; miss "$OUT/qc/$s.flagstat.tsv"; miss "$OUT/mosdepth/$s.mosdepth.summary.txt"
    miss "$OUT/pileups/$s.pileups.table"; miss "$OUT/cnvkit/cov/$s.targetcoverage.cnn"
    if [[ -s "$OUT/sm/$s.txt" ]]; then miss "$OUT/somalier/$(cat "$OUT/sm/$s.txt").somalier"; fi
  done
  if [[ "$mode" == "paired" ]]; then miss "$OUT/snp_pileup/$pid.snp_pileup.gz"; fi
  if [[ "$mode" != "normal_only" ]]; then
    got=$(find "$OUT/mutect2/shards/$pid" -name '*.vcf.gz.stats' 2>/dev/null | wc -l)
    [[ "$got" -eq "$N_SHARDS" ]] || { echo "MISSING mutect2 $pid: $got/$N_SHARDS shards"; missing=$((missing+1)); }
    if [[ "$RUN_MANTA" == "1" ]]; then
      sv="$OUT/manta/$pid/results/variants/somaticSV.vcf.gz"
      [[ "$mode" == "tumour_only" ]] && sv="$OUT/manta/$pid/results/variants/tumorSV.vcf.gz"
      if [[ "$mode" == "tumour_only" && -e "$OUT/manta/$pid/MANTA_FAILED" ]]; then
        echo "note: no SVs for tumour-only $pid (Manta failed; accepted)"
      else
        miss "$sv"
      fi
    fi
    if [[ "$mode" == "paired" ]]; then
      if [[ "$RUN_STRELKA" == "1" ]]; then
        miss "$OUT/strelka/$pid/results/variants/somatic.snvs.vcf.gz"
        miss "$OUT/strelka/$pid/results/variants/somatic.indels.vcf.gz"
      fi
      if [[ "$RUN_MSI" == "1" ]]; then miss "$OUT/msi/$pid"; fi
    fi
  fi
  if [[ "$mode" != "tumour_only" ]]; then
    s=$(basename "$n" .bam)
    got=$(find "$OUT/pon_normals/$s" -name "*.pon.vcf.gz.tbi" 2>/dev/null | wc -l)
    [[ "$got" -eq "$N_SHARDS" ]] || { echo "MISSING pon_normals/$s: $got/$N_SHARDS"; missing=$((missing+1)); }
  fi
done < <(rows "$BATCH")

if (( missing > 0 )); then
  log "batch $BATCH INCOMPLETE ($missing missing) - BAMs kept. Resubmit the failed array tasks."
  exit 1
fi
log "batch $BATCH complete"
if [[ "${DELETE_BAMS:-0}" == "1" ]]; then
  while IFS=$'\t' read -r _ t n _ _; do
    for b in "$t" "$n"; do
      [[ "$b" == "-" ]] && continue
      rm -fv "$BAM_DIR/$b" "$BAM_DIR/$b.bai" "$BAM_DIR/${b%.bam}.bai"
    done
  done < <(rows "$BATCH")
  log "BAMs for $BATCH deleted from $BAM_DIR"
fi
