#!/usr/bin/env bash
# Submit all BAM-dependent work for one batch. MeluXina gives every job a WHOLE node, so each
# step is one node job that runs its small tasks in parallel (scripts/pack.sh):
#   10_bam_stage -> 11_mutect2 (T/N shards) + 12_normals (PoN) + 13_sv_strelka_msi
#   -> 19_batch_check (deletes BAMs if DELETE_BAMS=1) -> 20_somatic_filter (then clears shard files)
# Usage, after uploading the batch's BAMs (+ .bai) to $BAM_DIR:
#   PLATFORM=wgs DELETE_BAMS=0 bash scripts/run_batch.sh b01     # first batch: keep BAMs, inspect
#   PLATFORM=wgs DELETE_BAMS=1 bash scripts/run_batch.sh b02
set -euo pipefail
export PIPE_DIR="${PIPE_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"
export PLATFORM="${PLATFORM:-wgs}" BATCH="$1" DELETE_BAMS="${DELETE_BAMS:-0}"
# shellcheck source=lib/common.sh
source "$PIPE_DIR/scripts/lib/common.sh"
S="$PIPE_DIR/scripts"

n_all=$(rows "$BATCH" | wc -l)
n_tum=$(rows "$BATCH" 'paired|tumour_only' | wc -l)
n_nor=$(rows "$BATCH" 'paired|normal_only' | wc -l)
(( n_all > 0 )) || die "batch $BATCH not in $SAMPLES"

# every BAM listed must be present before anything is submitted
while IFS=$'\t' read -r _ t n _ _; do
  for b in "$t" "$n"; do [[ "$b" == "-" ]] || need "$BAM_DIR/$b"; done
done < <(rows "$BATCH")

#                    script                         tasks               parallel  hours
j10=$("$S/pack.sh" "$S/10_bam_stage.sh"             "$n_all"            "$n_all"  12)
deps="afterok:$j10"
if (( n_tum > 0 )); then
  j11=$("$S/pack.sh" "$S/11_mutect2_scatter.sh"     $((n_tum*N_SHARDS)) 32        24 --dependency="afterok:$j10")
  j13=$("$S/pack.sh" "$S/13_sv_strelka_msi.sh"      "$n_tum"            "$n_tum"  16 --dependency="afterok:$j10")
  deps+=":$j11:$j13"
fi
if (( n_nor > 0 )); then
  j12=$("$S/pack.sh" "$S/12_normal_scatter.sh"      $((n_nor*N_SHARDS)) 32        24 --dependency="afterok:$j10")
  deps+=":$j12"
fi
j19=$("$S/submit.sh" "$S/19_batch_check.sh" --dependency="$deps")
j20=""
if (( n_tum > 0 )); then   # filter now (no BAMs needed) so the big shard files can be cleared
  j20=$("$S/pack.sh" "$S/20_somatic_filter.sh"      "$n_tum"            "$n_tum"  6 --dependency="afterok:$j19")
fi
log "batch $BATCH submitted: bam_stage=$j10 mutect2=${j11:-none} sv/strelka/msi=${j13:-none} normals=${j12:-none} check=$j19 filter=${j20:-none}"
log "watch: squeue -u \$USER ; per-task logs: $OUT/logs/<step>_<jobid>/ ; node-hours used: myquota"
