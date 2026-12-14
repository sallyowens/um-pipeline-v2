#!/usr/bin/env bash
# After ALL batches have passed 19_batch_check: every BAM-free step, chained, one node per step.
#   PLATFORM=wgs bash scripts/run_post.sh
# Then (interactive, combining platforms if you like):
#   R/dndscv_run.R, R/survival.R   - see README
set -euo pipefail
export PIPE_DIR="${PIPE_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"
export PLATFORM="${PLATFORM:-wgs}"
unset BATCH
# shellcheck source=lib/common.sh
source "$PIPE_DIR/scripts/lib/common.sh"
S="$PIPE_DIR/scripts"; sub() { "$S/submit.sh" "$@"; }; pk() { "$S/pack.sh" "$@"; }

n_tum=$(rows '.*' 'paired|tumour_only' | wc -l)
n_pair=$(rows '.*' 'paired' | wc -l)

#              script                       tasks        parallel hours
j20=$(pk  "$S/20_somatic_filter.sh"        "$n_tum"     16       8)   # skips tumours already filtered per batch
j21=$(pk  "$S/21_cohort_pon.sh"            "$N_SHARDS"  12       12)
j21g=$(GATHER=1 sub "$S/21_cohort_pon.sh" --dependency="afterok:$j21")
j22=$(pk  "$S/22_somatic_finalise.sh"      "$n_tum"     16       12 --dependency="afterok:$j20:$j21g")

dep_cn=""
if (( n_pair > 0 )); then
  j30=$(pk "$S/30_facets.sh"               "$n_pair"    8        8); dep_cn=":$j30"
fi
j31r=$(REFERENCE=1 sub "$S/31_cnvkit.sh")
j31=$(pk  "$S/31_cnvkit.sh"                "$n_tum"     16       6 --dependency="afterok:$j31r$dep_cn")
j32=$(sub "$S/32_cn_arm_calls.sh" --dependency="afterok:$j31")
j33=none; [[ "$RUN_GISTIC" == "1" ]] && j33=$(sub "$S/33_gistic.sh" --dependency="afterok:$j31")

j50=$(sub "$S/50_summarise.sh" --dependency="afterok:$j22:$j32")
log "submitted: filter=$j20 pon=$j21/$j21g finalise=$j22 facets=${j30:-none} cnvkit=$j31r/$j31 cn_calls=$j32 gistic=$j33 summary=$j50"
