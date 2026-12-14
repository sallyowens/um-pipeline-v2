#!/usr/bin/env bash
# Shared helpers. Every script starts with:
#   source "${PIPE_DIR:?run via submit.sh or export PIPE_DIR}/scripts/lib/common.sh"
set -euo pipefail

# shellcheck source=../../config/config.sh
source "$PIPE_DIR/config/config.sh"

if [[ -f "$CONDA_SH" ]]; then
  # shellcheck disable=SC1090
  set +u                       # conda's activate scripts trip over 'set -u'
  source "$CONDA_SH"
  conda activate "$CONDA_ENV"
  set -u
fi

use_env() { set +u; conda activate "$1"; set -u; }   # switch conda env inside a script

log()  { echo "[$(date '+%F %T')] $*" >&2; }
die()  { log "ERROR: $*"; exit 1; }
need() { local _f; for _f in "$@"; do [[ -s "$_f" ]] || die "missing or empty: $_f"; done; }

# Sample sheet columns (tab-separated, header line starts with '#'):
#   patient  tumour_bam  normal_bam  mode  batch
#   mode = paired | tumour_only | normal_only ; bam columns are file names in BAM_DIR or "-"
rows() {                     # rows [batch] [mode-regex]
  local batch="${1:-.*}" mode="${2:-.*}"
  awk -F'\t' -v b="^(${batch})$" -v m="^(${mode})$" '!/^#/ && NF>=5 && $5~b && $4~m' "$SAMPLES"
}
row_n() { rows "${1:-.*}" "${2:-.*}" | sed -n "$(( $3 + 1 ))p"; }   # row_n batch mode index(0-based)

col() { cut -f"$2" <<< "$1"; }   # col "$row" N

bam_path() { [[ "$1" == "-" ]] && echo "" || echo "$BAM_DIR/$1"; }

# SM tag of the first read group (Mutect2 -normal needs it)
sm_of() { samtools view -H "$1" | awk -F'\t' '/^@RG/{for(i=1;i<=NF;i++) if($i~/^SM:/){print substr($i,4); exit}}'; }

shard_list() { find "$RES/shards_$PLATFORM" -name '*.interval_list' | sort; }
shard_n()    { shard_list | sed -n "$(( $1 + 1 ))p"; }

THREADS="${PACK_THREADS:-${SLURM_CPUS_PER_TASK:-4}}"   # set by pack_runner when tasks share a node
mkdir -p "$OUT"/logs
