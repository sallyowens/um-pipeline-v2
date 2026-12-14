#!/usr/bin/env bash
#SBATCH -J gistic
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
# GISTIC2 on CNVkit segments: recurrent arm-level and focal gains/losses with q-values
# (gives cohort-level numbers like "chr3 loss q = ..., 8q gain q = ...").
# Uses all tumours (paired + tumour-only); autosomes only.
# Run per platform, or pool by passing several seg files: SEGS="wgs.seg wes.seg"
#   PLATFORM=wgs scripts/submit.sh scripts/33_gistic.sh
source "${PIPE_DIR:?}/scripts/lib/common.sh"
o="$OUT/gistic"; mkdir -p "$o"
need "$GISTIC_REFGENE"

if [[ -z "${SEGS:-}" ]]; then
  # segment log2 ratios (not the purity-adjusted .call.cns), autosomes, 'chr' prefix removed
  mapfile -t cns < <(find "$OUT/cnvkit/out" -name '*.cns' ! -name '*.call.cns' | sort)
  (( ${#cns[@]} > 0 )) || die "no CNVkit .cns files"
  cnvkit.py export seg "${cns[@]}" -o "$o/all.seg"
  awk -F'\t' -v OFS='\t' 'NR==1{print; next} {sub(/^chr/, "", $2)} $2 ~ /^[0-9]+$/' "$o/all.seg" > "$o/cohort.seg"
  SEGS="$o/cohort.seg"
fi
# pool one or more seg files, keeping a single header line
read -r -a segfiles <<< "$SEGS"
{ head -n1 "${segfiles[0]}"; for f in "${segfiles[@]}"; do tail -n +2 "$f"; done; } > "$o/input.seg"

set +u; conda activate "$GISTIC_ENV"; set -u
gistic2 -b "$o" -seg "$o/input.seg" -refgene "$GISTIC_REFGENE" \
  -genegistic 1 -smallmem 1 -broad 1 -brlen 0.7 -conf 0.90 -armpeel 1 -savegene 1 \
  -gcm extreme -ta 0.2 -td 0.2 -qvt 0.25
log "GISTIC2 done: $o/broad_significance_results.txt (arm level), $o/all_lesions.conf_90.txt (focal)"
