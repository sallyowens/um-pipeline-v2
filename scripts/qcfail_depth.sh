#!/usr/bin/env bash
# Re-measure every BAM in bam/qc_fail with the same depth rule as the rest of the pipeline
# (mosdepth, MAPQ >= 20, duplicates excluded, over the capture targets), so we can see
# which ones were failed too strictly in May.
# Submit with:
#   PLATFORM=wes ~/um_pipeline_v2/scripts/submit.sh ~/um_pipeline_v2/scripts/qcfail_depth.sh -N 1 -t 03:00:00 -J qcfail_depth
# Output: $WORK/wes/qc_fail_depth.tsv  (sample, type, depth, pass/fail at 30x tumour / 20x blood)
set -euo pipefail
source "$PIPE_DIR/scripts/lib/common.sh"
QCF="$WORK/bam/qc_fail"
TMP="${TMPDIR:-/tmp}/qcfail_$$"; mkdir -p "$TMP"
export CAPTURE_BED TMP

one() {
  b="$1"; s=$(basename "$b" .bam)
  [[ -s "$b.bai" || -s "${b%.bam}.bai" ]] || samtools index -@ 4 "$b"
  mosdepth -t 4 -n --fast-mode -Q 20 --by "$CAPTURE_BED" "$TMP/$s" "$b" 2>/dev/null
  d=$(awk '$1=="total_region"{print $4}' "$TMP/$s.mosdepth.summary.txt")
  case "$s" in T_*) t=tumour; min=30 ;; B_*) t=blood; min=20 ;; *) t=unknown; min=30 ;; esac
  awk -v s="$s" -v t="$t" -v d="$d" -v m="$min" 'BEGIN{printf "%s\t%s\t%.1f\t%s\n", s, t, d, (d>=m ? "PASS" : "fail")}'
}
export -f one

out="$WORK/wes/qc_fail_depth.tsv"
{ printf "sample\ttype\tdepth\tstatus\n"
  ls "$QCF"/*.bam | xargs -P 24 -I{} bash -c 'one "$@"' _ {} | sort; } > "$out"
rm -rf "$TMP"
echo "written: $out"
awk 'NR>1{n[$4]++} END{for(k in n) print k, n[k]}' "$out"
