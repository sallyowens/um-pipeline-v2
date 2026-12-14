#!/usr/bin/env bash
# Sample identity across ALL batches (and across platforms: point SOMALIER_EXTRA at the other
# platform's somalier dir to catch patients sequenced by both WES and WGS).
#   PLATFORM=wgs SOMALIER_EXTRA=/path/to/um_v2/wes/somalier bash scripts/51_somalier.sh
source "${PIPE_DIR:?}/scripts/lib/common.sh"
d="$OUT/somalier"
files=("$d"/*.somalier)
[[ -n "${SOMALIER_EXTRA:-}" ]] && files+=("$SOMALIER_EXTRA"/*.somalier)
somalier relate -o "$d/relate" "${files[@]}"
smdirs="$OUT/sm"
if [[ -n "${SOMALIER_EXTRA:-}" ]]; then        # merge SM maps from both platforms
  smdirs="$d/sm_all"; mkdir -p "$smdirs"; cp "$OUT"/sm/*.txt "$smdirs"/
  cp "$(dirname "$SOMALIER_EXTRA")"/sm/*.txt "$smdirs"/ 2>/dev/null || true
fi
python3 "$PIPE_DIR/scripts/py/somalier_check.py" --pairs "$d/relate.pairs.tsv" \
  --samples "$d/relate.samples.tsv" --sm-dir "$smdirs" --out "$d/identity_check.tsv"
log "interactive plot: $d/relate.html"
