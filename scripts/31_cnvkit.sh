#!/usr/bin/env bash
#SBATCH -J cnvkit
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# CNVkit from saved coverages (no BAMs needed).
#   1) REFERENCE=1 (no array): pooled reference from all blood normals
#   2) array over all tumours (paired + tumour_only): fix -> segment -> call with FACETS purity
#      (tumour-only / FACETS failed: purity unknown -> plain clonal call, flagged in 32_cn_arm_calls)
source "${PIPE_DIR:?}/scripts/lib/common.sh"
d="$OUT/cnvkit"; mkdir -p "$d/out"
refcnn="$d/pooled_normal_reference.cnn"

if [[ "${REFERENCE:-0}" == "1" ]]; then
  cov=()
  while IFS=$'\t' read -r _ _ n _ _; do
    s=$(basename "$n" .bam)
    cov+=("$d/cov/$s.targetcoverage.cnn" "$d/cov/$s.antitargetcoverage.cnn")
  done < <(rows '.*' 'paired|normal_only')
  cnvkit.py reference "${cov[@]}" -f "$REF" -o "$refcnn"
  log "reference from $(( ${#cov[@]} / 2 )) normals -> $refcnn"
  exit 0
fi

row=$(row_n '.*' 'paired|tumour_only' "${SLURM_ARRAY_TASK_ID:-0}")
s=$(basename "$(col "$row" 2)" .bam)
need "$refcnn"
cnvkit.py fix "$d/cov/$s.targetcoverage.cnn" "$d/cov/$s.antitargetcoverage.cnn" "$refcnn" -o "$d/out/$s.cnr"
cnvkit.py segment "$d/out/$s.cnr" -p "$THREADS" --drop-low-coverage -o "$d/out/$s.cns"

purity=""
fitf="$OUT/facets/$s.fit.tsv"
[[ -s "$fitf" ]] && purity=$(awk -F'\t' 'NR==2 && $2!="NA"{print $2}' "$fitf")
if [[ -n "$purity" ]]; then
  cnvkit.py call "$d/out/$s.cns" -m clonal --purity "$purity" -o "$d/out/$s.call.cns"
else
  log "$s: no FACETS purity -> uncorrected clonal call"
  cnvkit.py call "$d/out/$s.cns" -m clonal -o "$d/out/$s.call.cns"
fi
cnvkit.py scatter "$d/out/$s.cnr" -s "$d/out/$s.call.cns" -o "$d/out/$s.scatter.png"
