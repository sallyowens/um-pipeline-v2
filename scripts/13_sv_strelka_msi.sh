#!/usr/bin/env bash
#SBATCH -J sv_strelka_msi
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
# BAM-dependent extras, one array task per tumour row in BATCH (paired + tumour_only):
#   Manta        structural variants (somatic for pairs, tumour-only mode otherwise)
#   Strelka2     second somatic SNV/indel caller (pairs only; uses Manta candidate indels)
#   MSIsensor-pro microsatellite instability score (pairs only)
# Must run while the batch's BAMs are uploaded - after 10_bam_stage (read groups fixed).
source "${PIPE_DIR:?}/scripts/lib/common.sh"
: "${BATCH:?}"
row=$(row_n "$BATCH" 'paired|tumour_only' "${SLURM_ARRAY_TASK_ID:-0}")
[[ -n "$row" ]] || die "no row ${SLURM_ARRAY_TASK_ID}"
pid=$(col "$row" 1); tb=$(bam_path "$(col "$row" 2)"); nb=$(bam_path "$(col "$row" 3)")
ex=(); [[ "$PLATFORM" == "wes" ]] && ex=(--exome)

# --- MSIsensor-pro (main env) --------------------------------------------------------
if [[ "$RUN_MSI" == "1" && -n "$nb" && ! -s "$OUT/msi/$pid" ]]; then
  mkdir -p "$OUT/msi"
  msi_bed=(); [[ "$PLATFORM" == "wes" ]] && msi_bed=(-e "$CAPTURE_BED")
  msisensor-pro msi -d "$MSI_LIST" -n "$nb" -t "$tb" -o "$OUT/msi/$pid" -b "$THREADS" "${msi_bed[@]}"
fi
rm -f "$OUT/msi/${pid}_dis"     # per-site read distributions, ~1.2 GB per WGS pair, never used


# --- Manta + Strelka2 (python 2 env) ---------------------------------------------------
set +u; conda activate "$PY2_ENV"; set -u
# fail straight away if a Manta/Strelka2 binary can't find its shared libraries
broken=$(for b in "$CONDA_PREFIX"/libexec/*; do
           [[ -f "$b" && -x "$b" ]] && ldd "$b" 2>/dev/null | grep -q 'not found' && echo "$b"; done || true)
[[ -z "$broken" ]] || die "missing libraries in $PY2_ENV:"$'\n'"$broken"
md="$OUT/manta/$pid"; sd="$OUT/strelka/$pid"
if [[ "$RUN_MANTA" == "1" && ! -s "$md/results/variants/diploidSV.vcf.gz.tbi" && ! -s "$md/results/variants/tumorSV.vcf.gz.tbi" ]]; then
  rm -rf "$md"
  margs=(--tumorBam "$tb" --referenceFasta "$REF" --runDir "$md" --callRegions "$CALL_REGIONS_BED" "${ex[@]}")
  [[ -n "$nb" ]] && margs+=(--normalBam "$nb")
  # Illumina's prebuilt Manta if installed (the conda build segfaulted on a tumour-only BAM)
  mcfg="$MANTA_DIR/bin/configManta.py"
  if [[ -x "$mcfg" ]]; then python2 "$mcfg" "${margs[@]}"; else configManta.py "${margs[@]}"; fi
  if python2 "$md/runWorkflow.py" -j "$THREADS"; then
    rm -rf "$md/workspace"
  elif [[ -z "$nb" ]]; then
    # tumour-only SVs are low value (germline SVs can't be removed); don't let them block the batch
    log "Manta failed for tumour-only $pid - SVs skipped for this sample (MANTA_FAILED marker written)"
    rm -rf "$md"; mkdir -p "$md"; date > "$md/MANTA_FAILED"
  else
    die "Manta failed for $pid"
  fi
fi
if [[ "$RUN_STRELKA" == "1" && -n "$nb" && ! -s "$sd/results/variants/somatic.indels.vcf.gz.tbi" ]]; then
  rm -rf "$sd"
  sargs=(--normalBam "$nb" --tumorBam "$tb" --referenceFasta "$REF" --runDir "$sd"
         --callRegions "$CALL_REGIONS_BED" "${ex[@]}")
  ci="$md/results/variants/candidateSmallIndels.vcf.gz"
  [[ -s "$ci" ]] && sargs+=(--indelCandidates "$ci")
  # Illumina's prebuilt Strelka2 (the bioconda build segfaults on MeluXina); conda copy as fallback
  scfg="$STRELKA_DIR/bin/configureStrelkaSomaticWorkflow.py"
  if [[ -x "$scfg" ]]; then python2 "$scfg" "${sargs[@]}"
  else log "prebuilt Strelka2 not found ($STRELKA_DIR) - using the conda build"; configureStrelkaSomaticWorkflow.py "${sargs[@]}"; fi
  python2 "$sd/runWorkflow.py" -m local -j "$THREADS"
  rm -rf "$sd/workspace"
fi
log "13 done for $pid"
