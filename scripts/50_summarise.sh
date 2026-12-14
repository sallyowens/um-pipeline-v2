#!/usr/bin/env bash
#SBATCH -J summarise
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# Cohort-level tables for one platform (after 22 + 32 have finished):
#   QC table + usable counts, sample identity, cohort MAF, TMB (+ low-VAF fraction), candidate genes
#   (+ BAP1/MBD4 biallelic status), SV + MSI summary, signatures.
source "${PIPE_DIR:?}/scripts/lib/common.sh"
P="$PIPE_DIR/scripts"
export USE_CONSENSUS
cons=(); [[ "$USE_CONSENSUS" == "1" ]] && cons=(--consensus)

python3 "$P/py/qc_report.py" --qc-dir "$OUT/qc" --mosdepth-dir "$OUT/mosdepth" --platform "$PLATFORM" \
  --min-tumour "$MIN_DEPTH_TUMOUR" --min-normal "$MIN_DEPTH_NORMAL" --min-mapped "$MIN_MAPPED_PCT" \
  --warn-dup "$WARN_DUP_PCT" --out "$OUT/qc_report"

bash "$P/51_somalier.sh"

python3 "$P/py/combine_maf.py" --samples "$SAMPLES" --maf-dir "$OUT/maf" --out "$OUT/cohort.maf"

python3 "$P/py/tmb.py" --maf "$OUT/cohort.maf" --samples "$SAMPLES" --mosdepth-dir "$OUT/mosdepth" \
  --cds "$CDS_BED" --platform "$PLATFORM" --hypermut "$HYPERMUT_PER_MB" --out "$OUT/tmb.tsv" "${cons[@]}"

python3 "$P/py/candidate_genes.py" --maf "$OUT/cohort.maf" --genes "$PIPE_DIR/config/candidate_genes.tsv" \
  --facets-dir "$OUT/facets" --gtf "$RES/gencode.v46.basic.annotation.gtf.gz" --out "$OUT/candidate_genes"

python3 "$P/py/sv_msi_summary.py" --samples "$SAMPLES" --out-root "$OUT" \
  --gtf "$RES/gencode.v46.basic.annotation.gtf.gz" --out "$OUT/sv_msi"

use_env "$R_ENV"
Rscript "$P/R/signatures.R" "$OUT/mutect2/final" "$SAMPLES" "$OUT/tmb.tsv" "$OUT/signatures"
log "summary tables in $OUT"
