#!/usr/bin/env bash
#SBATCH -J val_seqc2
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
# Somatic accuracy: SEQC2 HCC1395 (tumour) / HCC1395BL (normal), chr20 only, downsampled to
# cohort depth (tumour ~50x WGS, normal ~27x) -> the SAME Mutect2 functions as the cohort
# (scripts/lib/somatic.sh) -> som.py vs the SEQC2 high-confidence somatic truth set.
#   1) login node: bash validation/v2_seqc2_somatic.sh download   (truth files)
#      and download one tumour + one normal WGS BAM from the SEQC2 FTP into $WORK/validation
#      (set SEQC2_T_BAM / SEQC2_N_BAM in config.sh).
#   2) PLATFORM=wgs scripts/submit.sh validation/v2_seqc2_somatic.sh
# For WES validation use the SEQC2 WES BAMs and PLATFORM=wes (intervals = capture regions on chr20).
source "${PIPE_DIR:?}/scripts/lib/common.sh"
source "$PIPE_DIR/scripts/lib/somatic.sh"
o="$WORK/validation/seqc2"; mkdir -p "$o"; cd "$o"
# Check the folder listing if a name has changed:
F=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2.1
SNV=high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz
IND=high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz
HC=High-Confidence_Regions_v1.2.bed
T_DEPTH="${T_DEPTH:-50}"; N_DEPTH="${N_DEPTH:-27}"

if [[ "${1:-}" == "download" ]]; then
  for f in "$SNV" "$IND" "$HC"; do [[ -s "$f" ]] || wget -q "$F/$f"; done
  exit 0
fi
need "$SNV" "$IND" "$HC" "$SEQC2_T_BAM" "$SEQC2_N_BAM"

sub() {   # sub <bam> <target_depth> <out>   chr20, downsampled, read group SM set
  local d frac
  d=$(samtools coverage -r chr20 "$1" | awk 'NR==2{print $7}')
  frac=$(awk -v d="$d" -v t="$2" 'BEGIN{f=t/d; if(f>0.999)f=0.999; printf "%.3f", f}')
  log "$(basename "$1"): chr20 depth $d -> keep fraction $frac"
  samtools view -@ "$THREADS" -b -s "7${frac#0}" "$1" chr20 \
    | samtools addreplacerg -r "ID:$3" -r "SM:$3" -r "PL:ILLUMINA" -o "$3.bam" -
  samtools index "$3.bam"
}
[[ -s HCC1395_T.bam ]] || sub "$SEQC2_T_BAM" "$T_DEPTH" HCC1395_T
[[ -s HCC1395BL_N.bam ]] || sub "$SEQC2_N_BAM" "$N_DEPTH" HCC1395BL_N

iv=chr20
if [[ "$PLATFORM" == "wes" ]]; then   # capture regions on chr20 only
  grep -E '^@|^chr20\b' "$CALLING_INTERVALS" > chr20_capture.interval_list; iv=chr20_capture.interval_list
fi
mkdir -p shards
GATK_JAVA="-Xmx16g"
m2_call HCC1395_T.bam HCC1395BL_N.bam HCC1395BL_N "$iv" shards/shard_000
gps HCC1395_T.bam T.pileups.table
gps HCC1395BL_N.bam N.pileups.table
m2_filter shards HCC1395 T.pileups.table N.pileups.table filtered
bcftools view -f PASS filtered/HCC1395.filtered.vcf.gz | bcftools norm -m -any -f "$REF" -Oz -o query.vcf.gz
tabix -f -p vcf query.vcf.gz

bcftools concat -a "$SNV" "$IND" -Oz -o truth.vcf.gz; tabix -f -p vcf truth.vcf.gz
set +u; conda activate "$PY2_ENV"; set -u      # som.py (hap.py package) lives in the python-2 env
som.py \
  truth.vcf.gz query.vcf.gz -r "$REF" -R "$HC" -l chr20 -o som
column -s, -t < som.stats.csv
log "report recall / precision for SNVs and indels; note the cohort PoN is not applied here"
