#!/usr/bin/env bash
# Mutect2 command lines in ONE place, so the cohort run and the SEQC2 validation
# (validation/v2_seqc2_somatic.sh) use exactly the same settings.
# Requires common.sh to be sourced first.

GATK_JAVA="${GATK_JAVA:--Xmx12g}"
gk() { gatk --java-options "$GATK_JAVA -XX:ParallelGCThreads=2" "$@"; }

# m2_call <tumour.bam> <normal.bam|""> <normal_SM|""> <intervals> <out_prefix>
# -> <out_prefix>.vcf.gz, .vcf.gz.stats, .f1r2.tar.gz
m2_call() {
  local t="$1" n="$2" nsm="$3" iv="$4" o="$5"
  local args=(-R "$REF" -I "$t" -L "$iv"
              --germline-resource "$GNOMAD"
              --panel-of-normals "$PUBLIC_PON"
              --f1r2-tar-gz "$o.f1r2.tar.gz"
              --native-pair-hmm-threads "${THREADS}"
              -O "$o.vcf.gz")
  [[ -n "$n" ]] && args+=(-I "$n" -normal "$nsm")
  gk Mutect2 "${args[@]}"
}

# m2_normal_for_pon <normal.bam> <intervals> <out_prefix>   (Mutect2 normal-only mode, GATK PoN recipe)
m2_normal_for_pon() {
  gk Mutect2 -R "$REF" -I "$1" -L "$2" --max-mnp-distance 0 \
     --native-pair-hmm-threads "${THREADS}" -O "$3.pon.vcf.gz"
}

# gps <bam> <out.table>   GetPileupSummaries for CalculateContamination
gps() {
  local l="$COMMON_BIALLELIC"
  [[ "$PLATFORM" == "wes" ]] && l="$CALLING_INTERVALS"
  gk GetPileupSummaries -I "$1" -V "$COMMON_BIALLELIC" -L "$l" -O "$2"
}

# m2_filter <dir_with_shards> <name> <tumour.pileups> <normal.pileups|""> <out_dir>
# merges shards, learns orientation model, estimates contamination, filters.
m2_filter() {
  local d="$1" name="$2" tp="$3" np="$4" o="$5"
  mkdir -p "$o"
  local vcfs=() stats=() f1r2=()
  for v in "$d"/shard_*.vcf.gz; do
    vcfs+=(-I "$v"); stats+=(-stats "$v.stats"); f1r2+=(-I "${v%.vcf.gz}.f1r2.tar.gz")
  done
  gk MergeVcfs "${vcfs[@]}" -O "$o/$name.unfiltered.vcf.gz"
  gk MergeMutectStats "${stats[@]}" -O "$o/$name.unfiltered.vcf.gz.stats"
  gk LearnReadOrientationModel "${f1r2[@]}" -O "$o/$name.read-orientation-model.tar.gz"
  local cc=(-I "$tp" -O "$o/$name.contamination.table" --tumor-segmentation "$o/$name.segments.table")
  [[ -n "$np" ]] && cc+=(-matched "$np")
  gk CalculateContamination "${cc[@]}"
  gk FilterMutectCalls -R "$REF" -V "$o/$name.unfiltered.vcf.gz" \
     --stats "$o/$name.unfiltered.vcf.gz.stats" \
     --contamination-table "$o/$name.contamination.table" \
     --tumor-segmentation "$o/$name.segments.table" \
     --ob-priors "$o/$name.read-orientation-model.tar.gz" \
     -O "$o/$name.filtered.vcf.gz"
}
