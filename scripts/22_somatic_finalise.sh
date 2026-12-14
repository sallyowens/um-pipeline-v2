#!/usr/bin/env bash
#SBATCH -J m2_finalise
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Per tumour: cohort-PoN mask -> PASS only -> split multiallelics/left-align -> VEP + MAF (vcf2maf).
# array = 0..(# paired + tumour_only - 1). Then: python3 scripts/py/combine_maf.py (see README).
source "${PIPE_DIR:?}/scripts/lib/common.sh"
source "$PIPE_DIR/scripts/lib/somatic.sh"

row=$(row_n '.*' 'paired|tumour_only' "${SLURM_ARRAY_TASK_ID:-0}")
pid=$(col "$row" 1); t=$(col "$row" 2); n=$(col "$row" 3)
f="$OUT/mutect2/filtered/$pid.filtered.vcf.gz"; pon="$OUT/cohort_pon/cohort_pon.vcf.gz"
need "$f" "$pon"
o="$OUT/mutect2/final"; mkdir -p "$o" "$OUT/maf"

# Cohort PoN: drop PASS calls at any position present in the cohort panel of normals.
# (GATK VariantFiltration --mask flagged EVERY record here, so the mask is applied with bcftools.)
bcftools view -f PASS "$f" -Oz -o "$o/$pid.pass.vcf.gz"; tabix -f -p vcf "$o/$pid.pass.vcf.gz"
# Known UM hotspots (config/um_hotspots.bed, GRCh38 codons) are kept even when Mutect2 soft-filtered them
# (e.g. "haplotype", "normal_artifact"), if the tumour has >=3 alt reads and AF >=0.05. Tagged INFO/HOTSPOT_RESCUE.
hs="$PIPE_DIR/config/um_hotspots.bed"
if [[ -s "$hs" ]]; then
  tsm0=$(cat "$OUT/sm/$(basename "$t" .bam).txt")
  ti=$(( $(bcftools query -l "$f" | grep -nxF "$tsm0" | cut -d: -f1) - 1 ))
  if (( ti >= 0 )); then
    bcftools view -R "$hs" -i "FILTER!=\"PASS\" && FMT/AD[$ti:1]>=3 && FMT/AF[$ti:0]>=0.05" "$f" \
      | awk 'BEGIN{OFS="\t"} /^##/{print; next}
             /^#CHROM/{print "##INFO=<ID=HOTSPOT_RESCUE,Number=1,Type=String,Description=\"Known UM hotspot kept despite this Mutect2 filter\">"; print; next}
             {$8=$8";HOTSPOT_RESCUE="$7; $7="PASS"; print}' \
      | bgzip -c > "$o/$pid.rescue.vcf.gz"
    tabix -f -p vcf "$o/$pid.rescue.vcf.gz"
    nr=$(bcftools view -H "$o/$pid.rescue.vcf.gz" | wc -l)
    if (( nr > 0 )); then
      bcftools concat -a "$o/$pid.pass.vcf.gz" "$o/$pid.rescue.vcf.gz" | bcftools sort -Oz -o "$o/$pid.pass2.vcf.gz"
      mv "$o/$pid.pass2.vcf.gz" "$o/$pid.pass.vcf.gz"; tabix -f -p vcf "$o/$pid.pass.vcf.gz"
      log "$pid: kept $nr filtered hotspot call(s): $(bcftools query -f '%CHROM:%POS:%REF>%ALT(%INFO/HOTSPOT_RESCUE) ' "$o/$pid.rescue.vcf.gz")"
    fi
    rm -f "$o/$pid.rescue.vcf.gz"*
  else
    log "$pid: WARNING tumour sample $tsm0 not found in $f - hotspot rescue skipped"
  fi
fi
bcftools view -T ^"$pon" "$o/$pid.pass.vcf.gz" \
  | bcftools norm -m -any -f "$REF" -Oz -o "$o/$pid.pass.norm.vcf.gz"
tabix -f -p vcf "$o/$pid.pass.norm.vcf.gz"
n_pass=$(bcftools view -H "$o/$pid.pass.vcf.gz" | wc -l); n_keep=$(bcftools view -H "$o/$pid.pass.norm.vcf.gz" | wc -l)
log "$pid: PASS $n_pass -> $n_keep after cohort PoN"
(( n_pass == 0 || n_keep > 0 )) || die "$pid: cohort PoN removed every PASS call - check $pon"
rm -f "$o/$pid.pass.vcf.gz"* "$o/$pid.masked.vcf.gz"*

# ---- second caller: tag Mutect2 PASS calls that Strelka2 also called (INFO/CALLERS=both) ----
# All Mutect2 calls stay in the MAF (drivers seen by one caller are still visible, flagged);
# TMB / signatures / dNdScv use only CALLERS=both when USE_CONSENSUS=1.
sv="$OUT/strelka/$pid/results/variants"
final_in="$o/$pid.pass.norm.vcf.gz"; retain=(--retain-info HOTSPOT_RESCUE)
if [[ "$RUN_STRELKA" == "1" && -s "$sv/somatic.snvs.vcf.gz" ]]; then
  bcftools concat -a "$sv/somatic.snvs.vcf.gz" "$sv/somatic.indels.vcf.gz" \
    | bcftools view -f PASS | bcftools norm -m -any -f "$REF" | bcftools sort -Oz -o "$o/$pid.strelka.pass.norm.vcf.gz"
  tabix -f -p vcf "$o/$pid.strelka.pass.norm.vcf.gz"
  bcftools isec -n=2 -w1 -c none "$o/$pid.pass.norm.vcf.gz" "$o/$pid.strelka.pass.norm.vcf.gz" \
    -Oz -o "$o/$pid.consensus.vcf.gz"
  tabix -f -p vcf "$o/$pid.consensus.vcf.gz"
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\tboth\n' "$o/$pid.consensus.vcf.gz" | bgzip -c > "$o/$pid.both.tsv.gz"
  tabix -f -s1 -b2 -e2 "$o/$pid.both.tsv.gz"
  echo '##INFO=<ID=CALLERS,Number=1,Type=String,Description="both = also called PASS by Strelka2">' > "$o/$pid.hdr"
  bcftools annotate -a "$o/$pid.both.tsv.gz" -c CHROM,POS,REF,ALT,INFO/CALLERS -h "$o/$pid.hdr" \
    "$o/$pid.pass.norm.vcf.gz" -Oz -o "$o/$pid.tagged.vcf.gz"
  final_in="$o/$pid.tagged.vcf.gz"; retain=(--retain-info CALLERS,HOTSPOT_RESCUE)
  log "$pid: Mutect2 PASS $(bcftools view -H "$o/$pid.pass.norm.vcf.gz" | wc -l), both callers $(bcftools view -H "$o/$pid.consensus.vcf.gz" | wc -l)"
fi
bcftools view "$final_in" > "$o/$pid.pass.norm.vcf"     # vcf2maf wants plain VCF

use_env "$VEP_ENV"
tsm=$(cat "$OUT/sm/$(basename "$t" .bam).txt")
args=(--input-vcf "$o/$pid.pass.norm.vcf" --output-maf "$OUT/maf/$pid.maf"
      --tumor-id "T_$pid" --vcf-tumor-id "$tsm"
      --ref-fasta "$REF" --ncbi-build GRCh38 --species homo_sapiens
      --vep-path "$(dirname "$(command -v vep)")" --vep-data "$VEP_CACHE"
      --cache-version "$VEP_VERSION" --vep-forks "$THREADS" "${retain[@]}")
if [[ "$n" != "-" ]]; then
  args+=(--normal-id "$(basename "$n" .final.bam)" --vcf-normal-id "$(cat "$OUT/sm/$(basename "$n" .bam).txt")")
fi
rm -f "$o/$pid.pass.norm.vep.vcf"     # VEP refuses to overwrite a leftover from an earlier run
perl "$VCF2MAF" "${args[@]}"
rm -f "$o/$pid.pass.norm.vcf"
log "$pid: $(grep -vc '^#' "$OUT/maf/$pid.maf") PASS variants (minus header)"
