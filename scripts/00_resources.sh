#!/usr/bin/env bash
# One-off: download/prepare reference resources and interval shards.
# Run INTERACTIVELY on a login node (compute nodes have no internet):
#   export PIPE_DIR=~/um_pipeline_v2 PLATFORM=wgs; bash scripts/00_resources.sh
#   PLATFORM=wes bash scripts/00_resources.sh     # adds the WES padded intervals + shards
# Safe to re-run: existing files are skipped.
source "${PIPE_DIR:?export PIPE_DIR}/scripts/lib/common.sh"
mkdir -p "$RES"; cd "$RES"

get() {  # get URL [outfile]
  local url="$1" out="${2:-$(basename "$1")}"
  [[ -s "$out" ]] && { log "have $out"; return; }
  log "downloading $out"; wget -q --show-progress -O "$out.part" "$url" && mv "$out.part" "$out"
}

# ---- reference FASTA (NCBI GRCh38 no-alt analysis set) ------------------------
if [[ ! -s "$REF" ]]; then
  get "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz" ref.fna.gz
  gunzip -c ref.fna.gz > "$REF" && rm -f ref.fna.gz
fi

# ---- dbSNP common SNPs for snp-pileup / FACETS (b151, GRCh38, renamed 1 -> chr1) ----
if [[ ! -s "$DBSNP_COMMON" ]]; then
  get https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF/00-common_all.vcf.gz dbsnp_nochr.vcf.gz
  # NCBI's file has no ##contig lines, so bcftools refuses to rename; do it with awk instead
  zcat dbsnp_nochr.vcf.gz \
    | awk 'BEGIN{OFS="\t"} /^#/{print; next} {$1=($1=="MT" ? "chrM" : "chr"$1); print}' \
    | bgzip -c > "$DBSNP_COMMON.tmp" && mv "$DBSNP_COMMON.tmp" "$DBSNP_COMMON"
  tabix -f -p vcf "$DBSNP_COMMON" && rm -f dbsnp_nochr.vcf.gz
fi

# ---- reference indexes ----------------------------------------------------
need "$REF"
[[ -s "$REF.fai" ]] || samtools faidx "$REF"
[[ -s "${REF%.*}.dict" ]] || gatk CreateSequenceDictionary -R "$REF"

# ---- GATK somatic best-practice resources (GRCh38) -------------------------
B=https://storage.googleapis.com/gatk-best-practices/somatic-hg38
for f in af-only-gnomad.hg38.vcf.gz small_exac_common_3.hg38.vcf.gz 1000g_pon.hg38.vcf.gz; do
  get "$B/$f"; get "$B/$f.tbi"
done
get https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/wgs_calling_regions.hg38.interval_list

# ---- somalier sites ----------------------------------------------------------
get https://github.com/brentp/somalier/files/3412456/sites.hg38.vcf.gz

# ---- coding territory for TMB (GENCODE basic CDS, merged) ---------------------
if [[ ! -s "$CDS_BED" ]]; then
  get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.basic.annotation.gtf.gz
  zcat gencode.v46.basic.annotation.gtf.gz \
    | awk -F'\t' '$3=="CDS" && $1~/^chr([0-9]+|X|Y)$/{print $1"\t"$4-1"\t"$5}' \
    | sort -k1,1V -k2,2n | bedtools merge > "$CDS_BED"
fi

# ---- dNdScv GRCh38 RefCDS ---------------------------------------------------------
get https://github.com/im3sanger/dndscv_data/raw/master/data/RefCDS_human_GRCh38_GencodeV18_recommended.rda \
    "$(basename "$DNDSCV_REFCDS")"

# ---- VEP cache (~25 GB). Skip if you already have the 115 cache (e.g. copy from DCU server)
if [[ ! -d "$VEP_CACHE/homo_sapiens" ]]; then
  log "VEP cache missing: download homo_sapiens_vep_${VEP_VERSION}_GRCh38.tar.gz into $VEP_CACHE and untar,"
  log "  or copy ~/wes VEP cache from the DCU server. Not downloading automatically (size)."
fi

# ---- WES: padded capture intervals ---------------------------------------------------
if [[ "$PLATFORM" == "wes" && ! -s "$CALLING_INTERVALS" ]]; then
  need "$CAPTURE_BED"
  cut -f1,2 "$REF.fai" | grep -E '^chr([0-9]+|X|Y)\b' > genome.txt
  bedtools slop -i "$CAPTURE_BED" -g genome.txt -b "$CAPTURE_PAD" | sort -k1,1V -k2,2n \
    | bedtools merge > wes_padded.bed
  gatk BedToIntervalList -I wes_padded.bed -SD "${REF%.*}.dict" -O "$CALLING_INTERVALS"
fi

# ---- CNVkit bins -------------------------------------------------------------------------
[[ -s access.bed ]] || cnvkit.py access "$REF" -o access.bed
if [[ ! -s "$CNVKIT_TARGETS" ]]; then
  if [[ "$PLATFORM" == "wes" ]]; then
    cnvkit.py target "$CAPTURE_BED" --split -o "$CNVKIT_TARGETS"
    cnvkit.py antitarget "$CNVKIT_TARGETS" -g access.bed -o "$CNVKIT_ANTITARGETS"
  else
    grep -E '^chr([0-9]+|X|Y)\b' access.bed > access_primary.bed
    cnvkit.py target access_primary.bed --split --avg-size 5000 -o "$CNVKIT_TARGETS"
    : > "$CNVKIT_ANTITARGETS"     # WGS mode has no antitargets
  fi
fi

# ---- Manta / Strelka2 call regions (bgzipped BED: primary chromosomes, or padded capture) --
if [[ ! -s "$CALL_REGIONS_BED" ]]; then
  if [[ "$PLATFORM" == "wes" ]]; then
    bgzip -c wes_padded.bed > "$CALL_REGIONS_BED"
  else
    awk -v OFS='\t' '$1~/^chr([0-9]+|X|Y)$/{print $1,0,$2}' "$REF.fai" | bgzip -c > "$CALL_REGIONS_BED"
  fi
  tabix -f -p bed "$CALL_REGIONS_BED"
fi

# ---- MSIsensor-pro microsatellite list (slow-ish, once) --------------------------------------
[[ -s "$MSI_LIST" ]] || msisensor-pro scan -d "$REF" -o "$MSI_LIST"

# ---- GISTIC2 hg38 reference gene file: ships inside the GISTIC2 install (refgenefiles/) --------
[[ -s "$GISTIC_REFGENE" ]] || log "copy hg38.UCSC.add_miR.160920.refgene.mat from the GISTIC2 install (refgenefiles/) to $GISTIC_REFGENE"

# ---- interval shards for scatter --------------------------------------------------------
if [[ ! -d "shards_$PLATFORM" ]]; then
  gatk SplitIntervals -R "$REF" -L "$CALLING_INTERVALS" --scatter-count "$N_SHARDS" \
    --subdivision-mode BALANCING_WITHOUT_INTERVAL_SUBDIVISION -O "shards_$PLATFORM"
fi
log "resources ready in $RES ($(shard_list | wc -l) shards for $PLATFORM)"
