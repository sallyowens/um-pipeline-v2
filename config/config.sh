# =====================================================================
# UM pipeline v2 - configuration
# Edit this file only. Every script sources it via scripts/lib/common.sh
# One config per platform: copy to config_wes.sh and change the WES block.
# =====================================================================

# ---- platform: "wgs" or "wes" -----------------------------------------
PLATFORM="${PLATFORM:-wgs}"

# ---- SLURM ------------------------------------------------------------
SLURM_ACCOUNT="p201492"          # MeluXina project (leave empty on DCU server)
SLURM_PARTITION="cpu"
SLURM_QOS="default"
NODE_CORES=128                   # MeluXina CPU node; jobs get WHOLE nodes (OverSubscribe=EXCLUSIVE)
NODE_MEM_GB=240                  # usable memory per node (128 x 1920 MB)

# ---- locations ---------------------------------------------------------
PIPE_DIR="${PIPE_DIR:-$HOME/um_pipeline_v2}"       # this repo
WORK="${WORK:-/project/home/p201492/um_v2}"         # results root (keep < quota)
BAM_DIR="$WORK/bam"                                 # BAMs for the CURRENT batch
RES="$WORK/resources"                               # reference + resources
CONDA_SH="/project/home/p201492/software/miniforge3/etc/profile.d/conda.sh"   # made by scripts/setup_software.sh
CONDA_ENV="um_v2"
VEP_ENV="um_v2_vep"            # VEP + vcf2maf - env/um_v2_vep.yml
R_ENV="um_v2_r"                # R: FACETS, CN calls, signatures, dNdScv, survival - env/um_v2_r.yml
PY2_ENV="um_v2_py2"            # Strelka2 + Manta (python 2.7 tools) - env/um_v2_py2.yml
GISTIC_ENV="um_v2_gistic"      # GISTIC2 - env/um_v2_gistic.yml

# ---- reference (must be the build the BAMs were aligned to) -------------
REF="$RES/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
# 01_preflight checks every BAM's @SQ lines against "$REF.fai".
# If Novogene used a different hg38 FASTA, put THAT fasta here instead.

# ---- GATK somatic resources (downloaded by 00_resources.sh) -------------
GNOMAD="$RES/af-only-gnomad.hg38.vcf.gz"
COMMON_BIALLELIC="$RES/small_exac_common_3.hg38.vcf.gz"
PUBLIC_PON="$RES/1000g_pon.hg38.vcf.gz"
WGS_CALLING_REGIONS="$RES/wgs_calling_regions.hg38.interval_list"
DBSNP_COMMON="$RES/00-common_all_chr.vcf.gz"      # for snp-pileup (FACETS); reuse existing file
SOMALIER_SITES="$RES/sites.hg38.vcf.gz"
MSI_LIST="$RES/microsatellites.list"           # msisensor-pro scan (00_resources.sh)
CALL_REGIONS_BED="$RES/call_regions_$PLATFORM.bed.gz"   # Manta/Strelka2 regions (bgzipped)
GISTIC_REFGENE="$RES/hg38.UCSC.add_miR.160920.refgene.mat"   # ships with GISTIC 2.0.23
CDS_BED="$RES/gencode_cds.bed"                    # coding territory for TMB
VEP_CACHE="$RES/vep_cache"                        # VEP 115 GRCh38 cache dir
VEP_VERSION=115
VCF2MAF="/project/home/p201492/software/vcf2maf-1.6.22/vcf2maf.pl"   # downloaded by setup_software.sh
DNDSCV_REFCDS="$RES/RefCDS_human_GRCh38_GencodeV18_recommended.rda"

# ---- scatter ------------------------------------------------------------
N_SHARDS=24                                        # Mutect2 shards per sample

# ---- platform-specific -------------------------------------------------
if [[ "$PLATFORM" == "wes" ]]; then
  CAPTURE_BED="$RES/S07604514_Covered_final_chr.bed"
  CAPTURE_PAD=100
  CALLING_INTERVALS="$RES/wes_padded.interval_list"   # made by 00_resources.sh
  CNVKIT_METHOD="hybrid"
  SNP_PILEUP_MIN="25,0"     # min normal,tumour reads at a SNP
  FACETS_CVAL=150; FACETS_NBHD=250
  SAMPLES="$PIPE_DIR/config/samples_wes.tsv"
else
  CAPTURE_BED=""
  CALLING_INTERVALS="$WGS_CALLING_REGIONS"
  CNVKIT_METHOD="wgs"
  SNP_PILEUP_MIN="10,0"
  FACETS_CVAL=300; FACETS_NBHD=1000   # tune after looking at the first FACETS plots
  SAMPLES="$PIPE_DIR/config/samples_wgs.tsv"
fi
OUT="$WORK/$PLATFORM"                                # all outputs for this platform
CNVKIT_TARGETS="$RES/cnvkit_targets_$PLATFORM.bed"
CNVKIT_ANTITARGETS="$RES/cnvkit_antitargets_$PLATFORM.bed"

# ---- QC thresholds (dedup depth; mosdepth excludes duplicates) ----------
MIN_DEPTH_TUMOUR=30
MIN_DEPTH_NORMAL=20
MIN_MAPPED_PCT=95
WARN_DUP_PCT=50           # flagged for artefact review, NOT excluded
CALLABLE_T=10             # callable base: tumour depth >= 10 ...
CALLABLE_N=8              # ... and normal depth >= 8 (TMB denominator)

# ---- copy-number calling rules (FACETS, ploidy-relative) ----------------
CN_MONO3_FRAC=0.80        # >=80% of chr3 below ploidy -> monosomy 3
CN_PARTIAL_MIN=0.10       # 10-80% -> partial chr3 loss
CN_GAIN8Q_FRAC=0.50       # >=50% of 8q above ploidy -> 8q gain
CN_ARM_FRAC=0.50          # 1p loss / 6p gain
CN_SUBCLONAL_RATIO=0.80   # cellular fraction < 0.8 x purity -> subclonal flag

# ---- clinical / FISH (patient IDs without T_/B_; see config/clinical_template.tsv) ----
CLINICAL="$PIPE_DIR/config/clinical.tsv"

# ---- validation (validation/*.sh) -----------------------------------------
SEQC2_T_BAM="$WORK/validation/HCC1395_T.bam"   # download from the SEQC2 FTP (see validation/README)
SEQC2_N_BAM="$WORK/validation/HCC1395BL_N.bam"

# ---- second caller / extras --------------------------------------------------
RUN_STRELKA=1             # Strelka2 somatic (paired only) -> Mutect2 calls tagged if Strelka2 agrees
STRELKA_DIR="/project/home/p201492/software/strelka-2.9.10.centos6_x86_64"   # prebuilt release (setup_software.sh)
MANTA_DIR="/project/home/p201492/software/manta-1.6.0.centos6_x86_64"        # prebuilt release (setup_software.sh)
RUN_MANTA=1               # structural variants (+ Strelka2 candidate indels)
RUN_MSI=1                 # MSIsensor-pro tumour/normal score
RUN_GISTIC=0              # GISTIC2 is not on conda; set to 1 once installed manually (see README)
USE_CONSENSUS=1           # TMB / signatures / dNdScv use only variants called by BOTH callers
FISH_PROBES="$PIPE_DIR/config/fish_probes.tsv"   # probe coordinates for locus-level FISH comparison

# ---- downstream ----------------------------------------------------------
HYPERMUT_PER_MB=10        # TMB above this -> excluded from dNdScv, reported separately
