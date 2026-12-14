#!/usr/bin/env bash
#SBATCH -J bam_stage
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
# Everything that needs the BAMs EXCEPT Mutect2 (11/12).
# One array task per patient row in BATCH:
#   BATCH=b01 scripts/submit.sh scripts/10_bam_stage.sh --array=0-<n-1>
# Per BAM: integrity + reference check, read-group fix, dup-mark check, flagstat/stats,
#          mosdepth (depth, breadth, callable bases), somalier extract,
#          GetPileupSummaries, CNVkit coverage.
# Per pair: snp-pileup for FACETS.
source "${PIPE_DIR:?}/scripts/lib/common.sh"
source "$PIPE_DIR/scripts/lib/somatic.sh"
: "${BATCH:?set BATCH=b01 etc}"

row=$(row_n "$BATCH" '.*' "${SLURM_ARRAY_TASK_ID:-0}")
[[ -n "$row" ]] || die "no row ${SLURM_ARRAY_TASK_ID} in batch $BATCH"
pid=$(col "$row" 1); tb=$(bam_path "$(col "$row" 2)"); nb=$(bam_path "$(col "$row" 3)"); mode=$(col "$row" 4)
log "patient $pid ($mode) batch $BATCH"

for d in qc mosdepth somalier pileups cnvkit/cov snp_pileup sm; do mkdir -p "$OUT/$d"; done

check_reference() {   # BAM contigs chr1-22,X,Y must match the reference names AND lengths
  local bam="$1" bad
  # plain awk lookup (join + sort broke on MeluXina's locale)
  bad=$(samtools view -H "$bam" | awk -F'\t' '
        NR==FNR { if ($1 ~ /^chr([0-9]+|X|Y)$/) want[$1]=$2; next }
        /^@SQ/  { sn=""; ln=""; for (i=2;i<=NF;i++) { if ($i~/^SN:/) sn=substr($i,4); if ($i~/^LN:/) ln=substr($i,4) }; got[sn]=ln }
        END     { for (c in want) if (!(c in got) || got[c]!=want[c]) print c"\tref="want[c]"\tbam="((c in got)?got[c]:"MISSING") }' \
        "$REF.fai" -)
  [[ -z "$bad" ]] || die "$bam does not match $REF (name/length):"$'\n'"$bad"
}

prep_bam() {          # read group with SM, duplicates marked; modifies the uploaded COPY only
  local bam="$1" sm; sm=$(basename "$bam" .bam)
  samtools quickcheck "$bam" || die "corrupt/truncated: $bam"
  check_reference "$bam"
  if [[ -z "$(sm_of "$bam")" ]]; then
    log "adding read group SM:$sm to $bam"
    samtools addreplacerg -@ "$THREADS" -r "ID:$sm" -r "SM:$sm" -r "PL:ILLUMINA" -r "LB:$sm" -o "$bam.rg.bam" "$bam"
    mv "$bam.rg.bam" "$bam"; rm -f "$bam.bai" "${bam%.bam}.bai"
  fi
  [[ -s "$bam.bai" || -s "${bam%.bam}.bai" ]] || samtools index -@ "$THREADS" "$bam"
  samtools flagstat -@ "$THREADS" -O tsv "$bam" > "$OUT/qc/$sm.flagstat.tsv"
  if awk -F'\t' '$3=="duplicates" && $1==0{f=1} END{exit !f}' "$OUT/qc/$sm.flagstat.tsv"; then
    log "no duplicates marked in $bam -> MarkDuplicates (mark only)"
    gk MarkDuplicates -I "$bam" -O "$bam.md.bam" -M "$OUT/qc/$sm.markdup_metrics.txt" --CREATE_INDEX false
    mv "$bam.md.bam" "$bam"; samtools index -@ "$THREADS" "$bam"
    samtools flagstat -@ "$THREADS" -O tsv "$bam" > "$OUT/qc/$sm.flagstat.tsv"
  fi
  sm_of "$bam" > "$OUT/sm/$sm.txt"
}

per_bam() {
  local bam="$1" sm; sm=$(basename "$bam" .bam)
  [[ -s "$OUT/sm/$sm.txt" && -s "$OUT/cnvkit/cov/$sm.targetcoverage.cnn" ]] && { log "$sm done, skipping"; return; }
  prep_bam "$bam"
  samtools stats -@ "$THREADS" "$bam" | grep '^SN' > "$OUT/qc/$sm.stats.SN.txt"
  local by=(--by 500000); [[ "$PLATFORM" == "wes" ]] && by=(--by "$CAPTURE_BED")
  MOSDEPTH_Q0=LOW MOSDEPTH_Q1=NORMAL_OK MOSDEPTH_Q2=CALLABLE \
  mosdepth -t 4 -n --fast-mode -Q 20 "${by[@]}" --thresholds 1,10,20,30 \
    --quantize "0:${CALLABLE_N}:${CALLABLE_T}:" "$OUT/mosdepth/$sm" "$bam"
  somalier extract -d "$OUT/somalier" --sites "$SOMALIER_SITES" -f "$REF" "$bam"
  gps "$bam" "$OUT/pileups/$sm.pileups.table"
  cnvkit.py coverage -p "$THREADS" -f "$REF" "$bam" "$CNVKIT_TARGETS" -o "$OUT/cnvkit/cov/$sm.targetcoverage.cnn"
  if [[ -s "$CNVKIT_ANTITARGETS" ]]; then
    cnvkit.py coverage -p "$THREADS" -f "$REF" "$bam" "$CNVKIT_ANTITARGETS" -o "$OUT/cnvkit/cov/$sm.antitargetcoverage.cnn"
  else
    printf 'chromosome\tstart\tend\tgene\tdepth\tlog2\n' > "$OUT/cnvkit/cov/$sm.antitargetcoverage.cnn"
  fi
}

[[ -n "$tb" ]] && per_bam "$tb"
[[ -n "$nb" ]] && per_bam "$nb"

if [[ "$mode" == "paired" && ! -s "$OUT/snp_pileup/$pid.snp_pileup.gz" ]]; then
  # snp-pileup order is NORMAL then TUMOUR
  snp-pileup -g -q15 -Q20 -P100 -r"$SNP_PILEUP_MIN" "$DBSNP_COMMON" \
    "$OUT/snp_pileup/$pid.snp_pileup.gz" "$nb" "$tb"
fi
log "bam stage done for $pid"
