# UM WGS/WES pipeline v2

Somatic, copy-number analysis of uveal melanoma tumour/blood sequencing, starting from aligned BAMs (GRCh38).
The same scripts run whole-genome and whole-exome data (MeluXina HPC); `PLATFORM=wgs|wes` switches between them.
What it produces, per cohort:
- QC table and usable-sample counts, sample-identity check (somalier)
- Somatic SNVs/indels: Mutect2, with Strelka2 as a second caller; annotated MAF
- TMB, mutational signatures, dNdScv driver analysis
- Copy number: FACETS purity/ploidy and allele-specific CN, CNVkit, arm-level UM calls (monosomy 3, isodisomy 3, 8q gain, 1p, 6p); comparison with FISH
- Structural variants (Manta), MSI score (MSIsensor-pro)
- Candidate-gene tables, incl. DNA-damage-response genes (ATM, ATR, PRKDC, PARP10); BAP1/MBD4/ATM biallelic check (mutation + loss of the other copy)
- Survival analysis (MFS/OS) against the CN categories
- Accuracy benchmark against SEQC2 HCC1395 (somatic)

Germline variant analysis is not part of this repository.


---

## Why the scripts are numbered

The number tells you **where a script sits in the run order**. The first digit is the stage; the second is the order within that stage. Gaps are left on purpose so a step can be added later without renumbering everything.

| Prefix | Stage | Needs the BAMs? | Run by |
|---|---|---|---|
| `00_` | One-off setup: download and prepare reference files | no | by hand, once |
| `1x_` | **Per batch, while the BAMs are uploaded**: QC, variant calling, SVs, MSI | **yes** | `run_batch.sh` |
| `19_` | End-of-batch check; deletes the batch's BAMs only if every output exists | – | `run_batch.sh` |
| `2x_` | Somatic post-processing: filtering, cohort panel of normals, annotation | no | `run_batch.sh` (20) / `run_post.sh` |
| `3x_` | Copy number | no | `run_post.sh` |
| `5x_` | Cohort summary tables | no | `run_post.sh` |

Scripts without a number are helpers: `run_batch.sh`, `run_post.sh`, `pack.sh`, `submit.sh`, `setup_software.sh`, and everything in `scripts/lib`, `scripts/py`, `scripts/R`.

The split at `19` is the important one. On MeluXina the BAMs (~600 GB per batch of 4 pairs) don't fit in the storage quota all at once, so everything that reads a BAM runs while that batch is uploaded (`1x`), and everything after only needs the much smaller result files.

---

## Folder layout

```
config/config.sh              the ONLY file you normally edit: paths, cluster account, thresholds
config/samples_template.tsv   format for the sample sheet (real sheets are not committed)
config/clinical_template.tsv  format for clinical + FISH data (real file is not committed)
config/candidate_genes.tsv    genes reported in the candidate-gene tables (hotspot codons per gene)
config/um_hotspots.bed        UM hotspot codons (GRCh38) used by the hotspot rescue in 22_somatic_finalise
config/exclude_<platform>.txt tumours to leave out of cohort analyses, one ID per line (git-ignored)
config/fish_probes_template.tsv
env/*.yml                     conda environments (core, VEP, R, python-2)
scripts/                      pipeline steps (numbered) + helpers
validation/                   SEQC2 somatic accuracy benchmark
analysis/                     figures and statistics made from the pipeline outputs (see analysis/README.md)
docs/                         pipeline figure
```

Patient-level files (sample sheets, clinical data, BAM lists) are listed in `.gitignore` and must never be committed.

---

## 1. One-off setup

On a login node (needs internet):
```bash
export PIPE_DIR=~/um_pipeline_v2
bash scripts/setup_software.sh              # Miniforge, 4 conda envs, vcf2maf, prebuilt Strelka2
PLATFORM=wgs bash scripts/00_resources.sh   # reference FASTA, gnomAD, PoN, dbSNP, intervals, ...
```
Run `00_resources.sh` inside `screen`; it takes about an hour (the MSIsensor scan is the slow part). It can be re-run safely and skips files it already has.

Software notes:
- **Strelka2** uses Illumina's prebuilt 2.9.10 release; the bioconda build segfaults on MeluXina.
- **CNVkit** must be ≥ 0.9.10 (older versions break with pandas 2).
- **GISTIC2** is not on conda; it's off by default (`RUN_GISTIC=0`) until installed by hand.
- **VEP 115 cache** (~25 GB) is not downloaded automatically. Put it in `$RES/vep_cache` before `22_somatic_finalise`.

The BAMs must be aligned to the same reference as `REF` in `config.sh` (here the GRCh38 no-alt analysis set, 195 contigs). `10_bam_stage` checks every BAM and stops if chr1–22/X/Y names or lengths differ.

### Input BAMs (how they were made – outside this pipeline)
- **WGS:** Novogene's delivered BAMs (BWA, GRCh38; duplicates marked with sambamba), used as delivered – not realigned.
- **WES:** realigned from FASTQ on the DCU server (May 2026): `bwa mem -M` v0.7.19 to the GRCh38 no-alt analysis set, read group per lane →
  `samtools view -F 4 -F 256 -F 2048 -q 10` (unmapped, secondary, supplementary and MAPQ < 10 removed) → `fixmate -m` → sort → merge lanes →
  `samtools markdup` (v1.13; duplicates **marked, not removed**). Check any BAM with `samtools view -H <bam> | grep '^@PG'`.
- Marked duplicates are excluded from depth (mosdepth) and variant calling, so all depths in the QC report are after duplicate removal.
  Samples with > 50% duplicates are flagged, not excluded, if they still pass the depth thresholds.
- Because secondary/supplementary (split) reads were removed from the WES BAMs, Manta structural-variant calls on WES are under-called;
  use WGS for SVs. Unmapped reads were removed too, so "mapped %" is 100% for every WES BAM and not informative.

## 2. Sample sheet

Tab-separated, one row per patient (see `config/samples_template.tsv`):

| column | content |
|---|---|
| patient | patient ID |
| tumour_bam | tumour BAM file name, or `-` |
| normal_bam | blood BAM file name, or `-` |
| mode | `paired`, `tumour_only` or `normal_only` |
| batch | `b01`, `b02`, ... |

Build it from a list of BAM names (`T_<id>...bam` / `B_<id>...bam`):
```bash
python3 scripts/py/make_samplesheet.py bam_list.txt --batch-size 4 --exclude T_<id> > config/samples_wgs.tsv
```
- `--unpair <id> ...` turns a pair whose tumour and blood don't match (somalier) into a tumour-only row plus a separate normal-only row. Only for a **clean** tumour whose blood is missing or mislabelled; see *Tumour/blood mismatches* below for when to exclude instead.
- `--last <id> ...` puts samples still under investigation in the final batches.

## 3. Per batch (BAMs uploaded)

Upload one batch's BAMs and `.bai` files to `$BAM_DIR`, then:
```bash
cd ~/um_pipeline_v2 && export PIPE_DIR=~/um_pipeline_v2
PLATFORM=wgs DELETE_BAMS=1 bash scripts/run_batch.sh b01
```
Use `DELETE_BAMS=0` for the first batch so you can inspect everything before BAMs are removed.

| Step | What it does | Per |
|---|---|---|
| `10_bam_stage` | BAM integrity + reference check, read groups, duplicate check, flagstat/stats, mosdepth (depth, callable bases), somalier extract, GetPileupSummaries, CNVkit coverage, snp-pileup for FACETS | patient |
| `11_mutect2_scatter` | Mutect2 tumour/normal (or tumour-only) with gnomAD, 1000G PoN and F1R2 counts | patient × 24 shards |
| `12_normal_scatter` | Mutect2 on each blood alone (input for the cohort PoN) | normal × 24 shards |
| `13_sv_strelka_msi` | MSIsensor-pro, Manta, Strelka2 | patient |
| `19_batch_check` | checks every expected output exists; then (if `DELETE_BAMS=1`) deletes the batch's BAMs | batch |
| `20_somatic_filter` | read-orientation model, contamination, FilterMutectCalls; then clears the bulky shard files | tumour |

Monitoring:
```bash
squeue -u $USER                                        # PENDING (Dependency) = waiting for the previous step
sacct -u $USER -S <date> -X --format=JobID%10,JobName%20,State%12,Elapsed
tail -n 5 $OUT/logs/<step>_<jobid>/task_*.log          # per-task logs
cat $OUT/logs/<step>_<jobid>/FAILED_TASKS              # which tasks failed
myquota                                                # node-hours + storage
```
If a step fails, the steps after it show `DependencyNeverSatisfied`. `scancel -u $USER`, fix the cause, and rerun only what's needed (see *Rerunning* below). Nothing is deleted unless `19_batch_check` passes.

**Why everything runs inside one node:** MeluXina allocates and bills whole nodes (128 cores). `pack.sh` submits each step as one node job, and `lib/pack_runner.sh` runs that step's small tasks in parallel inside it. A batch of 4 WGS pairs uses roughly 12 node-hours.

## 4. After all batches

```bash
PLATFORM=wgs bash scripts/run_post.sh
```
| Step | Output |
|---|---|
| `20_somatic_filter` | any tumours not yet filtered |
| `21_cohort_pon` | panel of normals from all bloods → `cohort_pon/` |
| `22_somatic_finalise` | cohort-PoN mask, PASS, normalise, tag calls Strelka2 agrees with (`callers=both`), VEP + vcf2maf → `maf/` |
| `30_facets` | purity, ploidy, allele-specific copy number + plots |
| `31_cnvkit` | pooled-normal reference, purity-adjusted CN calls + scatter plots |
| `32_cn_arm_calls` | `cn_arm_calls.tsv` (monosomy 3, isodisomy 3, partial 3, 8q gain, 1p loss, 6p gain, category 1–4) and FISH concordance if FISH data are in `clinical.tsv` |
| `33_gistic` | recurrent arm-level and focal CN changes (if `RUN_GISTIC=1`) |
| `50_summarise` | QC report, somalier identity check (`51_somalier`), `cohort.maf`, `tmb.tsv`, candidate genes, BAP1/MBD4/ATM biallelic status, copy number at BAP1/MBD4/ATM/ATR/PRKDC/PARP10, SV/MSI summary, signatures |

Then, by hand:
```bash
# reported TMB: consensus, protein-altering calls with VAF >= 0.10, per callable coding Mb.
# (tmb.tsv from 50_summarise counts every PASS call; most calls below VAF 0.10 are noise.)
cd $W/<platform>
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="VAF") v=i; print; next} $v!="NA" && $v>=0.10' cohort.maf > cohort_vaf10.maf
python3 $PIPE_DIR/scripts/py/tmb.py --maf cohort_vaf10.maf --samples $SAMPLES --mosdepth-dir $OUT/mosdepth \
        --cds $CDS_BED --platform <platform> --hypermut 10 --consensus --out tmb_vaf10.tsv
#   (for WES, ignore the "hypermutated:" line tmb.py prints - it reads TMB_genome, which is NA for exomes;
#    use the hypermutated column in the file)

conda activate um_v2_r
# dNdScv on matched pairs (WGS + WES together), hypermutated tumours (from tmb_vaf10.tsv) excluded
Rscript scripts/R/dndscv_run.R $W/wgs/cohort.maf,$W/wes/cohort.maf $W/wgs/tmb_vaf10.tsv,$W/wes/tmb_vaf10.tsv \
        $W/resources/RefCDS_human_GRCh38_GencodeV18_recommended.rda $W/dndscv
# dNdScv on one platform, two ways: (A) matched pairs, (B) pairs + tumour-only
# (tumour-only calls kept only if absent from gnomAD and VAF >= 0.10); exclusions from config/exclude_<platform>.txt
Rscript scripts/R/dndscv_wes.R $W/wes/cohort.maf $W/wes/tmb_vaf10.tsv \
        $W/resources/RefCDS_human_GRCh38_GencodeV18_recommended.rda $W/wes/dndscv
# survival: MFS primary, OS secondary, stratified by platform
Rscript scripts/R/survival.R config/clinical.tsv $W/wgs/cn_arm_calls.tsv,$W/wes/cn_arm_calls.tsv \
        $W/wgs/cohort.maf,$W/wes/cohort.maf $W/survival tumour_size_mm
```

## Re-checking BAMs that failed QC

BAMs that failed the depth check are kept in `$WORK/bam/qc_fail`, not deleted. To re-measure them all with the
same rule as the pipeline (mosdepth, MAPQ >= 20, duplicates excluded, over the capture targets):
```bash
PLATFORM=wes scripts/submit.sh scripts/qcfail_depth.sh -N 1 -t 03:00:00 -J qcfail_depth
```
Output: `$WORK/wes/qc_fail_depth.tsv` (depth and PASS/fail at 30x tumour / 20x blood). Run somalier on any that
pass before adding them to the sample sheet.

## Rerunning part of a batch

Run a single step for one batch, then chain the check and filter after it:
```bash
export PIPE_DIR=~/um_pipeline_v2 PLATFORM=wgs BATCH=b01 DELETE_BAMS=0
S=$PIPE_DIR/scripts
j13=$($S/pack.sh $S/13_sv_strelka_msi.sh 4 4 16)                       # script, tasks, parallel, hours
j19=$($S/submit.sh $S/19_batch_check.sh --dependency=afterok:$j13)
j20=$($S/pack.sh $S/20_somatic_filter.sh 4 4 6 --dependency=afterok:$j19)
```
Only some tasks failed? Rerun just those: `TASKS="2 7" BATCH=b01 bash scripts/pack.sh scripts/11_mutect2_scatter.sh 96 32 24`.
Steps skip work whose outputs already exist.

---

## Key design decisions

**Two callers.** Every Mutect2 PASS call goes in the MAF; calls Strelka2 also made are tagged `callers=both`. TMB, signatures and dNdScv use only `both` (`USE_CONSENSUS=1`); driver tables show everything so a real driver missed by one caller is still visible (review those in IGV). Tumour-only samples can't run Strelka2 and are labelled `callers=mutect2`.

**Cohort panel of normals.** Because the BAMs are only on the cluster one batch at a time, Mutect2 calls with GATK's public 1000G PoN, and the cohort PoN (built from all the bloods) is applied afterwards as a mask.

**Hotspot rescue.** Known UM hotspots (GNAQ/GNA11 Q209 and R183, PLCB4 D630, CYSLTR2 L129, SF3B1 R625/K666/K700,
SRSF2 P95; `config/um_hotspots.bed`) can be removed by Mutect2 filters such as `haplotype` or `normal_artifact`.
`22_somatic_finalise` keeps a filtered call at these positions if the tumour has >= 3 alt reads and VAF >= 0.05,
marks it `HOTSPOT_RESCUE=<original filter>` and sets it to PASS. Review rescued calls in IGV.
PLCB4 D630 (ENST00000378501) is D642 on the canonical transcript, so `candidate_genes.tsv` lists both codons.

**TMB.** Reported TMB counts consensus (`callers=both`), protein-altering calls with VAF >= 0.10 per callable
coding Mb (`tmb_vaf10.tsv`, see section 4). Tumour-only samples get no TMB.

**Contamination.** Mutect2 corrects for it (CalculateContamination); Strelka2 does not. A contaminated tumour shows many Strelka2-only low-VAF calls, but the consensus set is protected. Check `contamination.table` values > 0.02 and the somalier all-vs-all output for where extra DNA came from.

**Hypermutators.** Tumours above `HYPERMUT_PER_MB` are reported separately and excluded from dNdScv and cohort signatures. A very high CpG>TpG fraction points to MBD4 deficiency.

**Tumour/blood mismatches.** Check `somalier` all-vs-all first, and look at the whole row for each sample, not just its intended partner. Unpairing only removes the wrong blood; it does not tell you whose tumour it is or whether it is one person's DNA.
- *Label swap* – the blood matches a different tumour (~1.0) and nothing else: the two samples are the same person, so run them as a pair for somatic analyses (mutations, TMB, copy number). Somalier does **not** say which patient that person is – it could be the patient on the tumour label or the one on the blood label. Keep the pair out of clinical analyses until the identity is confirmed from lab records (cross-check genetic sex against both patients' records, and the tumour's chr3/8q and BAP1 status against each patient's FISH and BAP1 IHC).
- *Clean tumour, no matching blood* – the tumour matches nobody else (relatedness ~0 to all others, contamination < 2%): `--unpair`. The tumour stays in copy number and hotspot drivers; it is excluded from TMB, signatures and dNdScv. It goes into clinical analyses **only after its identity is confirmed** from lab records, because without its own blood nothing in the data proves which patient it came from.
- *Mixed or contaminated tumour* – relatedness ~0.5 to a second person, or raised relatedness to many samples (a "contamination stripe"), or CalculateContamination > ~5%: exclude from mutation analyses and clinical analyses; unpairing does not fix it.
- *Tumour DNA in the blood (tumour-in-normal)* – somalier can't see this, because tumour and blood from one person share the same genotype. Check the blood for the tumour's own changes: reads carrying the tumour's driver mutation at its hotspot, or chr3 loss / 8q gain in the blood's copy number. A few such reads make Mutect2 filter a real mutation as `normal_artifact` (the hotspot rescue recovers known UM hotspots); more than that means the blood is not a usable normal.
- *Unmatched blood* – use it only as normal-only (panel of normals) if it is clean and really a blood (no UM hotspot mutations, low contamination); never as the matched normal for any tumour. A "blood" carrying tumour mutations would mask real somatic calls in the panel of normals.

## Copy-number rules

All thresholds are in `config.sh`. Calls use FACETS total/minor copy number (purity- and ploidy-corrected).

- **Baseline:** 4 if ploidy ≥ 3.2 (genome-doubled), otherwise 2
- **Monosomy 3:** ≥ 80% of chr3 below baseline
- **Isodisomy 3:** ≥ 80% copy-neutral LOH
- **Partial chr3 loss:** 10–80%
- **8q gain:** ≥ 50% of 8q above baseline
- **1p loss / 6p gain:** ≥ 50% of the arm
- **Subclonal flag:** cellular fraction < 0.8 × purity
- **Category:** 1 = no chr3 loss/LOH, no 8q gain; 2 = 8q gain only; 3 = chr3 loss/LOH only; 4 = both
- **No FACETS fit:** CNVkit calls are used and flagged (LOH can't be assessed)

FISH can't detect isodisomy 3, so FISH concordance is also reported "like for like" (copy loss only).

The figures and statistics made from these tables (outside this repository) group 8q as whole-arm gain
(>= 80% of 8q above baseline) or partial gain (10-80%), and chr3 the same way, so their counts differ
from the pipeline's single `q8_gain` flag (>= 50%).

`candidate_genes.py` treats FACETS segments present in < 50% of tumour cells (cf.em < 0.5 x purity) as the
clonal baseline when reporting locus copy number, so low-fraction noise segments don't create false
homozygous deletions (e.g. BAP1 at 3p21).

## Validation

```bash
bash validation/v2_seqc2_somatic.sh download        # also needs one HCC1395 + one HCC1395BL WGS BAM
PLATFORM=wgs scripts/submit.sh validation/v2_seqc2_somatic.sh
```
- SEQC2: somatic precision/recall on chr20 at the cohort's depths, using the same Mutect2 functions (`scripts/lib/somatic.sh`)

## Main tools

GATK 4.6 (Mutect2), Strelka2 2.9.10, Manta, MSIsensor-pro, FACETS, CNVkit, GISTIC2, somalier, mosdepth, samtools/bcftools, VEP 115 + vcf2maf, MutationalPatterns, dNdScv, R survival.