# Analysis scripts (figures and statistics)

These run **after** the pipeline, on its output tables, on a laptop (R + RStudio) – except `recurrent_genes.R`,
which runs on the cluster next to `cohort.maf`. They make the WGS figures and statistics used in the thesis/poster.
WES versions will be added when that analysis is finished.

## Setup
1. Copy the pipeline outputs you need into one folder (`DATA_DIR`), e.g. `poster_data/`:
   `cn_arm_calls.tsv`, `candidate_genes_mutations.tsv`, `tmb_vaf10.tsv`, `qc_report_per_sample.tsv`,
   `facets/*.cncf.tsv`, `cnvkit/*.call.cns`, `relate.pairs.tsv` (somalier), and the clinical spreadsheet.
2. Copy `sample_lists_template.R` to `DATA_DIR/sample_lists.R` and fill in the sample IDs to exclude/flag.
   **`sample_lists.R` holds patient IDs: it is git-ignored and must never be committed.** Without it the scripts
   run with no exclusions and warn.
3. Set `DATA_DIR` at the top of each script, then Source it.
   R packages: `data.table`, `ggplot2`, `patchwork`, `readxl`, `survival`, `ggrepel`.

## Scripts (`wgs/`)
| Script | Makes |
|---|---|
| `poster_figures.R` | oncoplot (drivers + copy number + clinical rows), genome-wide CN heatmap, arm-level frequencies, TMB plot → `figures/` |
| `poster_stats.R` | WGS vs FISH agreement (κ) and discordant cases; BAP1 mutation / chr3 vs BAP1 IHC; histology and metastasis tests (Fisher); Kaplan–Meier OS/MFS by chr3; driver genes vs clinical groups with BH-adjusted q-values → `stats/` + figures |
| `plot_somalier.R` | sample-identity figures from somalier: tumour–blood pairs, mix-up heatmap, IBS0/IBS2 plot, mix-up table |
| `recurrent_genes.R` | (cluster) recurrently mutated genes beyond the UM drivers, protein-altering consensus calls with VAF ≥ 0.10 |

## Definitions used in the figures
- Driver mutations: GNAQ/GNA11 hotspots at any VAF; other driver-gene mutations need VAF ≥ 0.10.
- chr3: whole loss ≥ 80% of the chromosome below baseline, partial 10–80%; 8q: whole-arm gain ≥ 80%, partial 10–80%.
- TMB: `tmb_vaf10.tsv` (consensus, protein-altering, VAF ≥ 0.10; hypermutated tumours shown but left out of the median).
- Metastasis analysis: metastasised, or no metastasis with ≥ 5 years since surgery; early metastasis < 24 months.
- Tumours whose identity is unconfirmed (`WGS_NO_CLIN`) appear in the genomic figures but not in clinical statistics.
