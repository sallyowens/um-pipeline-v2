# sample_lists_template.R - copy to sample_lists.R in your data folder (DATA_DIR) and fill in.
# sample_lists.R holds patient/sample IDs, so it is git-ignored and never committed.
# Every list may be left empty: c().

# ---- WGS ----------------------------------------------------------------------
WGS_EXCLUDE   <- c()   # tumours left out of all figures/stats (e.g. contaminated, no tumour signal)
WGS_NO_CLIN   <- c()   # tumours shown in genomic figures but without clinical data (identity unconfirmed)
WGS_PAIRED_NO_FACETS <- c()   # paired tumours whose copy number comes from CNVkit because FACETS could not fit

# somalier plots (plot_somalier.R)
WGS_PAIR_OVERRIDE <- c()   # named: c("<tumour id>" = "B_<blood sample>") for re-paired samples
WGS_TUMOUR_ONLY   <- c()   # tumours run without a blood
WGS_FLAGGED       <- c()   # kept, but flagged for contamination
WGS_DROPPED       <- c()   # tumours dropped before analysis
WGS_MIXUP_SAMPLES <- c()   # samples (with T_/B_ prefix) shown in the mix-up heatmap
