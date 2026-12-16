# =====================================================================
# WES cohort analysis: the same figures and tests as the WGS poster scripts
# (poster_figures.R + poster_stats.R), run on the exome cohort on its own.
#
#   fig1_wes_oncoplot        drivers + copy number + clinical rows, one column per tumour
#   fig2_wes_cn_heatmap      genome-wide copy number           (needs the cn/ folder)
#   fig3_wes_arm_frequencies how often each chromosome change occurs
#   fig4_wes_tmb             TMB, matched pairs only          (needs cn/tmb_vaf10.tsv)
#   fig5_wes_fish_agreement  WES vs FISH for chr3 and 8q
#   fig6/7_wes_km_os/mfs     Kaplan-Meier by chr3 loss
#   fig8_wes_key_assoc       BAP1 / SF3B1 / EIF1AX vs chr3 loss and metastasis
#   stats/*.tsv              every table, n stated for every test
#
# Tumour-only samples (no matched blood) are kept for everything except the two
# things that genuinely need a blood: LOH / genome doubling (FACETS) and TMB.
#
# How to run (RStudio): set DATA_DIR below, then Source the whole file.
# DATA_DIR must contain:
#   candidate_genes_mutations.tsv, cn_arm_calls.tsv, tmb.tsv, master_sheet.xlsx
#   cn/   <- unzip wes_cn.zip here (CNVkit .call.cns, FACETS .cncf.tsv/.fit.tsv, tmb_vaf10.tsv)
#         optional: without it the heatmap and TMB figure are skipped and
#         genome-doubled chr3 losses are labelled "LOH not assessed".
# First time only: install.packages(c("data.table", "ggplot2", "patchwork", "readxl", "survival"))
#
# The master sheet has identifiable data. Keep it, and stats/wes_clinical_joined.tsv, local.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(readxl); library(survival)
})

# ---- 1. Settings ------------------------------------------------------------------
DATA_DIR <- "C:/Users/owenss7/Desktop/poster_data/wes"
if (length(commandArgs(TRUE))) DATA_DIR <- commandArgs(TRUE)[1]   # (for running from the command line)
MASTER  <- file.path(DATA_DIR, "master_sheet.xlsx")
CN_DIR  <- file.path(DATA_DIR, "cn")
FIG_DIR <- file.path(DATA_DIR, "figures"); OUT_DIR <- file.path(DATA_DIR, "stats")
# patient IDs live in DATA_DIR/sample_lists.R (kept off GitHub; template: analysis/sample_lists_template.R)
SAMPLE_LISTS <- file.path(DATA_DIR, "sample_lists.R")
WES_EXCLUDE <- WES_FLAG_CONTAM <- WES_FLAG_LOWDEPTH <- character(0)
if (file.exists(SAMPLE_LISTS)) source(SAMPLE_LISTS) else warning("sample_lists.R not found in DATA_DIR - no samples excluded or flagged")
EXCLUDE <- WES_EXCLUDE     # left out of everything (duplicate patient, heavy contamination)
FOLLOWUP_YEARS <- 5       # "no metastasis" only counts if operated at least this long ago
EARLY_MONTHS   <- 24      # metastasis within this many months of surgery = early
AGE_CUT        <- NA      # NA = cohort median
MIN_VAF        <- 0.10    # non-hotspot mutations below this are treated as noise
SHOW_IDS       <- FALSE   # Figure 1: print tumour IDs along the bottom
SHOW_AGE       <- FALSE   # Figure 1: include the Age row
TODAY <- Sys.Date()
dir.create(FIG_DIR, showWarnings = FALSE); dir.create(OUT_DIR, showWarnings = FALSE)

TXT  <- "#03344F"; NONE <- "#EBEBEB"; FONT <- "serif"; BASE <- 14
theme_poster <- function() theme_minimal(base_size = BASE, base_family = FONT) +
  theme(text = element_text(colour = TXT), axis.text = element_text(colour = TXT),
        panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", colour = TXT),
        legend.title = element_text(face = "bold"))
save_fig <- function(p, name, w_cm, h_cm) {
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p, width = w_cm, height = h_cm, units = "cm", device = cairo_pdf)
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width = w_cm, height = h_cm, units = "cm", dpi = 600, bg = "white")
  message("saved ", name)
}
key <- function(x) {   # "10 E0942" / "T_10E0942" -> "10E942"
  x <- toupper(gsub("\\s", "", sub("\\.final$", "", sub("^T_", "", x))))
  sub("^(\\d+)(E|RV)0*(\\d+)$", "\\1\\2\\3", x)
}
as_date <- function(x) {   # master sheet dates: Excel serial numbers or dd-mm-yyyy text
  out <- as.Date(rep(NA_character_, length(x)))
  num <- grepl("^\\d{5}(\\.\\d+)?$", x)
  out[num]  <- as.Date(as.numeric(x[num]), origin = "1899-12-30")
  out[!num] <- as.Date(x[!num], format = "%d-%m-%Y")
  out
}
wmedian <- function(x, w) { o <- order(x); w <- as.numeric(w); x[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }
has_cn <- dir.exists(CN_DIR)

# ---- 2. Copy number: one row per tumour --------------------------------------------
cn <- fread(file.path(DATA_DIR, "cn_arm_calls.tsv"))
cn[, patient := sub("^T_", "", sample)]
cn <- cn[!patient %in% EXCLUDE]
cn[, mode := fifelse(source == "facets", "Paired", "Tumour only")]   # FACETS only runs with a matched blood
cn[, wgd := fifelse(source == "facets", baseline_cn == 4, NA)]       # genome doubling needs FACETS ploidy

# chr3 LOH from the FACETS segments, when the cn/ folder is there
cn[, chr3_loh_frac := NA_real_]
if (has_cn) for (i in which(cn$source == "facets")) {
  f <- file.path(CN_DIR, paste0(cn$sample[i], ".cncf.tsv"))
  if (!file.exists(f)) next
  seg <- fread(f)[chrom == 3][!is.na(lcn.em)]
  cn$chr3_loh_frac[i] <- seg[, sum((end - start)[lcn.em == 0]) / sum(end - start)]
}
# Diploid tumour: a copy loss (tcn 1) is LOH by definition. Genome-doubled: needs the segments.
cn[, chr3_call := fcase(
  chr3_frac_loss_or_loh >= 0.8 & source == "cnvkit",                              "Loss (LOH not assessed)",
  chr3_frac_loss_or_loh >= 0.8 & baseline_cn == 2,                                "Monosomy 3 (LOH)",
  chr3_frac_loss_or_loh >= 0.8 & chr3_loh_frac >= 0.8,                            "Monosomy 3 (LOH)",
  chr3_frac_loss_or_loh >= 0.8 & !is.na(chr3_loh_frac),                           "Relative loss, no LOH",
  chr3_frac_loss_or_loh >= 0.8,                                                   "Loss (LOH not assessed)",
  chr3_frac_loss_or_loh >= 0.1,                                                   "Partial loss",
  default =                                                                       "Disomy 3")]
cn[, q8_call := fcase(q8_frac_gain >= 0.8, "Whole-arm gain", q8_frac_gain >= 0.1, "Partial gain", default = "No gain")]
cn[, chr3_loss := chr3_call %in% c("Monosomy 3 (LOH)", "Loss (LOH not assessed)", "Relative loss, no LOH")]
cn[, chr3_any  := chr3_call != "Disomy 3"]
cn[, q8_whole  := q8_call == "Whole-arm gain"]
cn[, q8_any    := q8_call != "No gain"]
cat("\n== chr3 ==\n"); print(cn[, .N, by = .(chr3_call, mode)][order(chr3_call)])
cat("\n== 8q ==\n");   print(cn[, .N, by = q8_call])

# ---- 3. Driver mutations -----------------------------------------------------------
GENES <- c("GNAQ", "GNA11", "PLCB4", "BAP1", "SF3B1", "EIF1AX")
HOTSPOT_ONLY <- c("GNAQ", "GNA11", "PLCB4", "CYSLTR2", "SF3B1")
m <- fread(file.path(DATA_DIR, "candidate_genes_mutations.tsv"))[patient %in% cn$patient]
m[, hotspot := hotspot == "yes" & !is.na(hotspot)]
m[, codon := suppressWarnings(as.integer(sub("^p\\.[A-Z*]?(\\d+).*$", "\\1", change)))]
m[, intron_offset := suppressWarnings(as.integer(sub("^c\\.-?\\d+[+-](\\d+).*$", "\\1", change)))]
m[, truncating := grepl("Frame_Shift|Nonsense|Nonstop|Splice_Site|Translation_Start", class)]
m[, keep := fcase(
  gene %in% HOTSPOT_ONLY, hotspot,                                                    # known UM hotspots, any VAF
  gene == "BAP1",   VAF >= MIN_VAF & class != "Silent" &
                    (class != "Targeted_Region" | intron_offset <= 10),               # incl. splice region (+/-10 bp)
  gene == "EIF1AX", VAF >= MIN_VAF & (codon <= 15 | truncating),                      # N-terminal tail or truncating
  default = FALSE)]
mut <- m[keep == TRUE & gene %in% GENES]
mut[, type := fcase(truncating, "Truncating", grepl("In_Frame", class), "In-frame indel",
                    class == "Targeted_Region", "Splice region", default = "Missense")]
# In a contaminated sample, a hotspot call below MIN_VAF could come from the contaminating DNA:
# shown on the oncoplot as "Unconfirmed" but not counted as a driver until checked in IGV.
mut[, unconfirmed := patient %in% WES_FLAG_CONTAM & VAF < MIN_VAF]
mut[unconfirmed == TRUE, type := "Unconfirmed (low VAF)"]
mut[, rank := match(type, c("Truncating", "In-frame indel", "Splice region", "Missense",
                            "Unconfirmed (low VAF)"))]
mut_show <- mut[order(rank), .SD[1], by = .(patient, gene)]   # what the oncoplot shows
mut1 <- mut[unconfirmed == FALSE][order(rank), .SD[1], by = .(patient, gene)]   # what is counted
fwrite(mut[, .(patient, gene, change, class, VAF, hotspot, type, unconfirmed, mode = cn$mode[match(patient, cn$patient)])][order(gene, patient)],
       file.path(OUT_DIR, "wes_driver_mutations.tsv"), sep = "\t")
for (g in GENES) cn[, (tolower(g)) := patient %in% mut1[gene == g, patient]]
cn[, gprot := gnaq | gna11 | plcb4]
cat("\n== tumours mutated, per gene (n =", nrow(cn), ") ==\n"); print(mut1[, .N, by = gene][order(-N)])
cat("No G-protein-pathway driver found:", paste(cn[gprot == FALSE, patient], collapse = ", "), "\n")

# things worth a second look (IGV / database), written out rather than silently kept or dropped
chk <- rbind(
  mut[gene %in% c("GNAQ", "GNA11", "PLCB4", "SF3B1") & VAF < 0.15, .(patient, gene, change, VAF, why = "hotspot at low VAF")],
  mut[gene == "BAP1" & type %in% c("Missense", "Splice region"), .(patient, gene, change, VAF, why = "BAP1 missense/splice-region: check ClinVar/gnomAD")],
  mut[patient %in% cn[mode == "Tumour only", patient] & VAF >= 0.85, .(patient, gene, change, VAF, why = "tumour-only, VAF ~1: rule out germline")],
  mut[unconfirmed == TRUE, .(patient, gene, change, VAF, why = "low-VAF hotspot in a contaminated sample: not counted until IGV-checked")],
  cn[, .(n_gene = (bap1) + (sf3b1) + (eif1ax), patient)][n_gene > 1,
     .(patient, gene = "BAP1/SF3B1/EIF1AX", change = "", VAF = NA_real_, why = "more than one of BAP1/SF3B1/EIF1AX (usually exclusive)")])
chk <- unique(chk, by = c("patient", "gene", "change"))
fwrite(chk, file.path(OUT_DIR, "wes_variants_to_check.tsv"), sep = "\t")
cat("\nVariants to double-check:\n"); print(chk)

# ---- 4. Clinical data -----------------------------------------------------------------
ms <- suppressMessages(as.data.table(read_excel(MASTER, col_types = "text", n_max = 5000)))
row <- match(key(cn$patient), key(ms$ResearchPin))
row[is.na(row)] <- match(key(cn$patient), key(ms$HistoNumber))[is.na(row)]
cat("\nTumours with no master-sheet row:", paste(cn$patient[is.na(row)], collapse = ", "), "\n")
fu_col <- names(ms)[tolower(gsub("[ _]", "", names(ms))) == "lastfollowup"][1]
cl <- ms[row, .(location = `melanoma location`, fish3 = `Chr3 FISH`, fish8 = `Chr8 FISH`, bap1_ihc = `BAP1 IHC`,
                prame_ihc = `PRAME_whole_section IHC`, outcome = Outcome, met_site = Metastasis_site,
                op_date = as_date(Date_of_Operation), death_date = as_date(Date_of_death),
                met_date = as_date(Metastasis_date), last_fu = as_date(get(fu_col)),
                celltype = CellType, pT = TNM, age = as.numeric(Age), sex = Sex)]
dat <- cbind(cn, cl)
dat[, fish3_loss    := fifelse(fish3 == "Monosomy 3", TRUE, fifelse(fish3 == "Disomy 3", FALSE, NA))]
dat[, fish8_gain    := fifelse(fish8 == "gain", TRUE, fifelse(fish8 == "Disomy 8", FALSE, NA))]
dat[, bap1_ihc_lost := fifelse(is.na(bap1_ihc) | bap1_ihc == "unknown", NA, grepl("not expressed", bap1_ihc))]
dat[, prame_pos     := fifelse(is.na(prame_ihc), NA, prame_ihc == "positive")]
dat[, metastasis    := (!is.na(met_site) & !met_site %in% c("N/A", "unknown")) | outcome %in% c("DOD", "AWD")]
dat[is.na(outcome), metastasis := NA]
dat[, years_since_op := as.numeric(TODAY - op_date) / 365.25]
dat[, epithelioid := fifelse(is.na(celltype) | celltype == "NECROTIC", NA, celltype %in% c("EPITHELIOID", "MIXED"))]
dat[, pT34        := fifelse(is.na(pT), NA, pT %in% c("pT3", "pT4"))]
dat[, ciliary     := fifelse(is.na(location), NA, grepl("CILI", location))]
dat[, male        := fifelse(is.na(sex), NA, sex == "M")]
age_cut <- if (is.na(AGE_CUT)) median(dat$age, na.rm = TRUE) else AGE_CUT
dat[, old := fifelse(is.na(age), NA, age >= age_cut)]
dat[, met_months := fifelse(metastasis %in% TRUE, as.numeric(met_date - op_date) / 30.44, NA_real_)]
dat[, met_group  := fcase(metastasis %in% TRUE, TRUE,
                          metastasis %in% FALSE & years_since_op >= FOLLOWUP_YEARS, FALSE, default = NA)]
dat[, early_met  := fifelse(is.na(met_months), NA, met_months < EARLY_MONTHS)]
fwrite(dat, file.path(OUT_DIR, "wes_clinical_joined.tsv"), sep = "\t")   # identifiable-adjacent: keep local
cat(sprintf("Tumours: %d (%d paired, %d tumour-only); with outcome: %d; FISH chr3: %d; BAP1 IHC: %d; age cut-off %g\n",
            nrow(dat), sum(dat$mode == "Paired"), sum(dat$mode == "Tumour only"), sum(!is.na(dat$outcome)),
            sum(!is.na(dat$fish3_loss)), sum(!is.na(dat$bap1_ihc_lost)), age_cut))

# ---- 5. Figure 1: oncoplot ------------------------------------------------------------------
lvl3 <- c("Monosomy 3 (LOH)", "Loss (LOH not assessed)", "Relative loss, no LOH", "Partial loss", "Disomy 3")
lvl8 <- c("Whole-arm gain", "Partial gain", "No gain")
dat[, chr3o := factor(chr3_call, lvl3)]; dat[, q8o := factor(q8_call, lvl8)]
setorder(dat, chr3o, -bap1, q8o, -sf3b1, -eif1ax)
ORDER <- dat$patient
MUT_COLS <- c(Missense = "#35978F", `In-frame indel` = "#80CDC1", `Splice region` = "#C7EAE5",
              Truncating = "#01665E", `Unconfirmed (low VAF)` = "#BDBDBD", None = NONE)
CN_COLS  <- c("Monosomy 3 (LOH)" = "#B2182B", "Loss (LOH not assessed)" = "#E7298A", "Relative loss, no LOH" = "#9970AB",
              "Partial loss" = "#FDAE61", "Disomy 3" = NONE,
              "Whole-arm gain" = "#2166AC", "Partial gain" = "#92C5DE", "No gain" = NONE)
NA_GREY <- "#FFFFFF"
names_age <- c(sprintf(">= %g", age_cut), sprintf("< %g", age_cut))
names_met <- c(sprintf("< %d months", EARLY_MONTHS), sprintf(">= %d months", EARLY_MONTHS),
               sprintf("None (>= %d y)", FOLLOWUP_YEARS), sprintf("Follow-up < %d y", FOLLOWUP_YEARS))
dat[, stage   := fifelse(pT34 %in% TRUE, "pT3-4", fifelse(pT34 %in% FALSE, "pT1-2", NA_character_))]
dat[, age_grp := fifelse(is.na(age), NA_character_, fifelse(old, names_age[1], names_age[2]))]
dat[, met_grp := fcase(early_met %in% TRUE, names_met[1], metastasis %in% TRUE, names_met[2],
                       met_group %in% FALSE, names_met[3], metastasis %in% FALSE, names_met[4], default = NA_character_)]

grid <- CJ(patient = ORDER, gene = GENES)
grid <- merge(grid, mut_show[, .(patient, gene, type)], all.x = TRUE)
grid[is.na(type), type := "None"]
pct <- sapply(GENES, function(g) round(100 * sum(dat[[tolower(g)]]) / nrow(dat)))
grid[, patient := factor(patient, ORDER)]; grid[, gene := factor(gene, rev(GENES))]
xlab <- setNames(ifelse(dat$mode == "Tumour only", paste0(dat$patient, "*"), dat$patient), dat$patient)

track <- function(label, state, values, title, labels = waiver(), nrow = 3) {
  d <- data.table(patient = factor(dat$patient, ORDER), track = label, state = state)
  ggplot(d, aes(patient, track, fill = state)) +
    geom_tile(colour = "grey85", linewidth = 0.3) +
    scale_fill_manual(title, values = values, breaks = names(values), labels = labels, drop = FALSE, na.value = NA_GREY) +
    guides(fill = guide_legend(nrow = nrow, byrow = FALSE, title.position = "top")) +
    labs(x = NULL, y = NULL) + theme_poster() + theme(axis.text.x = element_blank(), panel.grid = element_blank())
}
p_mut <- ggplot(grid, aes(patient, gene, fill = type)) +
  geom_tile(colour = "grey85", linewidth = 0.3) +
  scale_fill_manual("Mutation", values = MUT_COLS, breaks = intersect(names(MUT_COLS), c(unique(grid$type), "None"))) +
  guides(fill = guide_legend(nrow = 3, byrow = FALSE, title.position = "top")) +
  scale_y_discrete(labels = setNames(sprintf("%s  (%d%%)", GENES, pct), GENES)) +
  labs(x = NULL, y = NULL) + theme_poster() +
  theme(axis.text.x = element_blank(), axis.text.y = element_text(face = "italic"), panel.grid = element_blank())
# 1p and 6p share one small legend, so they get their own two-row plot
arm <- rbind(data.table(patient = factor(dat$patient, ORDER), track = "1p loss", state = fifelse(dat$p1_loss, "Loss / gain", "None")),
             data.table(patient = factor(dat$patient, ORDER), track = "6p gain", state = fifelse(dat$p6_gain, "Loss / gain", "None")))
arm[, track := factor(track, c("6p gain", "1p loss"))]
p_arm <- ggplot(arm, aes(patient, track, fill = state)) + geom_tile(colour = "grey85", linewidth = 0.3) +
  scale_fill_manual("1p / 6p", values = c(`Loss / gain` = "#762A83", None = NONE), labels = c("Altered", "None")) +
  guides(fill = guide_legend(nrow = 3, title.position = "top")) +
  labs(x = NULL, y = NULL) + theme_poster() + theme(axis.text.x = element_blank(), panel.grid = element_blank())
rows <- list(
  p_mut,
  track("Chromosome 3", dat$chr3_call, CN_COLS[1:5], "Chromosome 3"),
  track("8q", dat$q8_call, CN_COLS[6:8], "8q", labels = c("Whole arm", "Partial", "No gain (disomy)")),
  p_arm,
  track("Genome doubling", fifelse(is.na(dat$wgd), "No blood: n/a", fifelse(dat$wgd, "Doubled", "Not doubled")),
        c(Doubled = "#525252", `Not doubled` = NONE, `No blood: n/a` = "white"), "Genome doubling"),
  track("Sequencing", dat$mode, c(Paired = "#D2B48C", `Tumour only` = "#8C5A2B"), "Sequencing"),
  track("Sample QC", fifelse(dat$patient %in% WES_FLAG_CONTAM, "Contamination 2-6%",
                     fifelse(dat$patient %in% WES_FLAG_LOWDEPTH, "Low depth (<30x)", "Pass")),
        c(Pass = NONE, `Contamination 2-6%` = "#E6AB02", `Low depth (<30x)` = "#A6761D"), "Sample QC"),
  track("Tumour stage", dat$stage, c(`pT3-4` = "#8C510A", `pT1-2` = "#DFC27D"), "Tumour stage"),
  if (SHOW_AGE) track("Age", dat$age_grp, setNames(c("#6A51A3", "#DADAEB"), names_age), "Age"),
  track("Metastasis", dat$met_grp, setNames(c("#222222", "#8C8C8C", "#D9D9D9", "white"), names_met), "Metastasis"))
rows <- Filter(Negate(is.null), rows)
last <- length(rows)
if (SHOW_IDS) rows[[last]] <- rows[[last]] + scale_x_discrete(labels = xlab) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = BASE - 4))
hts <- c(6, 1, 1, 2, rep(1, last - 4))
fig1 <- wrap_plots(rows, ncol = 1, heights = hts) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "left", legend.box.just = "top",
        plot.margin = margin(1, 2, 1, 2), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.3, "cm"),
        legend.text = element_text(size = BASE - 3), legend.title = element_text(size = BASE - 2, face = "bold"),
        legend.key.size = unit(0.45, "cm"), legend.spacing.x = unit(0.2, "cm"))
save_fig(fig1, "fig1_wes_oncoplot", 54, if (SHOW_IDS) 23 else 21)
cat("Figure 1 footnote: blank (white) clinical cells = not in the master sheet; genome doubling needs a matched blood\n")

# ---- 6. Figure 3: arm frequencies -----------------------------------------------------------
freq <- rbind(
  data.table(event = "Chromosome 3", state = dat$chr3_call),
  data.table(event = "8q",           state = dat$q8_call),
  data.table(event = "1p loss",      state = ifelse(dat$p1_loss, "1p loss", "Absent")),
  data.table(event = "6p gain",      state = ifelse(dat$p6_gain, "6p gain", "Absent")))
freq <- freq[!state %in% c("Disomy 3", "No gain", "Absent"), .N, by = .(event, state)][, pct := 100 * N / nrow(dat)]
wgd_n <- dat[mode == "Paired", .(N = sum(wgd), n = .N)]
freq <- rbind(freq, data.table(event = sprintf("Genome doubling\n(paired, n = %d)", wgd_n$n), state = "Genome doubling",
                               N = wgd_n$N, pct = 100 * wgd_n$N / wgd_n$n))
STACK <- c("Partial loss", "Relative loss, no LOH", "Loss (LOH not assessed)", "Monosomy 3 (LOH)",
           "Partial gain", "Whole-arm gain", "1p loss", "6p gain", "Genome doubling")
freq[, state := factor(state, STACK)]
freq[, event := factor(event, rev(c("Chromosome 3", "8q", "1p loss", "6p gain", unique(grep("Genome", event, value = TRUE)))))]
fwrite(freq, file.path(OUT_DIR, "wes_arm_frequencies.tsv"), sep = "\t")
p_freq <- ggplot(freq, aes(pct, event, fill = state)) +
  geom_col(width = 0.7, colour = "white") +
  scale_fill_manual(NULL, values = c(CN_COLS, `1p loss` = "#35978F", `6p gain` = "#E6AB02", `Genome doubling` = "#8C510A"),
                    breaks = rev(intersect(STACK[1:6], as.character(freq$state)))) +
  scale_x_continuous("% of tumours", limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(y = NULL, caption = sprintf("n = %d tumours (%d paired, %d tumour-only)", nrow(dat),
                                   sum(dat$mode == "Paired"), sum(dat$mode == "Tumour only"))) +
  theme_poster() + theme(panel.grid.major.y = element_blank(), legend.position = "right", plot.margin = margin(5, 15, 5, 5))
save_fig(p_freq, "fig3_wes_arm_frequencies", 20, 14)

# ---- 7. Figure 2: copy-number heatmap (needs cn/) -------------------------------------------------
CHR_LEN <- c(248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636,
             138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189, 90338345,
             83257441, 80373285, 58617616, 64444167, 46709983, 50818468)
chr_start <- c(0, cumsum(as.numeric(CHR_LEN)))[1:22]
if (has_cn) {
  segs <- rbindlist(lapply(seq_len(nrow(dat)), function(i) {
    s <- dat$sample[i]; ff <- file.path(CN_DIR, paste0(s, ".cncf.tsv")); fc <- file.path(CN_DIR, paste0(s, ".call.cns"))
    if (dat$source[i] == "facets" && file.exists(ff)) {
      d <- fread(ff)[chrom %in% 1:22, .(chrom, start, end, lr = cnlr.median)]
    } else if (file.exists(fc)) {
      d <- fread(fc)[chromosome %in% paste0("chr", 1:22), .(chrom = as.integer(sub("chr", "", chromosome)), start, end, lr = log2)]
    } else return(NULL)
    d[, lr := lr - wmedian(lr, end - start)][, patient := dat$patient[i]]
  }))
  segs[, `:=`(gstart = start + chr_start[chrom], gend = end + chr_start[chrom], lr = pmax(pmin(lr, 1), -1))]
  segs[, patient := factor(patient, rev(ORDER))]
  p_heat <- ggplot(segs) +
    geom_rect(aes(xmin = gstart, xmax = gend, ymin = as.numeric(patient) - 0.5, ymax = as.numeric(patient) + 0.5, fill = lr)) +
    geom_vline(xintercept = chr_start[-1], colour = "grey60", linewidth = 0.2) +
    scale_fill_gradient2("Copy number\n(log-ratio vs\ntumour average)", low = "#2166AC", mid = "white", high = "#B2182B",
                         limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("loss", "0", "gain")) +
    scale_x_continuous(breaks = chr_start + CHR_LEN / 2, labels = c(1:19, "", 21, ""), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(levels(segs$patient)), labels = xlab[levels(segs$patient)], expand = c(0, 0)) +
    labs(x = "Chromosome", y = NULL, caption = "* = tumour-only (CNVkit); others FACETS") + theme_poster() +
    theme(panel.grid = element_blank(), axis.text.y = element_text(size = BASE - 6))
  save_fig(p_heat, "fig2_wes_cn_heatmap", 38, 18)
} else message("cn/ folder not found: heatmap skipped")

# ---- 8. Figure 4: TMB, matched pairs only (needs cn/tmb_vaf10.tsv) ------------------------------
tf <- file.path(CN_DIR, "tmb_vaf10.tsv")
if (file.exists(tf)) {
  tmb <- fread(tf)[!patient %in% EXCLUDE, .(patient, TMB = TMB_nonsyn, n = n_nonsyn, Mb = callable_CDS_Mb)]
  tmb_all <- fread(file.path(DATA_DIR, "tmb.tsv"))[, .(patient, TMB_allVAF = TMB_nonsyn, frac_VAF_lt_0.10)]
  tmb <- merge(tmb, tmb_all, by = "patient", all.x = TRUE)
  tmb[, hyper := TMB >= 10]
  fwrite(tmb[order(-TMB)], file.path(OUT_DIR, "wes_tmb.tsv"), sep = "\t")
  med <- median(tmb[hyper == FALSE, TMB])
  setorder(tmb, TMB); tmb[, patient := factor(patient, patient)]
  dat <- merge(dat, tmb[, .(patient = as.character(patient), TMB)], by = "patient", all.x = TRUE, sort = FALSE)
  p_tmb <- ggplot(tmb, aes(patient, pmax(TMB, 0.02), colour = hyper)) +
    geom_hline(yintercept = med, linetype = "dashed", colour = "grey50") +
    geom_point(size = 3) +
    geom_text(data = tmb[hyper == TRUE], aes(label = patient), hjust = 1.25, family = FONT, size = 4, show.legend = FALSE) +
    annotate("text", x = 2, y = med * 1.25, label = paste0("median ", round(med, 2), " /Mb"),
             hjust = 0, family = FONT, colour = "grey30", size = 4) +
    scale_colour_manual(NULL, values = c(`FALSE` = "#2166AC", `TRUE` = "#B2182B"), labels = c("Tumours", "Hypermutated")) +
    scale_y_log10("Mutations per Mb\n(protein-altering, VAF >= 0.10)", breaks = c(0.03, 0.1, 0.3, 1, 3, 10, 30), limits = c(0.02, 40)) +
    labs(x = "Tumours (sorted by TMB)") + theme_poster() +
    theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(), legend.position = "bottom")
  save_fig(p_tmb, "fig4_wes_tmb", 18, 12)
} else { message("cn/tmb_vaf10.tsv not found: TMB figure skipped"); dat[, TMB := NA_real_] }
setorder(dat, chr3o, -bap1, q8o, -sf3b1, -eif1ax)

# ---- 9. Stats helpers ----------------------------------------------------------------------------
yn <- function(x, lab) factor(ifelse(x, lab[1], lab[2]), levels = lab)
kappa2 <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]; n <- length(a)
  po <- mean(a == b); pe <- mean(a) * mean(b) + mean(!a) * mean(!b)
  k <- (po - pe) / (1 - pe); se <- sqrt(po * (1 - po) / (n * (1 - pe)^2))
  data.table(n = n, agree = sum(a == b), pct_agree = round(100 * po, 1),
             kappa = round(k, 2), ci_low = round(k - 1.96 * se, 2), ci_high = round(min(1, k + 1.96 * se), 2))
}
fisher2 <- function(x, y, xlab, ylab) {
  ok <- !is.na(x) & !is.na(y); tab <- table(yn(x[ok], xlab), yn(y[ok], ylab)); ft <- fisher.test(tab)
  list(table = tab, n = sum(ok), p = signif(ft$p.value, 2), or = round(unname(ft$estimate), 2))
}
results <- list()
report <- function(name, f) {
  cat("\n-----", name, "-----  n =", f$n, "  Fisher p =", f$p, "  OR =", f$or, "\n"); print(f$table)
  results[[name]] <<- data.table(test = name, n = f$n, odds_ratio = f$or, p_fisher = f$p)
}

# ---- A. WES vs FISH -------------------------------------------------------------------------------
cat("\n================ A. WES vs FISH ================\n")
fishA <- rbind(
  cbind(comparison = "chr3: WES loss (whole chr) vs FISH monosomy 3", kappa2(dat$chr3_loss, dat$fish3_loss)),
  cbind(comparison = "chr3: WES any loss (incl. partial) vs FISH",    kappa2(dat$chr3_any,  dat$fish3_loss)),
  cbind(comparison = "chr8: WES whole-arm 8q gain vs FISH gain",      kappa2(dat$q8_whole,  dat$fish8_gain)),
  cbind(comparison = "chr8: WES any 8q gain (incl. partial) vs FISH", kappa2(dat$q8_any,    dat$fish8_gain)),
  cbind(comparison = "chr3, paired only: WES loss vs FISH",           kappa2(dat[mode == "Paired", chr3_loss], dat[mode == "Paired", fish3_loss])),
  cbind(comparison = "chr3, tumour-only: WES loss vs FISH",           kappa2(dat[mode != "Paired", chr3_loss], dat[mode != "Paired", fish3_loss])),
  cbind(comparison = "BAP1 IHC loss vs WES chr3 loss",                kappa2(dat$bap1_ihc_lost, dat$chr3_loss)),
  cbind(comparison = "BAP1 IHC loss vs FISH monosomy 3",              kappa2(dat$bap1_ihc_lost, dat$fish3_loss)))
print(fishA); fwrite(fishA, file.path(OUT_DIR, "A_fish_agreement.tsv"), sep = "\t")
disc <- dat[(!is.na(fish3_loss) & chr3_loss != fish3_loss) | (!is.na(fish8_gain) & q8_any != fish8_gain),
            .(patient, mode, purity = round(purity, 2), chr3_call, chr3_frac = chr3_frac_loss_or_loh, fish3,
              q8_call, q8_frac = q8_frac_gain, fish8, bap1_ihc, wes_bap1 = bap1)]
disc[, ihc_sides_with := fifelse(is.na(bap1_ihc) | is.na(fish3) | (chr3_call != "Disomy 3") == (fish3 == "Monosomy 3"), "",
                         fifelse(grepl("not expressed", bap1_ihc) == (chr3_call != "Disomy 3"), "WES", "FISH"))]
cat("\nDiscordant with FISH:\n"); print(disc)
fwrite(disc, file.path(OUT_DIR, "A_fish_discordant.tsv"), sep = "\t")

# ---- B-E. Fisher tests ---------------------------------------------------------------------------
cat("\n================ B. BAP1 ================\n")
report("BAP1 IHC loss vs WES BAP1 mutation", fisher2(dat$bap1_ihc_lost, dat$bap1, c("IHC lost", "IHC retained"), c("BAP1 mutated", "BAP1 wild-type")))
report("BAP1 IHC loss vs WES chr3 loss",     fisher2(dat$bap1_ihc_lost, dat$chr3_loss, c("IHC lost", "IHC retained"), c("chr3 loss", "no chr3 loss")))
report("WES BAP1 mutation vs WES chr3 loss", fisher2(dat$bap1, dat$chr3_loss, c("BAP1 mutated", "BAP1 wild-type"), c("chr3 loss", "no chr3 loss")))
cat("\nBAP1 IHC lost but no BAP1 mutation found (expected: deletions/large rearrangements exome misses):\n")
print(dat[bap1_ihc_lost %in% TRUE & !bap1, .(patient, mode, chr3_call, bap1_ihc)])
cat("BAP1 mutated but IHC retained:\n")
print(dat[bap1_ihc_lost %in% FALSE & bap1, .(patient, mode, chr3_call, bap1_ihc,
          change = sapply(patient, function(p) paste(mut[patient == p & gene == "BAP1", change], collapse = ";")))])
cat("\n================ C. PRAME (exploratory) ================\n")
report("PRAME IHC vs WES 8q gain (any)", fisher2(dat$prame_pos, dat$q8_any, c("PRAME +", "PRAME -"), c("8q gain", "no 8q gain")))
cat("\n================ D. Histology ================\n")
report("Epithelioid/mixed vs WES chr3 loss", fisher2(dat$epithelioid, dat$chr3_loss, c("Epithelioid/mixed", "Spindle"), c("chr3 loss", "no chr3 loss")))
report("pT3-4 vs WES chr3 loss",             fisher2(dat$pT34, dat$chr3_loss, c("pT3-4", "pT1-2"), c("chr3 loss", "no chr3 loss")))
cat("\n================ E. Metastasis (follow-up >=", FOLLOWUP_YEARS, "y or metastasised) ================\n")
report("Metastasis vs WES chr3 loss",   fisher2(dat$met_group, dat$chr3_loss, c("Metastasis", "No metastasis"), c("chr3 loss", "no chr3 loss")))
report("Metastasis vs WES BAP1 mutation", fisher2(dat$met_group, dat$bap1, c("Metastasis", "No metastasis"), c("BAP1 mutated", "BAP1 wild-type")))
report("Metastasis vs WES 8q gain",     fisher2(dat$met_group, dat$q8_any, c("Metastasis", "No metastasis"), c("8q gain", "no 8q gain")))
report("Metastasis vs FISH monosomy 3", fisher2(dat$met_group, dat$fish3_loss, c("Metastasis", "No metastasis"), c("FISH M3", "FISH D3")))
res <- rbindlist(results); fwrite(res, file.path(OUT_DIR, "BCDE_fisher_tests.tsv"), sep = "\t")

# ---- F. Kaplan-Meier -----------------------------------------------------------------------------
dat[, dead := fifelse(is.na(outcome), NA, outcome %in% c("DOD", "DOC"))]
dat[, os_end  := fifelse(dead, death_date, last_fu)]
dat[, mfs_end := fifelse(metastasis, met_date, fifelse(dead, death_date, last_fu))]
dat[, os_months  := as.numeric(os_end  - op_date) / 30.44]
dat[, mfs_months := as.numeric(mfs_end - op_date) / 30.44]
cat("\n================ F. Survival ================\n")
cat("Left out of OS:",  paste(dat[is.na(os_months),  patient], collapse = ", "), "\n")
cat("Left out of MFS:", paste(dat[is.na(mfs_months), patient], collapse = ", "), "\n")
bad <- dat[os_months < 0 | mfs_months < 0 | mfs_months > os_months + 0.5, .(patient, op_date, met_date, death_date, last_fu)]
if (nrow(bad)) { cat("Check these dates:\n"); print(bad) }
km_plot <- function(time, event, title, grpvar = "chr3_loss", labs = c("No chr3 loss", "Chr3 loss")) {
  d <- dat[!is.na(get(time)) & !is.na(get(event)) & !is.na(get(grpvar))]
  if (nrow(d) < 5 || sum(d[[event]]) < 2) { cat(title, ": too few patients/events, skipped\n"); return(NULL) }
  d[, grp := factor(ifelse(get(grpvar), labs[2], labs[1]), labs)]
  f  <- survfit(Surv(d[[time]], d[[event]]) ~ grp, data = d)
  lr <- survdiff(Surv(d[[time]], d[[event]]) ~ grp, data = d)
  p  <- signif(1 - pchisq(lr$chisq, length(lr$n) - 1), 2)
  cat("\n", title, "by", grpvar, ": n =", nrow(d), ", events =", sum(d[[event]]), ", log-rank p =", p, "\n"); print(f)
  s <- summary(f, censored = TRUE)
  st <- data.table(time = s$time, surv = s$surv, grp = sub("grp=", "", s$strata), n.censor = s$n.censor)
  st <- rbind(data.table(time = 0, surv = 1, grp = labs, n.censor = 0), st)
  ggplot(st, aes(time, surv, colour = grp)) + geom_step(linewidth = 1) +
    geom_point(data = st[n.censor > 0], shape = 3, size = 3) +
    annotate("text", x = Inf, y = 1, hjust = 1.05, vjust = 1, family = FONT, colour = TXT,
             label = paste0("log-rank p = ", p, "\nn = ", nrow(d), ", events = ", sum(d[[event]]))) +
    scale_colour_manual(NULL, values = setNames(c("#2166AC", "#B2182B"), labs)) +
    scale_y_continuous(title, limits = c(0, 1), labels = function(x) paste0(100 * x, "%")) +
    labs(x = "Months from surgery") + theme_poster() + theme(legend.position = "bottom")
}
for (x in list(list("os_months", "dead", "Overall survival", "fig6_wes_km_os"),
               list("mfs_months", "metastasis", "Metastasis-free survival", "fig7_wes_km_mfs"))) {
  p <- km_plot(x[[1]], x[[2]], x[[3]]); if (!is.null(p)) save_fig(p, x[[4]], 16, 12)
}

# ---- G. Driver genes vs clinical groups (BH-corrected, exploratory) -------------------------------
cat("\n================ G. Driver genes vs clinical groups ================\n")
GCOLS <- setNames(tolower(GENES), GENES)
GROUPS <- list(
  list("old", sprintf("Age >= %g", age_cut), sprintf("Age < %g", age_cut)), list("male", "Male", "Female"),
  list("epithelioid", "Epithelioid/mixed", "Spindle"), list("pT34", "pT3-4", "pT1-2"),
  list("ciliary", "Ciliary body involved", "Choroid only"), list("chr3_loss", "Chr3 loss", "No chr3 loss"),
  list("q8_any", "8q gain", "No 8q gain"), list("met_group", "Metastasis", sprintf("No metastasis (>= %d y)", FOLLOWUP_YEARS)),
  list("early_met", sprintf("Met < %d mo", EARLY_MONTHS), sprintf("Met >= %d mo", EARLY_MONTHS)))
gt <- rbindlist(lapply(GROUPS, function(g) rbindlist(lapply(names(GCOLS), function(gene) {
  x <- dat[[g[[1]]]]; y <- dat[[GCOLS[[gene]]]]; ok <- !is.na(x) & !is.na(y); tfac <- function(v) factor(v, c(FALSE, TRUE))
  p <- if (length(unique(x[ok])) == 2 && sum(y[ok]) > 0) fisher.test(table(tfac(x[ok]), tfac(y[ok])))$p.value else NA
  data.table(grouping = g[[1]], gene = gene, group_true = g[[2]], mut_true = sum(y[ok & x]), n_true = sum(ok & x),
             group_false = g[[3]], mut_false = sum(y[ok & !x]), n_false = sum(ok & !x), p = p)
}))))
gt[, q := p.adjust(p, "BH")][, `:=`(p = signif(p, 2), q = signif(q, 2))]
print(gt[order(p)][1:15, .(gene, comparison = paste(group_true, "vs", group_false),
                          mutated = sprintf("%d/%d vs %d/%d", mut_true, n_true, mut_false, n_false), p, q)])
fwrite(gt, file.path(OUT_DIR, "G_genes_vs_groups.tsv"), sep = "\t")
co <- rbindlist(lapply(combn(names(GCOLS), 2, simplify = FALSE), function(pr) {
  a <- dat[[GCOLS[[pr[1]]]]]; b <- dat[[GCOLS[[pr[2]]]]]
  data.table(pair = paste(pr, collapse = " + "), both = sum(a & b), only_first = sum(a & !b), only_second = sum(!a & b),
             neither = sum(!a & !b), p = signif(fisher.test(table(factor(a, c(FALSE, TRUE)), factor(b, c(FALSE, TRUE))))$p.value, 2))
}))
cat("\nGene co-occurrence:\n"); print(co); fwrite(co, file.path(OUT_DIR, "G_gene_cooccurrence.tsv"), sep = "\t")
mt <- dat[metastasis %in% TRUE][order(met_months), .(patient, mode, met_months = round(met_months),
          site = met_site, chr3_call, q8_call,
          genes = apply(.SD, 1, function(r) paste(GENES[as.logical(r)], collapse = ", "))), .SDcols = tolower(GENES)]
cat("\nMetastatic patients:\n"); print(mt); fwrite(mt, file.path(OUT_DIR, "G_metastatic_patients.tsv"), sep = "\t")

# ---- Figure 8: BAP1 / SF3B1 / EIF1AX against chr3 loss and metastasis (fixed in advance, not picked by p) ----
KEY <- list(c("BAP1", "chr3_loss", "Chromosome 3"), c("SF3B1", "chr3_loss", "Chromosome 3"), c("EIF1AX", "chr3_loss", "Chromosome 3"),
            c("BAP1", "met_group", "Metastasis"), c("SF3B1", "met_group", "Metastasis"), c("EIF1AX", "met_group", "Metastasis"))
ka <- rbindlist(lapply(KEY, function(k) {
  r <- gt[gene == k[1] & grouping == k[2]]
  qtxt <- if (is.na(r$q)) "q n/a" else if (r$q < 0.001) "q < 0.001" else sprintf("q = %.2g", r$q)
  data.table(panel = k[3], gene_lab = paste0(k[1], "\n", qtxt), risk = c("high", "low"),
             group = c(r$group_true, r$group_false), mut = c(r$mut_true, r$mut_false), n = c(r$n_true, r$n_false))
}))
ka[, pct := 100 * mut / n][, panel := factor(panel, unique(panel))][, gene_lab := factor(gene_lab, rev(unique(gene_lab)))]
p8 <- ggplot(ka, aes(pct, gene_lab, fill = risk)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%s  %d/%d", group, mut, n)), position = position_dodge(0.75), hjust = -0.05,
            family = FONT, size = 3.8, colour = TXT) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous("% of tumours mutated", limits = c(0, 130), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_fill_manual(values = c(high = "#B2182B", low = "#2166AC"), guide = "none") + labs(y = NULL) + theme_poster() +
  theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 0, colour = TXT))
save_fig(p8, "fig8_wes_key_assoc", 20, 12)

# TMB vs groups (pairs only; hypermutators out)
if (any(!is.na(dat$TMB))) {
  tm <- dat[!is.na(TMB) & TMB < 10]
  ct <- cor.test(tm$age, tm$TMB, method = "spearman", exact = FALSE)
  cat(sprintf("\nTMB vs age (pairs, hypermutators out): rho = %.2f, p = %.2g, n = %d\n", ct$estimate, ct$p.value, sum(!is.na(tm$age))))
}

# ---- Figure 5: WES vs FISH ----------------------------------------------------------------------------
mk <- function(w, f, chr) { ok <- !is.na(f) & !is.na(w)
  data.table(chr = chr, WES = ifelse(w[ok], "Altered", "Normal"), FISH = ifelse(f[ok], "Altered", "Normal"))[, .N, by = .(chr, WES, FISH)] }
k3 <- fishA[1]; k8 <- fishA[4]
fd <- rbind(mk(dat$chr3_loss, dat$fish3_loss, sprintf("Chromosome 3 loss\n%d/%d agree, \u03ba = %.2f", k3$agree, k3$n, k3$kappa)),
            mk(dat$q8_any,    dat$fish8_gain, sprintf("Chromosome 8q gain\n%d/%d agree, \u03ba = %.2f", k8$agree, k8$n, k8$kappa)))
fd <- merge(CJ(chr = unique(fd$chr), WES = c("Altered", "Normal"), FISH = c("Altered", "Normal")), fd, all.x = TRUE)
fd[is.na(N), N := 0]
p5 <- ggplot(fd, aes(FISH, WES, fill = WES == FISH)) + geom_tile(colour = "white", linewidth = 1.5) +
  geom_text(aes(label = N), family = FONT, size = 8, colour = "white", fontface = "bold") + facet_wrap(~chr) +
  scale_fill_manual(values = c(`TRUE` = "#2166AC", `FALSE` = "#B2182B"), guide = "none") +
  scale_y_discrete(limits = c("Normal", "Altered")) + labs(x = "FISH", y = "WES") + coord_fixed() + theme_poster() +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", colour = TXT))
save_fig(p5, "fig5_wes_fish_agreement", 18, 10)

cat("\nDone. Figures in", FIG_DIR, " tables in", OUT_DIR, "\n")
