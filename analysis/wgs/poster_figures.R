# =====================================================================
# Poster figures: UM whole-genome cohort
# Makes 4 figures from the pipeline outputs in poster_data.tar.gz:
#   fig1_oncoplot          drivers + copy number per tumour
#   fig2_cn_heatmap        genome-wide copy number, one row per tumour
#   fig3_arm_frequencies   how often each chromosome change occurs
#   fig4_tmb               tumour mutational burden (VAF >= 0.10)
# Each is saved as PDF (vector, best for printing) and PNG (600 dpi).
#
# How to run (RStudio): set DATA_DIR below, then Source the whole file.
# First time only, install the packages:
#   install.packages(c("data.table", "ggplot2", "patchwork"))
# =====================================================================

library(data.table)
library(ggplot2)
library(patchwork)

# ---- 1. Settings: change these ------------------------------------------------
DATA_DIR <- "path/to/poster_data"   # folder with the pipeline output tables (see analysis/README.md)
SAMPLE_LISTS <- file.path(DATA_DIR, "sample_lists.R")   # patient IDs, kept off GitHub (see sample_lists_template.R)
if (file.exists(SAMPLE_LISTS)) source(SAMPLE_LISTS) else {
  warning("sample_lists.R not found in DATA_DIR - no samples excluded")
  WGS_EXCLUDE <- WGS_NO_CLIN <- WGS_PAIRED_NO_FACETS <- WGS_TUMOUR_ONLY <- WGS_FLAGGED <- WGS_DROPPED <- WGS_MIXUP_SAMPLES <- character(0)
  WGS_PAIR_OVERRIDE <- setNames(character(0), character(0))
}
TMB_FILE <- file.path(DATA_DIR, "tmb_vaf10.tsv")    # put tmb_vaf10.tsv in the same folder
OUT_DIR  <- file.path(DATA_DIR, "figures")
EXCLUDE  <- WGS_EXCLUDE                            # from sample_lists.R
MASTER   <- file.path(DATA_DIR, "master_sheet.xlsx")  # clinical data for the bottom rows of Figure 1
NO_CLIN  <- WGS_NO_CLIN                            # sample labels unconfirmed: clinical rows left blank
FOLLOWUP_YEARS <- 5; EARLY_MONTHS <- 24               # same definitions as poster_stats.R
SHOW_IDS <- FALSE    # Figure 1: print tumour IDs along the bottom (TRUE/FALSE)
SHOW_AGE <- FALSE    # Figure 1: include the Age row (TRUE/FALSE)
dir.create(OUT_DIR, showWarnings = FALSE)

# ---- Colours: one colour family per feature, so tracks can't be confused --------------
TXT  <- "#03344F"   # text (poster navy)
NONE <- "#EBEBEB"   # "nothing there" (no mutation, disomy, no gain ...)
MUT_COLS <- c(Missense = "#35978F", Truncating = "#01665E", None = NONE)
CN_COLS  <- c("Monosomy 3 (LOH)" = "#B2182B", "Loss (LOH not assessed)" = "#E7298A",
              "Relative loss, no LOH" = "#9970AB", "Partial loss" = "#FDAE61", "Disomy 3" = NONE,
              "Whole-arm gain" = "#2166AC", "Partial gain" = "#92C5DE", "No gain" = NONE)
WGD_COLS    <- c("Genome doubled" = "#525252", "Not doubled" = NONE)
SAMPLE_COLS <- c("Tumour only" = "#8C5A2B", "Paired" = "#D2B48C")
STAGE_COLS  <- c("pT3-4" = "#8C510A", "pT1-2" = "#DFC27D")
AGE_COLS    <- c("old" = "#6A51A3", "young" = "#DADAEB")       # labels filled in once the median age is known
MET_COLS    <- c("early" = "#222222", "late" = "#8C8C8C", "none" = "#D9D9D9", "short" = "white")
FONT <- "serif"     # the poster uses a Times-style font
BASE <- 14          # base text size (pt) at the template's size

theme_poster <- function() {
  theme_minimal(base_size = BASE, base_family = FONT) +
    theme(text = element_text(colour = TXT),
          axis.text = element_text(colour = TXT),
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", colour = TXT),
          legend.title = element_text(face = "bold"))
}
save_fig <- function(p, name, w_cm, h_cm) {
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w_cm, height = h_cm, units = "cm")
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w_cm, height = h_cm, units = "cm", dpi = 600, bg = "white")
  message("saved ", name)
}
wmedian <- function(x, w) { o <- order(x); w <- as.numeric(w); x[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }   # length-weighted median
pid <- function(x) sub("\\.final$", "", sub("^T_", "", x))   # "T_99RV06.final" -> "99RV06"

# ---- 2. Copy number: one row per tumour -----------------------------------------
cn <- fread(file.path(DATA_DIR, "cn_arm_calls.tsv"))
cn[, patient := pid(sample)]
cn <- cn[!patient %in% EXCLUDE]
cn[, wgd := baseline_cn == 4]

# fraction of chr3 with LOH (minor copy number 0), from the FACETS segments
loh3 <- rbindlist(lapply(cn[source == "facets", sample], function(s) {
  seg <- fread(file.path(DATA_DIR, "facets", paste0(s, ".cncf.tsv")))[chrom == 3]
  seg[, len := end - start]
  data.table(sample = s, chr3_loh_frac = seg[!is.na(lcn.em), sum(len[lcn.em == 0]) / sum(len)])
}))
cn <- merge(cn, loh3, by = "sample", all.x = TRUE)

# chr3: classic monosomy 3 needs LOH; genome-doubled tumours can lose chr3 relative to the rest without LOH
cn[, chr3_call := fcase(
  chr3_frac_loss_or_loh >= 0.8 & source == "cnvkit",           "Loss (LOH not assessed)",
  chr3_frac_loss_or_loh >= 0.8 & chr3_loh_frac >= 0.8,         "Monosomy 3 (LOH)",
  chr3_frac_loss_or_loh >= 0.8,                                "Relative loss, no LOH",
  chr3_frac_loss_or_loh >= 0.1,                                "Partial loss",
  default =                                                    "Disomy 3")]
# 8q: whole arm / partial / none
cn[, q8_call := fcase(q8_frac_gain >= 0.8, "Whole-arm gain",
                      q8_frac_gain >= 0.1, "Partial gain",
                      default =            "No gain")]
cn[, mode := ifelse(source == "cnvkit" & !patient %in% WGS_PAIRED_NO_FACETS, "Tumour only", "Paired")]
cn[, low_purity := grepl("low_purity", review)]

cat("\n== chr3 ==\n");  print(cn[, .N, by = chr3_call][order(-N)])
cat("\n== 8q ==\n");    print(cn[, .N, by = q8_call][order(-N)])
cat("\n== genome-doubled ==\n"); print(cn[, .N, by = wgd])

# ---- 3. Driver mutations ----------------------------------------------------------
GENES <- c("GNAQ", "GNA11", "BAP1", "SF3B1", "EIF1AX")
mut <- fread(file.path(DATA_DIR, "candidate_genes_mutations.tsv"))
mut <- mut[gene %in% GENES & !patient %in% EXCLUDE]
# keep known hotspots at any VAF; anything else needs VAF >= 0.10 (below that is mostly noise)
mut <- mut[hotspot == "yes" | VAF >= 0.10]
mut[, type := fcase(
  hotspot == "yes" & gene %in% c("GNAQ", "GNA11"), "Missense",   # incl. complex indels that amount to GNA11 Q209L
  grepl("Frame_Shift|Nonsense|Splice", class),      "Truncating",
  default =                                         "Missense")]
# complex GNAQ/GNA11 events: the second half of the event is not a separate mutation
mut <- mut[!(gene %in% c("GNAQ", "GNA11") & hotspot != "yes" &
             patient %in% mut[gene %in% c("GNAQ", "GNA11") & hotspot == "yes", patient])]
# one tile per tumour per gene: truncating beats missense
mut[, rank := ifelse(type == "Truncating", 1, 2)]
mut1 <- mut[order(rank), .SD[1], by = .(patient, gene)]

cat("\n== tumours with a mutation, per gene ==\n"); print(mut1[, .N, by = gene][order(-N)])

# ---- 4. Tumour order: chr3 status, then 8q, then drivers -------------------------
lvl3 <- c("Monosomy 3 (LOH)", "Loss (LOH not assessed)", "Relative loss, no LOH", "Partial loss", "Disomy 3")
lvl8 <- c("Whole-arm gain", "Partial gain", "No gain")
cn[, chr3_call := factor(chr3_call, lvl3)]; cn[, q8_call := factor(q8_call, lvl8)]
has <- function(g) cn$patient %in% mut1[gene == g, patient]
cn[, `:=`(bap1 = has("BAP1"), sf3b1 = has("SF3B1"), eif1ax = has("EIF1AX"))]
setorder(cn, chr3_call, -bap1, q8_call, -sf3b1, -eif1ax)
ORDER <- cn$patient

# ---- 5. Figure 1: oncoplot with copy number and clinical rows --------------------------------
# Each row is its own small plot with its own legend; patchwork stacks them and puts the legends underneath.
library(readxl)
key <- function(x) sub("^(\\d+)(E|RV)0*(\\d+)$", "\\1\\2\\3", toupper(gsub("\\s", "", x)))   # "99 E0012" -> "99E12"
as_date <- function(x) {            # master sheet dates: mix of Excel serial numbers and dd-mm-yyyy text
  out <- as.Date(rep(NA_character_, length(x)))
  num <- grepl("^\\d{5}(\\.\\d+)?$", x)
  out[num]  <- as.Date(as.numeric(x[num]), origin = "1899-12-30")
  out[!num] <- as.Date(x[!num], format = "%d-%m-%Y")
  out
}
ms <- as.data.table(read_excel(MASTER, col_types = "text", n_max = 5000))
row <- match(key(cn$patient), key(ms$ResearchPin))
row[is.na(row)] <- match(key(cn$patient), key(ms$HistoNumber))[is.na(row)]
cl <- ms[row]
cl[, `:=`(patient = cn$patient, age = as.numeric(Age), op = as_date(Date_of_Operation), met = as_date(Metastasis_date))]
cl[, metastatic := (!is.na(Metastasis_site) & !Metastasis_site %in% c("N/A", "unknown")) | Outcome %in% c("DOD", "AWD")]
cl[key(patient) %in% key(NO_CLIN) | is.na(Outcome), `:=`(metastatic = NA)]
cl[key(patient) %in% key(NO_CLIN), `:=`(age = NA, TNM = NA)]
age_cut <- median(cl$age, na.rm = TRUE)
names(AGE_COLS) <- c(sprintf(">= %g", age_cut), sprintf("< %g", age_cut))
names(MET_COLS) <- c(sprintf("< %d months", EARLY_MONTHS), sprintf(">= %d months", EARLY_MONTHS),
                     sprintf("None (>= %d y)", FOLLOWUP_YEARS), sprintf("Follow-up < %d y", FOLLOWUP_YEARS))
cl[, stage := fifelse(TNM %in% c("pT3", "pT4"), "pT3-4", fifelse(TNM %in% c("pT1", "pT2"), "pT1-2", NA_character_))]
cl[, age_grp := fifelse(is.na(age), NA_character_, fifelse(age >= age_cut, names(AGE_COLS)[1], names(AGE_COLS)[2]))]
cl[, met_grp := fcase(
  metastatic %in% TRUE & as.numeric(met - op) / 30.44 < EARLY_MONTHS, names(MET_COLS)[1],
  metastatic %in% TRUE,                                                names(MET_COLS)[2],
  metastatic %in% FALSE & as.numeric(Sys.Date() - op) / 365.25 >= FOLLOWUP_YEARS, names(MET_COLS)[3],
  metastatic %in% FALSE,                                               names(MET_COLS)[4],
  default = NA_character_)]

grid <- CJ(patient = ORDER, gene = GENES)
grid <- merge(grid, mut1[, .(patient, gene, type)], all.x = TRUE)
grid[is.na(type), type := "None"]
pct <- mut1[, .(pct = round(100 * uniqueN(patient) / length(ORDER))), by = gene]
grid[, patient := factor(patient, ORDER)]; grid[, gene := factor(gene, rev(GENES))]
# tumours sequenced without a matched blood get an asterisk after their name
xlab <- setNames(ifelse(cn$mode == "Tumour only", paste0(cn$patient, "*"), cn$patient), cn$patient)

track <- function(d, values, title, labels = waiver(), breaks = names(values), y = NULL) {
  ggplot(d, aes(patient, track, fill = state)) +
    geom_tile(colour = "grey85", linewidth = 0.3) +
    scale_fill_manual(title, values = values, breaks = breaks, labels = labels, drop = FALSE, na.value = "white") +
    guides(fill = guide_legend(nrow = 3, byrow = FALSE, title.position = "top")) +
    labs(x = NULL, y = y) + theme_poster() +
    theme(axis.text.x = element_blank(), panel.grid = element_blank())
}
row1 <- function(label, state) data.table(patient = factor(cn$patient, ORDER), track = label, state = state)
cl <- cl[match(cn$patient, patient)]

t_chr3 <- track(row1("Chromosome 3", as.character(cn$chr3_call)), CN_COLS[1:5], "Chromosome 3")
t_8q   <- track(row1("8q", as.character(cn$q8_call)), CN_COLS[6:8], "8q",
                labels = c("Whole arm", "Partial", "No gain (disomy)"))
t_wgd  <- track(row1("Genome doubling", ifelse(cn$wgd, "Genome doubled", "Not doubled")), WGD_COLS, "Genome doubling",
                labels = c("Doubled", "Not doubled"))
p_mut <- ggplot(grid, aes(patient, gene, fill = type)) +
  geom_tile(colour = "grey85", linewidth = 0.3) +
  scale_fill_manual("Mutation", values = MUT_COLS, breaks = c("Missense", "Truncating", "None"),
                    labels = c("Missense", "Truncating", "None")) +
  guides(fill = guide_legend(nrow = 3, byrow = FALSE, title.position = "top")) +
  scale_y_discrete(labels = setNames(paste0(pct$gene, "  (", pct$pct, "%)"), pct$gene)) +
  labs(x = NULL, y = NULL) + theme_poster() +
  theme(axis.text.x = element_blank(), axis.text.y = element_text(face = "italic"), panel.grid = element_blank())
t_stage <- track(row1("Tumour stage", cl$stage), STAGE_COLS, "Tumour stage")
t_age   <- track(row1("Age", cl$age_grp), AGE_COLS, "Age")
t_met   <- track(row1("Metastasis", cl$met_grp), MET_COLS, "Metastasis")
if (SHOW_IDS) t_met <- t_met + scale_x_discrete(labels = xlab) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = BASE - 4))

rows <- c(list(p_mut, t_chr3, t_8q, t_wgd, t_stage), if (SHOW_AGE) list(t_age), list(t_met))
fig1 <- wrap_plots(rows, ncol = 1, heights = c(5, rep(1, length(rows) - 1))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "left", legend.box.just = "top",
        plot.margin = margin(1, 2, 1, 2), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.3, "cm"),
        legend.text = element_text(size = BASE - 3), legend.title = element_text(size = BASE - 2, face = "bold"),
        legend.key.size = unit(0.45, "cm"), legend.spacing.x = unit(0.2, "cm"))
save_fig(fig1, "fig1_oncoplot", 38, if (SHOW_IDS) 18 else 16)
cat("Figure 1 footnote: * = no matched blood sample; blank clinical cells = not available",
    "(", paste(NO_CLIN, collapse = ", "), "have unconfirmed sample labels )\n")

# ---- 6. Figure 2: genome-wide copy-number heatmap -----------------------------------------
# Log-ratio relative to each tumour's own genome average (like panel 1 of the FACETS plots).
# Uses the read-depth signal directly, so it doesn't depend on FACETS' purity/ploidy fit.
CHR_LEN <- c(248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636,
             138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189, 90338345,
             83257441, 80373285, 58617616, 64444167, 46709983, 50818468)   # GRCh38 chr1-22
chr_start <- c(0, cumsum(as.numeric(CHR_LEN)))[1:22]
segs <- rbindlist(lapply(seq_len(nrow(cn)), function(i) {
  s <- cn$sample[i]
  if (cn$source[i] == "facets") {
    d <- fread(file.path(DATA_DIR, "facets", paste0(s, ".cncf.tsv")))[chrom %in% 1:22, .(chrom, start, end, lr = cnlr.median)]
  } else {
    d <- fread(file.path(DATA_DIR, "cnvkit", "out", paste0(s, ".call.cns")))
    d <- d[chromosome %in% paste0("chr", 1:22), .(chrom = as.integer(sub("chr", "", chromosome)), start, end, lr = log2)]
  }
  d[, lr := lr - wmedian(lr, end - start)]
  d[, patient := cn$patient[i]]
}), fill = TRUE)
segs[, `:=`(gstart = start + chr_start[chrom], gend = end + chr_start[chrom])]
segs[, lr := pmax(pmin(lr, 1), -1)]
segs[, patient := factor(patient, rev(ORDER))]

p_heat <- ggplot(segs) +
  geom_rect(aes(xmin = gstart, xmax = gend, ymin = as.numeric(patient) - 0.5, ymax = as.numeric(patient) + 0.5, fill = lr)) +
  geom_vline(xintercept = chr_start[-1], colour = "grey60", linewidth = 0.2) +
  scale_fill_gradient2("Copy number\n(log-ratio vs\ntumour average)", low = "#2166AC", mid = "white", high = "#B2182B",
                       limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("loss", "0", "gain")) +
  scale_x_continuous(breaks = chr_start + CHR_LEN / 2, labels = c(1:19, "", 21, ""), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_along(levels(segs$patient)), labels = levels(segs$patient), expand = c(0, 0)) +
  labs(x = "Chromosome", y = NULL) + theme_poster() +
  theme(panel.grid = element_blank(), axis.text.y = element_text(size = BASE - 6))
save_fig(p_heat, "fig2_cn_heatmap", 38, 18)

# ---- 7. Figure 3: frequency of each change ------------------------------------------------
freq <- rbind(
  data.table(event = "Chromosome 3", state = as.character(cn$chr3_call)),
  data.table(event = "8q",           state = as.character(cn$q8_call)),
  data.table(event = "1p loss",      state = ifelse(cn$p1_loss, "1p loss", "Absent")),
  data.table(event = "6p gain",      state = ifelse(cn$p6_gain, "6p gain", "Absent")),
  data.table(event = "Genome doubling", state = ifelse(cn$wgd, "Genome doubling", "Absent")))
freq <- freq[!state %in% c("Disomy 3", "No gain", "Absent")]
freq <- freq[, .N, by = .(event, state)][, pct := 100 * N / nrow(cn)]
STACK <- c("Partial loss", "Relative loss, no LOH", "Loss (LOH not assessed)", "Monosomy 3 (LOH)",
           "Partial gain", "Whole-arm gain", "1p loss", "6p gain", "Genome doubling")
freq[, state := factor(state, STACK)]
freq[, event := factor(event, rev(c("Chromosome 3", "8q", "1p loss", "6p gain", "Genome doubling")))]
p_freq <- ggplot(freq, aes(pct, event, fill = state)) +
  geom_col(width = 0.7, colour = "white") +
  scale_fill_manual(NULL, values = c(CN_COLS, `1p loss` = "#35978F", `6p gain` = "#E6AB02",
                                     `Genome doubling` = "#8C510A"), breaks = rev(STACK[1:6])) +
  scale_x_continuous("% of tumours", limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(y = NULL, caption = paste0("n = ", nrow(cn), " tumours")) + theme_poster() +
  theme(panel.grid.major.y = element_blank(), legend.position = "right", plot.margin = margin(5, 15, 5, 5))
save_fig(p_freq, "fig3_arm_frequencies", 20, 14)

# ---- 8. Figure 4: TMB -----------------------------------------------------------------------
tmb <- fread(TMB_FILE)[!patient %in% EXCLUDE]
tmb[, hyper := TMB_vaf10 >= 10]
med <- median(tmb[hyper == FALSE, TMB_vaf10])
setorder(tmb, TMB_vaf10); tmb[, patient := factor(patient, patient)]
p_tmb <- ggplot(tmb, aes(patient, TMB_vaf10, colour = hyper)) +
  geom_hline(yintercept = med, linetype = "dashed", colour = "grey50") +
  geom_point(size = 3) +
  geom_text(data = tmb[hyper == TRUE], aes(label = patient), hjust = 1.25, vjust = c(1.1, -0.1),
            family = FONT, size = 4, show.legend = FALSE) +
  annotate("text", x = 2, y = med * 1.25, label = paste0("median ", round(med, 2), " /Mb"),
           hjust = 0, family = FONT, colour = "grey30", size = 4) +
  scale_colour_manual(NULL, values = c(`FALSE` = "#2166AC", `TRUE` = "#B2182B"), labels = c("Tumours", "Hypermutated")) +
  scale_y_log10("Mutations per Mb\n(protein-altering, VAF >= 0.10)", breaks = c(0.03, 0.1, 0.3, 1, 3, 10), limits = c(0.02, 20)) +
  labs(x = "Tumours (sorted by TMB)") + theme_poster() +
  theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(), legend.position = "bottom")
save_fig(p_tmb, "fig4_tmb", 18, 12)

message("All figures written to ", OUT_DIR)
