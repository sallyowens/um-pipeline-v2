# =====================================================================
# Poster stats: UM whole-genome cohort vs clinical data
# Joins the WGS calls (poster_data folder) to the master sheet and runs:
#   A. WGS vs FISH agreement (chr3, chr8)          -> Cohen's kappa
#   B. WGS BAP1 status vs BAP1 IHC                  -> agreement + Fisher
#   C. 8q gain vs PRAME IHC                         -> Fisher (exploratory)
#   D. chr3 loss vs cell type / pT stage            -> Fisher
#   E. Metastasis vs chr3 / BAP1 / 8q, long follow-up only -> Fisher (descriptive)
# Writes tables to DATA_DIR/stats and a FISH-agreement figure to DATA_DIR/figures.
#
# How to run (RStudio): set the two paths below, then Source the whole file.
# First time only: install.packages(c("data.table", "ggplot2", "readxl"))
#
# The master sheet has identifiable data (histology numbers, dates).
# Keep it, and the joined table this writes, on your laptop / DCU storage only.
# =====================================================================

library(data.table)
library(ggplot2)
library(readxl)

# ---- 1. Settings: change these ------------------------------------------------
DATA_DIR <- "path/to/poster_data"   # folder with the pipeline output tables (see analysis/README.md)
SAMPLE_LISTS <- file.path(DATA_DIR, "sample_lists.R")   # patient IDs, kept off GitHub (see sample_lists_template.R)
if (file.exists(SAMPLE_LISTS)) source(SAMPLE_LISTS) else {
  warning("sample_lists.R not found in DATA_DIR - no samples excluded")
  WGS_EXCLUDE <- WGS_NO_CLIN <- WGS_PAIRED_NO_FACETS <- WGS_TUMOUR_ONLY <- WGS_FLAGGED <- WGS_DROPPED <- WGS_MIXUP_SAMPLES <- character(0)
  WGS_PAIR_OVERRIDE <- setNames(character(0), character(0))
}
MASTER   <- file.path(DATA_DIR, "master_sheet.xlsx")
OUT_DIR  <- file.path(DATA_DIR, "stats")
FIG_DIR  <- file.path(DATA_DIR, "figures")
EXCLUDE  <- c(WGS_EXCLUDE, WGS_NO_CLIN)      # from sample_lists.R: excluded + identity unconfirmed
FOLLOWUP_YEARS <- 5                           # metastasis analysis: only patients operated at least this long ago
AGE_CUT      <- NA                            # young vs old cut-off in years; NA = cohort median
EARLY_MONTHS <- 24                            # metastasis within this many months of surgery = "early"
TODAY <- Sys.Date()
dir.create(OUT_DIR, showWarnings = FALSE); dir.create(FIG_DIR, showWarnings = FALSE)

TXT <- "#03344F"; NAVY <- TXT; DARKBLUE <- TXT   # text colour (poster navy, same as poster_figures.R)
FONT <- "serif"; BASE <- 14

# "99 E0012" / "99E12" -> "99E12"; "99RV03" / "T_99RV3.final" -> "99RV3" (IDs padded differently in different files)
key <- function(x) {
  x <- toupper(gsub("\\s", "", sub("\\.final$", "", sub("^T_", "", x))))
  sub("^(\\d+)(E|RV)0*(\\d+)$", "\\1\\2\\3", x)
}

# ---- 2. WGS calls: one row per tumour (same rules as poster_figures.R) --------------
cn <- fread(file.path(DATA_DIR, "cn_arm_calls.tsv"))
cn[, patient := key(sample)]
loh3 <- rbindlist(lapply(cn[source == "facets", sample], function(s) {
  seg <- fread(file.path(DATA_DIR, "facets", paste0(s, ".cncf.tsv")))[chrom == 3]
  seg[, len := end - start]
  data.table(sample = s, chr3_loh_frac = seg[!is.na(lcn.em), sum(len[lcn.em == 0]) / sum(len)])
}))
cn <- merge(cn, loh3, by = "sample", all.x = TRUE)
cn[, chr3_call := fcase(
  chr3_frac_loss_or_loh >= 0.8 & source == "cnvkit",   "Loss (LOH not assessed)",
  chr3_frac_loss_or_loh >= 0.8 & chr3_loh_frac >= 0.8, "Monosomy 3 (LOH)",
  chr3_frac_loss_or_loh >= 0.8,                        "Relative loss, no LOH",
  chr3_frac_loss_or_loh >= 0.1,                        "Partial loss",
  default =                                            "Disomy 3")]
cn[, q8_call := fcase(q8_frac_gain >= 0.8, "Whole-arm gain", q8_frac_gain >= 0.1, "Partial gain", default = "No gain")]
cn[, wgs_chr3_loss := chr3_call %in% c("Monosomy 3 (LOH)", "Loss (LOH not assessed)", "Relative loss, no LOH")]
cn[, wgs_chr3_any  := chr3_call != "Disomy 3"]          # counts partial losses too
cn[, wgs_8q_whole  := q8_call == "Whole-arm gain"]
cn[, wgs_8q_any    := q8_call != "No gain"]

mut <- fread(file.path(DATA_DIR, "candidate_genes_mutations.tsv"))
mut <- mut[hotspot == "yes" | VAF >= 0.10]
cn[, wgs_bap1 := patient %in% key(mut[gene == "BAP1", patient])]
cn[, wgs_sf3b1 := patient %in% key(mut[gene == "SF3B1", patient])]
cn[, wgs_eif1ax := patient %in% key(mut[gene == "EIF1AX", patient])]
cn[, wgs_gnaq   := patient %in% key(mut[gene == "GNAQ", patient])]
cn[, wgs_gna11  := patient %in% key(mut[gene == "GNA11", patient])]
tmb <- fread(file.path(DATA_DIR, "tmb_vaf10.tsv"))[, .(patient = key(patient), TMB = TMB_vaf10)]
cn <- merge(cn, tmb, by = "patient", all.x = TRUE)

wgs <- cn[, .(patient, source, purity, chr3_call, q8_call, wgs_chr3_loss, wgs_chr3_any,
              wgs_8q_whole, wgs_8q_any, wgs_bap1, wgs_sf3b1, wgs_eif1ax, wgs_gnaq, wgs_gna11, TMB)]

# ---- 3. Clinical data from the master sheet -------------------------------------------
ms <- as.data.table(read_excel(MASTER, col_types = "text", n_max = 5000))
# no row filter: tumours are matched by ID below, so it works even if the WGS column is blank
ms[, key_pin := key(ResearchPin)]; ms[, key_histo := key(HistoNumber)]

as_date <- function(x) {            # dates are a mix of Excel serial numbers and dd-mm-yyyy text
  out <- as.Date(rep(NA_character_, length(x)))
  num <- grepl("^\\d{5}(\\.\\d+)?$", x)
  out[num]  <- as.Date(as.numeric(x[num]), origin = "1899-12-30")
  out[!num] <- as.Date(x[!num], format = "%d-%m-%Y")
  out
}
clin <- ms[, .(key_pin, key_histo,
               location   = `melanoma location`,
               fish3      = `Chr3 FISH`,
               fish8      = `Chr8 FISH`,
               bap1_ihc   = `BAP1 IHC`,
               prame_ihc  = `PRAME_whole_section IHC`,
               outcome    = Outcome,
               met_site   = Metastasis_site,
               op_date    = as_date(Date_of_Operation),
               death_date = as_date(Date_of_death),
               met_date   = as_date(Metastasis_date),
               last_fu    = { fu <- names(ms)[tolower(gsub("[ _]", "", names(ms))) == "lastfollowup"]   # "last follow up" / "Last_followup"
                              if (length(fu)) as_date(get(fu[1])) else as.Date(NA) },
               celltype   = CellType,
               pT         = TNM,
               age        = as.numeric(Age),
               sex        = Sex)]
# match each tumour on research pin first, else histology number
wgs[, row := match(patient, clin$key_pin)]
wgs[is.na(row), row := match(patient, clin$key_histo)]
dat <- cbind(wgs, clin[wgs$row, !c("key_pin", "key_histo")])
cat("Tumours with no master-sheet row:", paste(wgs[is.na(row), patient], collapse = ", "), "\n")
dat[, row := NULL]

# tidy clinical variables
dat[, fish3_loss   := fifelse(fish3 == "Monosomy 3", TRUE, fifelse(fish3 == "Disomy 3", FALSE, NA))]
dat[, fish8_gain   := fifelse(fish8 == "gain", TRUE, fifelse(fish8 == "Disomy 8", FALSE, NA))]
dat[, bap1_ihc_lost := fifelse(is.na(bap1_ihc), NA, grepl("not expressed", bap1_ihc))]   # nuclear loss (incl. cytoplasmic-only)
dat[, prame_pos    := fifelse(is.na(prame_ihc), NA, prame_ihc == "positive")]
dat[, metastasis   := (!is.na(met_site) & !met_site %in% c("N/A", "unknown")) | outcome %in% c("DOD", "AWD")]
dat[is.na(outcome), metastasis := NA]      # no outcome info yet -> left out of metastasis/survival
dat[, years_since_op := as.numeric(TODAY - op_date) / 365.25]
dat[, epithelioid  := fifelse(is.na(celltype), NA, celltype %in% c("EPITHELIOID", "MIXED"))]
dat[, pT34         := fifelse(is.na(pT), NA, pT %in% c("pT3", "pT4"))]
dat[, ciliary      := fifelse(is.na(location), NA, grepl("CILI", location))]   # ciliary body involved
dat[, male         := fifelse(is.na(sex), NA, sex == "M")]

dat <- dat[!patient %in% key(EXCLUDE)]
fwrite(dat, file.path(OUT_DIR, "wgs_clinical_joined.tsv"), sep = "\t")   # identifiable-adjacent: keep local
cat("Tumours analysed:", nrow(dat), " (excluded:", paste(EXCLUDE, collapse = ", "), ")\n")

# ---- 4. Helpers -------------------------------------------------------------------------
yn <- function(x, lab) factor(ifelse(x, lab[1], lab[2]), levels = lab)
kappa2 <- function(a, b) {           # Cohen's kappa for two TRUE/FALSE ratings, with approx. 95% CI
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]; n <- length(a)
  po <- mean(a == b); pe <- mean(a) * mean(b) + mean(!a) * mean(!b)
  k <- (po - pe) / (1 - pe); se <- sqrt(po * (1 - po) / (n * (1 - pe)^2))
  data.table(n = n, agree = sum(a == b), pct_agree = round(100 * po, 1),
             kappa = round(k, 2), ci_low = round(k - 1.96 * se, 2), ci_high = round(min(1, k + 1.96 * se), 2))
}
fisher2 <- function(x, y, xlab, ylab) {   # 2x2 table + Fisher's exact test
  ok <- !is.na(x) & !is.na(y)
  tab <- table(yn(x[ok], xlab), yn(y[ok], ylab))
  ft <- fisher.test(tab)
  list(table = tab, n = sum(ok), p = signif(ft$p.value, 2),
       or = if (all(dim(tab) == 2)) round(unname(ft$estimate), 2) else NA)
}
results <- list()
report <- function(name, f) {
  cat("\n-----", name, "-----  n =", f$n, "  Fisher p =", f$p, "  OR =", f$or, "\n"); print(f$table)
  results[[name]] <<- data.table(test = name, n = f$n, odds_ratio = f$or, p_fisher = f$p)
}

# ---- A. WGS vs FISH -------------------------------------------------------------------------
cat("\n================ A. WGS vs FISH ================\n")
fishA <- rbind(
  cbind(comparison = "chr3: WGS loss (whole chr) vs FISH monosomy 3",  kappa2(dat$wgs_chr3_loss, dat$fish3_loss)),
  cbind(comparison = "chr3: WGS any loss (incl. partial) vs FISH",     kappa2(dat$wgs_chr3_any,  dat$fish3_loss)),
  cbind(comparison = "chr8: WGS whole-arm 8q gain vs FISH gain",       kappa2(dat$wgs_8q_whole,  dat$fish8_gain)),
  cbind(comparison = "chr8: WGS any 8q gain (incl. partial) vs FISH",  kappa2(dat$wgs_8q_any,    dat$fish8_gain)))
print(fishA)
fwrite(fishA, file.path(OUT_DIR, "A_fish_agreement.tsv"), sep = "\t")

disc <- dat[(!is.na(fish3_loss) & wgs_chr3_loss != fish3_loss) | (!is.na(fish8_gain) & wgs_8q_any != fish8_gain),
            .(patient, purity = round(purity, 2), chr3_call, fish3, q8_call, fish8)]
cat("\nDiscordant tumours (check purity / partial changes / which FISH probe):\n"); print(disc)
fwrite(disc, file.path(OUT_DIR, "A_fish_discordant.tsv"), sep = "\t")

# Tie-break: where WGS and FISH disagree on chr3, which one does BAP1 IHC side with?
# (BAP1 IHC isn't a chr3 test, but nuclear BAP1 loss almost always comes with chr3 loss)
tb <- dat[!is.na(fish3_loss) & !is.na(bap1_ihc_lost) & wgs_chr3_loss != fish3_loss,
          .(patient, purity = round(purity, 2), wgs_chr3_loss, fish3_loss, bap1_ihc_lost,
            ihc_sides_with = ifelse(bap1_ihc_lost == wgs_chr3_loss, "WGS", "FISH"))]
cat("\nchr3 discordant tumours with BAP1 IHC:\n"); print(tb)
cat("BAP1 IHC sides with WGS in", sum(tb$ihc_sides_with == "WGS"), "of", nrow(tb), "\n")
ihc3 <- rbind(cbind(comparison = "BAP1 IHC loss vs WGS chr3 loss",  kappa2(dat$bap1_ihc_lost, dat$wgs_chr3_loss)),
              cbind(comparison = "BAP1 IHC loss vs FISH monosomy 3", kappa2(dat$bap1_ihc_lost, dat$fish3_loss)))
print(ihc3)
fwrite(rbind(fishA, ihc3), file.path(OUT_DIR, "A_fish_agreement.tsv"), sep = "\t")
fwrite(tb, file.path(OUT_DIR, "A_chr3_ihc_tiebreak.tsv"), sep = "\t")

# ---- B. BAP1: WGS vs IHC --------------------------------------------------------------------
cat("\n================ B. BAP1 ================\n")
report("BAP1 IHC loss vs WGS BAP1 mutation",
       fisher2(dat$bap1_ihc_lost, dat$wgs_bap1, c("IHC lost", "IHC retained"), c("BAP1 mutated", "BAP1 wild-type")))
report("BAP1 IHC loss vs WGS chr3 loss",
       fisher2(dat$bap1_ihc_lost, dat$wgs_chr3_loss, c("IHC lost", "IHC retained"), c("chr3 loss", "no chr3 loss")))
report("WGS BAP1 mutation vs WGS chr3 loss",
       fisher2(dat$wgs_bap1, dat$wgs_chr3_loss, c("BAP1 mutated", "BAP1 wild-type"), c("chr3 loss", "no chr3 loss")))
bapA <- cbind(comparison = "BAP1 IHC loss vs WGS BAP1 mutation", kappa2(dat$bap1_ihc_lost, dat$wgs_bap1))
print(bapA)

# ---- C. PRAME vs 8q ---------------------------------------------------------------------------
cat("\n================ C. PRAME (exploratory, small n) ================\n")
report("PRAME IHC vs WGS 8q gain (any)",
       fisher2(dat$prame_pos, dat$wgs_8q_any, c("PRAME +", "PRAME -"), c("8q gain", "no 8q gain")))

# ---- D. Histology ----------------------------------------------------------------------------
cat("\n================ D. Histology ================\n")
report("Epithelioid/mixed vs WGS chr3 loss",
       fisher2(dat$epithelioid, dat$wgs_chr3_loss, c("Epithelioid/mixed", "Spindle"), c("chr3 loss", "no chr3 loss")))
report("pT3-4 vs WGS chr3 loss",
       fisher2(dat$pT34, dat$wgs_chr3_loss, c("pT3-4", "pT1-2"), c("chr3 loss", "no chr3 loss")))

# ---- E. Metastasis (long follow-up only) --------------------------------------------------------
cat("\n================ E. Metastasis ================\n")
lf <- dat[years_since_op >= FOLLOWUP_YEARS]
cat("Operated >=", FOLLOWUP_YEARS, "years ago:", nrow(lf), "tumours,", sum(lf$metastasis), "with metastasis\n")
cat("(Everyone operated more recently is left out: 'no metastasis yet' isn't informative with short follow-up.)\n")
print(lf[order(-metastasis, patient), .(patient, metastasis, chr3_call, q8_call, wgs_bap1, wgs_sf3b1, wgs_eif1ax,
                                         fish3, bap1_ihc)])
report("Metastasis vs WGS chr3 loss (long follow-up)",
       fisher2(lf$metastasis, lf$wgs_chr3_loss, c("Metastasis", "No metastasis"), c("chr3 loss", "no chr3 loss")))
report("Metastasis vs WGS BAP1 mutation (long follow-up)",
       fisher2(lf$metastasis, lf$wgs_bap1, c("Metastasis", "No metastasis"), c("BAP1 mutated", "BAP1 wild-type")))
report("Metastasis vs WGS 8q gain (long follow-up)",
       fisher2(lf$metastasis, lf$wgs_8q_any, c("Metastasis", "No metastasis"), c("8q gain", "no 8q gain")))
cat("\nAll metastatic patients in the WGS set (any follow-up):\n")
print(dat[metastasis %in% TRUE, .(patient, op_year = format(op_date, "%Y"), chr3_call, q8_call, wgs_bap1, wgs_sf3b1, fish3, bap1_ihc)])

# ---- F. Kaplan-Meier: OS and MFS by chr3 loss ----------------------------------------------------
# Needs a Last_followup column (dd-mm-yyyy) in the master sheet for everyone still alive.
#   OS : event = died (any cause).        End = death date, else last follow-up.
#   MFS: event = metastasis.              End = metastasis date, else death date (died without mets), else last follow-up.
# Event known but its date missing -> left out of that analysis (listed below), never filled with today.
library(survival)
dat[, dead := outcome %in% c("DOD", "DOC")]
dat[is.na(outcome), dead := NA]
dat[, os_end  := fifelse(dead, death_date, last_fu)]
dat[, mfs_end := fifelse(metastasis, met_date, fifelse(dead, death_date, last_fu))]
dat[, os_months  := as.numeric(os_end  - op_date) / 30.44]
dat[, mfs_months := as.numeric(mfs_end - op_date) / 30.44]

cat("\n================ F. Survival ================\n")
cat("Left out of OS (no op date, or died with no death date / alive with no last follow-up):",
    paste(dat[is.na(os_months), patient], collapse = ", "), "\n")
cat("Left out of MFS:", paste(dat[is.na(mfs_months), patient], collapse = ", "), "\n")
bad <- dat[os_months < 0 | mfs_months < 0 | mfs_months > os_months + 0.5, .(patient, op_date, met_date, death_date, last_fu)]
if (nrow(bad)) { cat("Check these dates (negative time, or metastasis after death/follow-up):\n"); print(bad) }

km_plot <- function(time, event, title) {
  d <- dat[!is.na(get(time))]
  if (nrow(d) < 5 || sum(d[[event]]) < 2) { cat(title, ": too few patients/events, skipped\n"); return(NULL) }
  d[, grp := factor(ifelse(wgs_chr3_loss, "Chr3 loss", "No chr3 loss"), c("No chr3 loss", "Chr3 loss"))]
  f  <- survfit(Surv(d[[time]], d[[event]]) ~ grp, data = d)
  lr <- survdiff(Surv(d[[time]], d[[event]]) ~ grp, data = d)
  p  <- signif(1 - pchisq(lr$chisq, length(lr$n) - 1), 2)
  cat("\n", title, ": n =", nrow(d), ", events =", sum(d[[event]]), ", log-rank p =", p, "\n"); print(f)
  s <- summary(f, censored = TRUE)
  st <- data.table(time = s$time, surv = s$surv, grp = sub("grp=", "", s$strata), n.event = s$n.event, n.censor = s$n.censor)
  st <- rbind(data.table(time = 0, surv = 1, grp = levels(d$grp), n.event = 0, n.censor = 0), st)
  ggplot(st, aes(time, surv, colour = grp)) +
    geom_step(linewidth = 1) +
    geom_point(data = st[n.censor > 0], shape = 3, size = 3) +
    annotate("text", x = Inf, y = 1, hjust = 1.05, vjust = 1, family = FONT, colour = DARKBLUE,
             label = paste0("log-rank p = ", p, "\nn = ", nrow(d), ", events = ", sum(d[[event]]))) +
    scale_colour_manual(NULL, values = c(`No chr3 loss` = "#2166AC", `Chr3 loss` = "#B2182B")) +
    scale_y_continuous(title, limits = c(0, 1), labels = function(x) paste0(100 * x, "%")) +
    labs(x = "Months from surgery") +
    theme_minimal(base_size = BASE, base_family = FONT) +
    theme(text = element_text(colour = DARKBLUE), axis.text = element_text(colour = DARKBLUE),
          legend.position = "bottom", panel.grid.minor = element_blank())
}
if (all(is.na(dat$last_fu))) {
  cat("No Last_followup column filled in the master sheet -> survival curves skipped.\n")
} else {
  p_os  <- km_plot("os_months",  "dead",       "Overall survival")
  p_mfs <- km_plot("mfs_months", "metastasis", "Metastasis-free survival")
  for (x in list(list(p_os, "fig6_km_os"), list(p_mfs, "fig7_km_mfs"))) if (!is.null(x[[1]])) {
    ggsave(file.path(FIG_DIR, paste0(x[[2]], ".pdf")), x[[1]], width = 16, height = 12, units = "cm", device = cairo_pdf)
    ggsave(file.path(FIG_DIR, paste0(x[[2]], ".png")), x[[1]], width = 16, height = 12, units = "cm", dpi = 600, bg = "white")
  }
}


# ---- G. Driver genes vs clinical groups ------------------------------------------------------
# Which genes turn up in which groups? Exploratory: many tests on 43 tumours, so p-values are
# corrected for multiple testing (Benjamini-Hochberg q). Treat q < 0.1 as "worth a look", not proof.
cat("\n================ G. Driver genes vs clinical groups ================\n")
age_cut <- if (is.na(AGE_CUT)) median(dat$age, na.rm = TRUE) else AGE_CUT
cat("Age cut-off:", age_cut, "years\n")
dat[, old := fifelse(is.na(age), NA, age >= age_cut)]
dat[, met_months := fifelse(metastasis %in% TRUE, as.numeric(met_date - op_date) / 30.44, NA_real_)]
dat[, met_liver  := fifelse(metastasis %in% TRUE, grepl("LIVER", toupper(met_site)), NA)]
# metastasis yes vs no: non-metastatic patients only count if followed >= FOLLOWUP_YEARS
dat[, met_group := fcase(metastasis %in% TRUE, TRUE,
                         metastasis %in% FALSE & years_since_op >= FOLLOWUP_YEARS, FALSE, default = NA)]
dat[, early_met := fifelse(is.na(met_months), NA, met_months < EARLY_MONTHS)]

GENES  <- c(GNAQ = "wgs_gnaq", GNA11 = "wgs_gna11", BAP1 = "wgs_bap1", SF3B1 = "wgs_sf3b1", EIF1AX = "wgs_eif1ax")
GROUPS <- list(  # variable, label if TRUE, label if FALSE
  list("old",       sprintf("Age >= %g", age_cut), sprintf("Age < %g", age_cut)),
  list("male",      "Male", "Female"),
  list("epithelioid", "Epithelioid/mixed", "Spindle"),
  list("pT34",      "pT3-4", "pT1-2"),
  list("ciliary",   "Ciliary body involved", "Choroid only"),
  list("wgs_chr3_loss", "Chr3 loss", "No chr3 loss"),
  list("wgs_8q_any",    "8q gain", "No 8q gain"),
  list("met_group", "Metastasis", sprintf("No metastasis (>= %d y)", FOLLOWUP_YEARS)),
  list("early_met", sprintf("Met < %d mo", EARLY_MONTHS), sprintf("Met >= %d mo", EARLY_MONTHS)))

gt <- rbindlist(lapply(GROUPS, function(g) rbindlist(lapply(names(GENES), function(gene) {
  x <- dat[[g[[1]]]]; y <- dat[[GENES[[gene]]]]; ok <- !is.na(x) & !is.na(y)
  tf <- function(v) factor(v, c(FALSE, TRUE))
  p <- if (length(unique(x[ok])) == 2) fisher.test(table(tf(x[ok]), tf(y[ok])))$p.value else NA
  data.table(grouping = g[[1]], gene = gene,
             group_true = g[[2]],  mut_true  = sum(y[ok & x]),  n_true  = sum(ok & x),
             group_false = g[[3]], mut_false = sum(y[ok & !x]), n_false = sum(ok & !x), p = p)
}))))
gt[, q := p.adjust(p, "BH")]
gt[, `:=`(p = signif(p, 2), q = signif(q, 2))]
print(gt[order(p)][, .(gene, comparison = paste(group_true, "vs", group_false),
                       mutated = sprintf("%d/%d vs %d/%d", mut_true, n_true, mut_false, n_false), p, q)])
fwrite(gt, file.path(OUT_DIR, "G_genes_vs_groups.tsv"), sep = "\t")

# genes against each other: BAP1/SF3B1/EIF1AX and GNAQ/GNA11 are expected to be mutually exclusive
cat("\nGene co-occurrence (expected: mutually exclusive pairs):\n")
pairs <- combn(names(GENES), 2, simplify = FALSE)
co <- rbindlist(lapply(pairs, function(pr) {
  a <- dat[[GENES[[pr[1]]]]]; b <- dat[[GENES[[pr[2]]]]]
  data.table(pair = paste(pr, collapse = " + "), both = sum(a & b), only_first = sum(a & !b),
             only_second = sum(!a & b), neither = sum(!a & !b), p = signif(fisher.test(table(factor(a, c(FALSE, TRUE)), factor(b, c(FALSE, TRUE))))$p.value, 2))
}))
print(co); fwrite(co, file.path(OUT_DIR, "G_gene_cooccurrence.tsv"), sep = "\t")

# metastatic patients one by one: timing, site, genes
cat("\nMetastatic patients (time from surgery to metastasis):\n")
mt <- dat[metastasis %in% TRUE][order(met_months),
          .(patient, met_months = round(met_months), timing = fifelse(early_met, "early", "late"),
            site = met_site, chr3_call, q8_call,
            genes = mapply(function(...) paste(names(GENES)[c(...)], collapse = ", "),
                           wgs_gnaq, wgs_gna11, wgs_bap1, wgs_sf3b1, wgs_eif1ax))]
print(mt); fwrite(mt, file.path(OUT_DIR, "G_metastatic_patients.tsv"), sep = "\t")

# TMB (hypermutators left out) vs age and groups
tm <- dat[!is.na(TMB) & TMB < 5]
ct <- cor.test(tm$age, tm$TMB, method = "spearman", exact = FALSE)
cat(sprintf("\nTMB vs age (Spearman, hypermutators excluded): rho = %.2f, p = %.2g, n = %d\n", ct$estimate, ct$p.value, nrow(tm)))
for (g in c("old", "male", "wgs_chr3_loss", "met_group")) {
  d <- tm[!is.na(get(g))]
  if (length(unique(d[[g]])) == 2) cat(sprintf("TMB by %-14s median %.2f vs %.2f /Mb, Wilcoxon p = %.2g\n", g,
      median(d[get(g) == TRUE, TMB]), median(d[get(g) == FALSE, TMB]), wilcox.test(TMB ~ get(g), d, exact = FALSE)$p.value))
}

# ---- Figure 8: the key gene associations only (% mutated in each group) -------------------------
# Rows to show: gene, grouping variable, panel title. q-values come from the table above.
KEY <- list(c("BAP1", "wgs_chr3_loss", "Chromosome 3"), c("SF3B1", "wgs_chr3_loss", "Chromosome 3"),
            c("EIF1AX", "pT34", "Tumour stage"),
            c("SF3B1", "old", "Age (trend)"), c("BAP1", "old", "Age (trend)"))
ka <- rbindlist(lapply(KEY, function(k) {
  r <- gt[gene == k[1] & grouping == k[2]]
  qtxt <- if (r$q < 0.001) "q < 0.001" else sprintf("q = %.2g", r$q)
  data.table(panel = k[3], gene_lab = paste0(k[1], "\n", qtxt), risk = c("high", "low"),
             group = c(r$group_true, r$group_false), mut = c(r$mut_true, r$mut_false), n = c(r$n_true, r$n_false))
}))
ka[, pct := 100 * mut / n]
ka[, panel := factor(panel, unique(panel))]
ka[, gene_lab := factor(gene_lab, rev(unique(gene_lab)))]
p8 <- ggplot(ka, aes(pct, gene_lab, fill = risk)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%s  %d/%d", group, mut, n)), position = position_dodge(0.75), hjust = -0.05,
            family = FONT, size = 3.8, colour = DARKBLUE) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous("% of tumours mutated", limits = c(0, 130), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_fill_manual(values = c(high = "#B2182B", low = "#2166AC"), guide = "none") +
  labs(y = NULL) +
  theme_minimal(base_size = BASE, base_family = FONT) +
  theme(text = element_text(colour = DARKBLUE), axis.text = element_text(colour = DARKBLUE),
        axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, colour = NAVY, face = "bold", hjust = 0))
ggsave(file.path(FIG_DIR, "fig8_key_associations.pdf"), p8, width = 20, height = 12, units = "cm", device = cairo_pdf)
ggsave(file.path(FIG_DIR, "fig8_key_associations.png"), p8, width = 20, height = 12, units = "cm", dpi = 600, bg = "white")

# ---- Figure 9: oncoplot with clinical tracks (every tumour, same order as Figure 1) ----------------
library(patchwork)
dat[, chr3o := factor(chr3_call, c("Monosomy 3 (LOH)", "Loss (LOH not assessed)", "Relative loss, no LOH", "Partial loss", "Disomy 3"))]
dat[, q8o := factor(q8_call, c("Whole-arm gain", "Partial gain", "No gain"))]
ORD <- dat[order(chr3o, q8o, -wgs_bap1, -wgs_sf3b1, -wgs_eif1ax), patient]
mu <- melt(dat[, c("patient", GENES), with = FALSE], id.vars = "patient")
mu[, track := factor(names(GENES)[match(variable, GENES)], rev(names(GENES)))]
mu[, val := ifelse(value, "Mutated", NA_character_)]
AGE_HI <- sprintf("Age >= %g", age_cut); AGE_LO <- sprintf("Age < %g", age_cut)
FU_LAB <- sprintf("No metastasis (>= %d y)", FOLLOWUP_YEARS)
tr <- dat[, .(patient,
  Chr3 = fcase(wgs_chr3_loss, "Chr3 loss", chr3_call == "Partial loss", "Chr3 partial loss", default = "Disomy 3"),
  `8q` = fcase(q8_call == "Whole-arm gain", "8q gain", q8_call == "Partial gain", "8q partial gain", default = "No 8q gain"),
  pT   = fifelse(is.na(pT34), NA_character_, fifelse(pT34, "pT3-4", "pT1-2")),
  Age  = fifelse(is.na(age), NA_character_, fifelse(age >= age_cut, AGE_HI, AGE_LO)),
  Metastasis = fcase(early_met %in% TRUE, sprintf("Metastasis < %d mo", EARLY_MONTHS),
                     metastasis %in% TRUE, sprintf("Metastasis >= %d mo", EARLY_MONTHS),
                     met_group %in% FALSE, FU_LAB, default = sprintf("Follow-up < %d y", FOLLOWUP_YEARS)))]
NONE <- "#EBEBEB"
MET_E <- sprintf("Metastasis < %d mo", EARLY_MONTHS); MET_L <- sprintf("Metastasis >= %d mo", EARLY_MONTHS)
FU_SHORT <- sprintf("Follow-up < %d y", FOLLOWUP_YEARS)
TRACKS <- list(   # column in tr, legend title, colours (in legend order)
  list("Chr3", "Chromosome 3", c(`Chr3 loss` = "#B2182B", `Chr3 partial loss` = "#FDAE61", `Disomy 3` = NONE)),
  list("8q", "8q", c(`8q gain` = "#2166AC", `8q partial gain` = "#92C5DE", `No 8q gain` = NONE)),
  list("pT", "Tumour stage", c(`pT3-4` = "#8C510A", `pT1-2` = "#DFC27D")),
  list("Age", "Age", setNames(c("#6A51A3", "#DADAEB"), c(AGE_HI, AGE_LO))),
  list("Metastasis", "Metastasis", setNames(c("#222222", "#8C8C8C", "#D9D9D9", "white"), c(MET_E, MET_L, FU_LAB, FU_SHORT))))
tiles <- function(d, values, title, ylab_italic = FALSE) {
  ggplot(d, aes(factor(patient, ORD), track, fill = val)) +
    geom_tile(colour = "grey85", linewidth = 0.3) +
    scale_fill_manual(title, values = values, breaks = names(values), na.value = "white", drop = FALSE) +
    guides(fill = guide_legend(ncol = 1, title.position = "top")) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = BASE, base_family = FONT) +
    theme(text = element_text(colour = TXT), axis.text = element_text(colour = TXT),
          axis.text.y = element_text(face = if (ylab_italic) "italic" else "plain"),
          legend.title = element_text(face = "bold"), panel.grid = element_blank(), axis.text.x = element_blank())
}
mu[, val := ifelse(value, "Mutated", "None detected")]
p9m <- tiles(mu, c(Mutated = "#009E73", `None detected` = NONE), "Driver mutation", ylab_italic = TRUE)
p9t <- lapply(TRACKS, function(t) tiles(tr[, .(patient, track = t[[1]], val = get(t[[1]]))], t[[3]], t[[2]]))
p9t[[length(p9t)]] <- p9t[[length(p9t)]] +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = BASE - 5))
p9 <- wrap_plots(c(list(p9m), p9t), ncol = 1, heights = c(5, rep(1, length(p9t)))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "left", legend.box.just = "top")
ggsave(file.path(FIG_DIR, "fig9_oncoplot_clinical.pdf"), p9, width = 38, height = 20, units = "cm", device = cairo_pdf)
ggsave(file.path(FIG_DIR, "fig9_oncoplot_clinical.png"), p9, width = 38, height = 20, units = "cm", dpi = 600, bg = "white")

res <- rbindlist(results)
fwrite(res, file.path(OUT_DIR, "BCDE_fisher_tests.tsv"), sep = "\t")
cat("\n================ Summary of Fisher tests ================\n"); print(res)

# ---- Figure: WGS vs FISH agreement -----------------------------------------------------------
mk <- function(w, f, chr) {
  ok <- !is.na(f)
  data.table(chr = chr, WGS = ifelse(w[ok], "Altered", "Normal"), FISH = ifelse(f[ok], "Altered", "Normal"))[, .N, by = .(chr, WGS, FISH)]
}
k3 <- fishA[1]; k8 <- fishA[4]
fd <- rbind(mk(dat$wgs_chr3_loss, dat$fish3_loss, sprintf("Chromosome 3 loss\n%d/%d agree, \u03ba = %.2f", k3$agree, k3$n, k3$kappa)),
            mk(dat$wgs_8q_any,    dat$fish8_gain, sprintf("Chromosome 8q gain\n%d/%d agree, \u03ba = %.2f", k8$agree, k8$n, k8$kappa)))
grid <- CJ(chr = unique(fd$chr), WGS = c("Altered", "Normal"), FISH = c("Altered", "Normal"))
fd <- merge(grid, fd, all.x = TRUE); fd[is.na(N), N := 0]
fd[, match := WGS == FISH]
p <- ggplot(fd, aes(FISH, WGS, fill = match)) +
  geom_tile(colour = "white", linewidth = 1.5) +
  geom_text(aes(label = N), family = FONT, size = 8, colour = "white", fontface = "bold") +
  facet_wrap(~chr) +
  scale_fill_manual(values = c(`TRUE` = "#2166AC", `FALSE` = "#B2182B"), guide = "none") +
  scale_y_discrete(limits = c("Normal", "Altered")) +
  labs(x = "FISH", y = "WGS") +
  coord_fixed() +
  theme_minimal(base_size = BASE, base_family = FONT) +
  theme(text = element_text(colour = DARKBLUE), axis.text = element_text(colour = DARKBLUE),
        strip.text = element_text(colour = NAVY, face = "bold"), panel.grid = element_blank())
ggsave(file.path(FIG_DIR, "fig5_fish_agreement.pdf"), p, width = 18, height = 10, units = "cm", device = cairo_pdf)
ggsave(file.path(FIG_DIR, "fig5_fish_agreement.png"), p, width = 18, height = 10, units = "cm", dpi = 600, bg = "white")
cat("\nDone. Tables in", OUT_DIR, "and figure in", FIG_DIR, "\n")
