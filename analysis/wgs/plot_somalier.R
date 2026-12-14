# =====================================================================
# Somalier sample-identity figures – WGS
#   somalier_pairs.png   : every tumour vs the blood it was analysed with (should be ~1)
#   somalier_mixups.png  : heatmap of every sample involved in a mix-up, with values
#   somalier_ibs.png     : all-vs-all IBS0 vs IBS2 (backup slide)
#   somalier_mixups_table.csv : every flagged comparison, for a slide table
#
# Input: relate.pairs.tsv from MeluXina (WinSCP):
#   /project/home/p201492/um_v2/wgs/somalier/relate.pairs.tsv
# Run in RStudio: set DATA_DIR, then Source.
#   install.packages(c("data.table","ggplot2","ggrepel"))
# =====================================================================
library(data.table); library(ggplot2); library(ggrepel)

DATA_DIR <- "path/to/poster_data"   # folder with relate.pairs.tsv (somalier output)
IN_FILE <- file.path(DATA_DIR, "relate.pairs.tsv")
OUT_DIR <- DATA_DIR
SAMPLE_LISTS <- file.path(DATA_DIR, "sample_lists.R")   # patient IDs, kept off GitHub (see sample_lists_template.R)
if (file.exists(SAMPLE_LISTS)) source(SAMPLE_LISTS) else {
  warning("sample_lists.R not found in DATA_DIR - no samples excluded")
  WGS_EXCLUDE <- WGS_NO_CLIN <- WGS_PAIRED_NO_FACETS <- WGS_TUMOUR_ONLY <- WGS_FLAGGED <- WGS_DROPPED <- WGS_MIXUP_SAMPLES <- character(0)
  WGS_PAIR_OVERRIDE <- setNames(character(0), character(0))
}
CUTOFF  <- 0.9          # same-person threshold drawn on the pairs plot

# ---- what was actually done (edit if anything changes) -------------------------------------
# tumours analysed against a blood with a different label
PAIR_OVERRIDE <- WGS_PAIR_OVERRIDE
# tumours run without a blood
TUMOUR_ONLY   <- WGS_TUMOUR_ONLY
# status shown on the pairs plot
EXCLUDED <- WGS_EXCLUDE
FLAGGED  <- WGS_FLAGGED
DROPPED  <- WGS_DROPPED
# samples shown in the mix-up heatmap (any not in the file are skipped with a message)
MIXUP_SAMPLES <- WGS_MIXUP_SAMPLES

set.seed(1)   # fixed label placement (ggrepel), so the IBS plot is the same every run
TXT <- "#03344F"; OK <- "#2166AC"; WARN <- "#E6AB02"; BAD <- "#B2182B"; GREY <- "grey75"; FONT <- "serif"
th <- theme_minimal(base_size = 11, base_family = FONT) +
  theme(text = element_text(colour = TXT), axis.text = element_text(colour = TXT),
        plot.title = element_text(face = "bold"))

# ---- read --------------------------------------------------------------------------------
p <- fread(IN_FILE); setnames(p, 1, "sample_a")
clean <- function(x) sub("\\.final$", "", x)       # "T_99E012.final" -> "T_99E012"
p[, `:=`(a = clean(sample_a), b = clean(sample_b))]
pid <- function(x) sub("^[TB]_", "", x)
rel <- function(x, y) { r <- p[(a == x & b == y) | (a == y & b == x), relatedness]; if (length(r)) r[1] else NA_real_ }
samples <- unique(c(p$a, p$b))

# ---- 1. tumour vs the blood it was analysed with -------------------------------------------
tum <- samples[grepl("^T_", samples)]
A <- rbindlist(lapply(tum, function(t) {
  pt <- pid(t)
  if (pt %in% TUMOUR_ONLY) return(NULL)
  nb <- if (pt %in% names(PAIR_OVERRIDE)) PAIR_OVERRIDE[[pt]] else paste0("B_", pt)
  if (!nb %in% samples) return(NULL)
  data.table(patient = pt, blood = nb, relatedness = rel(t, nb))
}))
A[, status := fifelse(patient %in% DROPPED, "Dropped before analysis",
               fifelse(patient %in% EXCLUDED, "Excluded after analysis",
               fifelse(patient %in% FLAGGED, "Kept, flagged (contamination)", "Pass")))]
A[relatedness < CUTOFF & status == "Pass", status := "Below cut-off"]
A[, lab := fifelse(blood != paste0("B_", patient), paste0(patient, " (vs ", blood, ")"), patient)]
A <- A[order(relatedness, decreasing = TRUE)][, lab := factor(lab, rev(lab))]
cols <- c(Pass = OK, `Kept, flagged (contamination)` = WARN, `Excluded after analysis` = BAD,
          `Dropped before analysis` = "grey45", `Below cut-off` = BAD)

figA <- ggplot(A, aes(relatedness, lab, colour = status)) +
  geom_vline(xintercept = CUTOFF, linetype = "dashed", colour = "grey50") +
  geom_segment(aes(x = 0, xend = relatedness, yend = lab), linewidth = 0.4) +
  geom_point(size = 2.2) +
  scale_colour_manual(NULL, values = cols, breaks = names(cols)) +
  scale_x_continuous("Relatedness (tumour vs analysed blood)", limits = c(min(0, A$relatedness, na.rm = TRUE), 1.05), breaks = seq(0, 1, .25)) +
  labs(y = NULL, title = "Tumour vs matched blood") +
  th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 7),
             legend.position = "bottom", legend.direction = "vertical")
ggsave(file.path(OUT_DIR, "somalier_pairs.png"), figA, width = 14, height = max(10, 0.32 * nrow(A) + 4),
       units = "cm", dpi = 600, bg = "white")

# ---- 2. mix-up heatmap -------------------------------------------------------------------------
ms <- MIXUP_SAMPLES[MIXUP_SAMPLES %in% samples]
miss <- setdiff(MIXUP_SAMPLES, ms)
if (length(miss)) message("Not in somalier file (left off heatmap): ", paste(miss, collapse = ", "))
H <- CJ(x = ms, y = ms, sorted = FALSE)
H[, r := mapply(function(i, j) if (i == j) NA_real_ else rel(i, j), x, y)]
H[, `:=`(x = factor(x, ms), y = factor(y, rev(ms)))]
figB <- ggplot(H, aes(x, y, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(data = H[!is.na(r) & r >= 0.3], aes(label = sprintf("%.2f", r)),
            size = 2.6, family = FONT, colour = "white") +
  scale_fill_gradient("Relatedness", low = "#F2F2F2", high = TXT, limits = c(0, 1), na.value = "white") +
  labs(x = NULL, y = NULL, title = "Samples involved in mix-ups") +
  coord_fixed() + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(OUT_DIR, "somalier_mixups.png"), figB, width = 17, height = 16, units = "cm", dpi = 600, bg = "white")

# ---- 3. all-vs-all IBS (backup) ---------------------------------------------------------------
p[, same := pid(a) == pid(b)]
# >= 0.5 between different patients = real match or heavy mix; 0.3-0.5 = the "contamination stripe"
# (a contaminated sample looks weakly related to everyone, so it is not a specific match)
p[, kind := fifelse(same & relatedness >= CUTOFF, "Same patient",
            fifelse(same, "Same label, NOT matching",
            fifelse(relatedness >= 0.5 & (grepl("^B_", a) | grepl("^B_", b)), "Unexpected match / mix",
            fifelse(relatedness >= 0.3 & grepl("^T_", a) & grepl("^T_", b) & ibs0 < 250, "Two contaminated tumours",
            fifelse(relatedness >= 0.3, "Contaminated sample vs others", "Different patients")))))]
# a real mix needs a match to someone's clean BLOOD; two contaminated tumours look alike just because
# both are "muddy" (lots of fake heterozygous sites), not because they share a person
p[, kind := factor(kind, c("Different patients", "Contaminated sample vs others", "Two contaminated tumours",
                           "Same patient", "Same label, NOT matching", "Unexpected match / mix"))]
figC <- ggplot(p[order(kind)], aes(ibs0, ibs2, colour = kind)) +
  geom_point(size = 1.4, alpha = 0.8) +
  geom_text_repel(data = p[kind %in% c("Same label, NOT matching", "Unexpected match / mix", "Two contaminated tumours")],
                  aes(label = paste(a, "vs", b)), size = 2.3, family = FONT, max.overlaps = 40,
                  min.segment.length = 0, show.legend = FALSE) +
  scale_colour_manual(NULL, values = c(`Different patients` = GREY, `Contaminated sample vs others` = "#BFA6C9", `Two contaminated tumours` = "#7B5A8C", `Same patient` = OK,
                                       `Same label, NOT matching` = BAD, `Unexpected match / mix` = WARN)) +
  labs(x = "IBS0 (sites sharing no allele)", y = "IBS2 (sites sharing both alleles)",
       title = "All sample pairs") + th + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))
ggsave(file.path(OUT_DIR, "somalier_ibs.png"), figC, width = 20, height = 15, units = "cm", dpi = 600, bg = "white")

# ---- table of every flagged comparison ----------------------------------------------------------
tab <- p[kind %in% c("Same label, NOT matching", "Unexpected match / mix"),
         .(sample_a = a, sample_b = b, relatedness = round(relatedness, 3), ibs0, ibs2, kind)][order(-relatedness)]
fwrite(tab, file.path(OUT_DIR, "somalier_mixups_table.csv"))
cat("\nFlagged comparisons (also in somalier_mixups_table.csv):\n"); print(tab)
cat("\nPairs below cut-off on the pairs plot:\n"); print(A[relatedness < CUTOFF])
cat("\nSaved to", OUT_DIR, ": somalier_pairs.png, somalier_mixups.png, somalier_ibs.png, somalier_mixups_table.csv\n")
