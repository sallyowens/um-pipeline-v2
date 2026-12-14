#!/usr/bin/env Rscript
# MFS (primary) and OS (secondary) by genomic group, WGS + WES pooled, stratified by platform.
# Rscript survival.R <clinical.tsv> <cn_arm_calls.tsv[,..]> <cohort.maf[,..]> <out_dir> [covariate]
#   clinical.tsv: see config/clinical_template.tsv (patient IDs WITHOUT T_/B_ prefix;
#                 mfs_event 1 = metastasis, os_event 1 = death; time in months)
#   covariate   : one adjustment variable for Cox, e.g. tumour_size_mm (default none)
# Groups: chr3 loss/LOH, CN category 1-4, BSE class (BAP1 / SF3B1 / EIF1AX / none).
# Positive control: chr3 loss/LOH should give shorter MFS. If it doesn't, check the data first.
suppressPackageStartupMessages({ library(survival); library(data.table) })
a <- commandArgs(TRUE)
clin <- fread(a[1]); cnf <- strsplit(a[2], ",")[[1]]; maff <- strsplit(a[3], ",")[[1]]
out <- a[4]; covar <- if (length(a) >= 5) a[5] else NA
dir.create(out, showWarnings = FALSE, recursive = TRUE)
clin[, patient := as.character(patient)]

cn <- rbindlist(lapply(cnf, fread), fill = TRUE)
cn[, patient := sub("\\.final$", "", sub("^T_", "", sample))]
cn <- cn[, .(patient, chr3_loss_or_LOH, q8_gain, category = factor(category))]

maf <- rbindlist(lapply(maff, fread, sep = "\t", quote = ""), fill = TRUE)
codon <- function(h) suppressWarnings(as.integer(sub("^p\\.\\D+(\\d+).*$", "\\1", h)))
silent <- c("Silent", "Intron", "3'UTR", "5'UTR", "IGR", "RNA", "3'Flank", "5'Flank", "Splice_Region")
maf <- maf[!Variant_Classification %in% silent]
bap1  <- unique(maf[Hugo_Symbol == "BAP1", patient])
sf3b1 <- unique(maf[Hugo_Symbol %in% c("SF3B1", "SRSF2") & Variant_Classification == "Missense_Mutation" &
                    codon(HGVSp_Short) %in% c(625, 666, 700, 95), patient])
eif   <- unique(maf[Hugo_Symbol == "EIF1AX" & codon(HGVSp_Short) <= 20, patient])
drv <- data.table(patient = unique(maf$patient))
drv[, bse := fifelse(patient %in% bap1, "BAP1", fifelse(patient %in% sf3b1, "SF3B1", fifelse(patient %in% eif, "EIF1AX", "none")))]
drv[, bse_multiple := (patient %in% bap1) + (patient %in% sf3b1) + (patient %in% eif) > 1]

d <- merge(clin, cn, by = "patient", all.x = TRUE)
d <- merge(d, drv, by = "patient", all.x = TRUE)
d[, bse := factor(bse, c("EIF1AX", "SF3B1", "BAP1", "none"))]
fwrite(d, file.path(out, "analysis_table.tsv"), sep = "\t")
cat("patients with clinical data:", nrow(d), "| with CN:", d[!is.na(chr3_loss_or_LOH), .N],
    "| with mutations:", d[!is.na(bse), .N], "| BSE multiple:", d[bse_multiple == TRUE, .N], "\n")

endpoints <- list(MFS = c("mfs_months", "mfs_event"), OS = c("os_months", "os_event"))
groups <- c("chr3_loss_or_LOH", "category", "bse")
res <- list()
pdf(file.path(out, "km_curves.pdf"), width = 7, height = 6)
for (ep in names(endpoints)) for (g in groups) {
  tt <- endpoints[[ep]][1]; ev <- endpoints[[ep]][2]
  x <- d[!is.na(get(g)) & !is.na(get(tt)) & !is.na(get(ev))]
  if (nrow(x) < 5 || uniqueN(x[[g]]) < 2) next
  f  <- as.formula(sprintf("Surv(%s, %s) ~ %s", tt, ev, g))
  km <- survfit(f, data = x)
  lr <- survdiff(f, data = x)
  p  <- pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE)
  plot(km, col = seq_along(km$strata), lwd = 2, xlab = "Months", ylab = paste(ep, "probability"),
       main = sprintf("%s by %s (log-rank p = %.3g, events = %d)", ep, g, p, sum(x[[ev]])))
  legend("bottomleft", names(km$strata), col = seq_along(km$strata), lwd = 2, bty = "n", cex = .8)
  strat <- if (uniqueN(x$platform) > 1) " + strata(platform)" else ""
  fc <- as.formula(sprintf("Surv(%s, %s) ~ %s%s", tt, ev, g, strat))
  cx <- coxph(fc, data = x); s <- summary(cx)$conf.int
  zph <- tryCatch(cox.zph(cx)$table[1, "p"], error = function(e) NA)
  res[[length(res) + 1]] <- data.table(endpoint = ep, group = g, term = rownames(s), n = cx$n, events = cx$nevent,
                                       HR = round(s[, 1], 2), lo95 = round(s[, 3], 2), hi95 = round(s[, 4], 2),
                                       logrank_p = signif(p, 3), PH_test_p = signif(zph, 3), adjusted_for = "platform strata")
  if (!is.na(covar) && covar %in% names(x)) {
    fa <- as.formula(sprintf("Surv(%s, %s) ~ %s + %s%s", tt, ev, g, covar, strat))
    ca <- coxph(fa, data = x); sa <- summary(ca)$conf.int
    res[[length(res) + 1]] <- data.table(endpoint = ep, group = g, term = rownames(sa), n = ca$n, events = ca$nevent,
                                         HR = round(sa[, 1], 2), lo95 = round(sa[, 3], 2), hi95 = round(sa[, 4], 2),
                                         logrank_p = NA, PH_test_p = NA, adjusted_for = paste("platform strata +", covar))
  }
}
dev.off()
tab <- rbindlist(res, fill = TRUE)
fwrite(tab, file.path(out, "cox_results.tsv"), sep = "\t")
print(tab)
cat("\nRule of thumb: ~10 events per Cox term. Fewer -> report KM/log-rank and treat HRs as exploratory.\n")
