#!/usr/bin/env Rscript
# FACETS on one snp-pileup file.
# Rscript facets_run.R <pileup.gz> <out_dir> <sample> <cval> <snp_nbhd>
# Writes: <sample>.cncf.tsv (segments with tcn.em/lcn.em/cf.em), <sample>.fit.tsv
#         (purity, ploidy, dipLogR, ...), <sample>.facets.png, <sample>.rds
suppressPackageStartupMessages(library(facets))
a <- commandArgs(TRUE)
pileup <- a[1]; out <- a[2]; s <- a[3]; cval <- as.numeric(a[4]); nbhd <- as.numeric(a[5])
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(1234)   # FACETS subsamples SNPs; fixed seed makes runs reproducible

rc  <- readSnpMatrix(pileup)
xx  <- preProcSample(rc, gbuild = "hg38", snp.nbhd = nbhd, cval = 25)
oo  <- procSample(xx, cval = cval, min.nhet = 15)
fit <- emcncf(oo)

cncf <- fit$cncf
cncf$sample <- s
write.table(cncf, file.path(out, paste0(s, ".cncf.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

summ <- data.frame(sample = s, purity = fit$purity, ploidy = fit$ploidy,
                   dipLogR = oo$dipLogR, n_segments = nrow(cncf),
                   flags = paste(oo$flags, collapse = ";"), cval = cval)
write.table(summ, file.path(out, paste0(s, ".fit.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

png(file.path(out, paste0(s, ".facets.png")), width = 1400, height = 1000, res = 120)
plotSample(x = oo, emfit = fit, sname = s)
dev.off()
png(file.path(out, paste0(s, ".spider.png")), width = 800, height = 800, res = 120)
logRlogORspider(oo$out, oo$dipLogR)
dev.off()
saveRDS(list(oo = oo, fit = fit), file.path(out, paste0(s, ".rds")))
cat(sprintf("%s purity=%.2f ploidy=%.2f segments=%d\n", s, fit$purity, fit$ploidy, nrow(cncf)))
