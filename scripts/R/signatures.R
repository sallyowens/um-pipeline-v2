#!/usr/bin/env Rscript
# SBS96 profiles + strict refit to COSMIC v3.2, and CpG>TpG fraction (MBD4-deficiency marker).
# Rscript signatures.R <final_vcf_dir> <samples.tsv> <tmb.tsv|NA> <out_dir>
suppressPackageStartupMessages({
  library(MutationalPatterns); library(BSgenome.Hsapiens.UCSC.hg38); library(data.table); library(ggplot2)
})
a <- commandArgs(TRUE); vdir <- a[1]; ss <- a[2]; tmbf <- a[3]; out <- a[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ref <- "BSgenome.Hsapiens.UCSC.hg38"

sheet <- fread(ss, header = FALSE, skip = 1)[V4 == "paired"]
use_cons <- Sys.getenv("USE_CONSENSUS", "1") == "1"
files <- file.path(vdir, paste0(sheet$V1, ".pass.norm.vcf.gz"))
if (use_cons) {   # Mutect2 + Strelka2 consensus where available
  cons <- file.path(vdir, paste0(sheet$V1, ".consensus.vcf.gz"))
  files <- ifelse(file.exists(cons), cons, files)
}
keep <- file.exists(files); files <- files[keep]; ids <- sheet$V1[keep]
grl <- read_vcfs_as_granges(files, ids, ref, type = "snv")
mm  <- mut_matrix(grl, ref)
fwrite(data.table(context = rownames(mm), mm), file.path(out, "sbs96_matrix.tsv"), sep = "\t")

sigs <- get_known_signatures(muttype = "snv", source = "COSMIC_v3.2", genome = "GRCh38")
fit  <- fit_to_signatures_strict(mm, sigs, max_delta = 0.004)
contrib <- fit$fit_res$contribution
rel <- sweep(contrib, 2, pmax(colSums(contrib), 1), "/")

cpg <- colSums(mm[grepl("\\[C>T\\]G$", rownames(mm)), , drop = FALSE]) / pmax(colSums(mm), 1)
summ <- data.table(patient = colnames(mm), n_snv = colSums(mm), CpG_CtoT_fraction = round(cpg, 3),
                   top_signature = rownames(rel)[apply(rel, 2, which.max)],
                   top_fraction = round(apply(rel, 2, max), 2),
                   reliable = colSums(mm) >= 50)
if (!is.na(tmbf) && file.exists(tmbf)) summ <- merge(summ, fread(tmbf)[, .(patient, TMB_coding, hypermutated)], by = "patient", all.x = TRUE)
fwrite(summ, file.path(out, "signature_summary.tsv"), sep = "\t")
fwrite(data.table(signature = rownames(rel), round(rel, 3)), file.path(out, "signature_contributions.tsv"), sep = "\t")

pdf(file.path(out, "signatures.pdf"), width = 12, height = 6)
print(plot_contribution(contrib[rowSums(contrib) > 0, , drop = FALSE], mode = "relative"))
hm_flag <- if ("hypermutated" %in% names(summ)) summ$hypermutated %in% "yes" else FALSE
hm <- summ[(CpG_CtoT_fraction > 0.5 | hm_flag) & reliable, patient]
if (length(hm)) print(plot_96_profile(mm[, hm, drop = FALSE]))
dev.off()
print(summ[order(-n_snv)])
