#!/usr/bin/env Rscript
# dNdScv on matched pairs, hypermutated tumours excluded (listed in tmb.tsv).
# Rscript dndscv_run.R <cohort.maf>[,<other.maf>] <tmb.tsv>[,<other_tmb.tsv>] <RefCDS.rda> <out_dir>
# Several MAFs/TMB tables (comma-separated) let you run WGS + WES matched pairs together.
suppressPackageStartupMessages({ library(dndscv); library(data.table) })
a <- commandArgs(TRUE)
mafs <- strsplit(a[1], ",")[[1]]; tmbs <- strsplit(a[2], ",")[[1]]; refcds <- a[3]; out <- a[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

maf <- rbindlist(lapply(mafs, fread, sep = "\t", quote = ""), fill = TRUE)[mode == "paired"]
tmb <- rbindlist(lapply(tmbs, fread))
hyper <- tmb[hypermutated == "yes", patient]
cat("excluding hypermutated:", if (length(hyper)) paste(hyper, collapse = ", ") else "none", "\n")
maf <- maf[!patient %in% hyper]
if ("callers" %in% names(maf) && Sys.getenv("USE_CONSENSUS", "1") == "1") {
  cat("consensus calls only (Mutect2 + Strelka2); tumours without Strelka2 keep all calls\n")
  maf <- maf[callers != "mutect2_only"]
}

muts <- unique(maf[, .(sampleID = patient, chr = sub("^chr", "", Chromosome), pos = Start_Position,
                       ref = Reference_Allele, mut = Tumor_Seq_Allele2)])
cat(nrow(muts), "mutations from", uniqueN(muts$sampleID), "tumours\n")

res <- tryCatch(dndscv(muts, refdb = refcds),
                error = function(e) { message("default covariates failed (", conditionMessage(e), "); retrying cv = NULL")
                                      dndscv(muts, refdb = refcds, cv = NULL) })
sel <- as.data.table(res$sel_cv)
fwrite(sel, file.path(out, "dndscv_sel_cv.tsv"), sep = "\t")
fwrite(as.data.table(res$globaldnds, keep.rownames = "type"), file.path(out, "dndscv_global.tsv"), sep = "\t")
sig <- sel[qglobal_cv < 0.1]
fwrite(sig, file.path(out, "dndscv_significant_q0.1.tsv"), sep = "\t")
print(sig[, .(gene_name, n_syn, n_mis, n_non, n_spl, n_ind, qglobal_cv)])
cat("\nNote: HLA genes / very long genes appearing here are usually mapping artefacts - check in IGV.\n")
