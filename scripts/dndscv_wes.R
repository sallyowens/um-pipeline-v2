#!/usr/bin/env Rscript
# dNdScv on the WES cohort, run two ways so the results can be compared:
#   A) matched pairs only (main result, same as WGS)
#   B) all tumours: pairs + tumour-only (supporting result; tumour-only calls can include
#      rare inherited variants, so they get a stricter filter: absent from gnomAD, VAF >= 0.10)
# Tumours to leave out (sample issues) are read from $PIPE_DIR/config/exclude_<PLATFORM>.txt
# (one ID per line, '#' comments allowed; git-ignored because it holds patient IDs).
# Hypermutated tumours (from tmb_vaf10.tsv) are left out of both runs.
#
# Usage (on MeluXina, um_v2_r environment):
#   Rscript dndscv_wes.R <cohort.maf> <tmb_vaf10.tsv> <RefCDS.rda> <out_dir>
suppressPackageStartupMessages({ library(dndscv); library(data.table) })
a <- commandArgs(TRUE)
maf_f <- a[1]; tmb_f <- a[2]; refcds <- a[3]; out <- a[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ex_f <- file.path(Sys.getenv("PIPE_DIR", "."), "config", paste0("exclude_", Sys.getenv("PLATFORM", "wes"), ".txt"))
EXCLUDE <- if (file.exists(ex_f)) trimws(sub("#.*", "", readLines(ex_f))) else character(0)
EXCLUDE <- EXCLUDE[nzchar(EXCLUDE)]
if (!file.exists(ex_f)) cat("note:", ex_f, "not found - no sample exclusions applied\n")
MIN_VAF_TUMOUR_ONLY <- 0.10

maf <- fread(maf_f, sep = "\t", quote = "", colClasses = list(character = "patient"))
maf <- maf[!patient %in% EXCLUDE]
hyper <- fread(tmb_f, colClasses = list(character = "patient"))[hypermutated == "yes", patient]
cat("excluded (sample issues):", paste(EXCLUDE, collapse = ", "), "\n")
cat("excluded (hypermutated):", if (length(hyper)) paste(hyper, collapse = ", ") else "none", "\n")
maf <- maf[!patient %in% hyper]
if ("callers" %in% names(maf)) maf <- maf[callers != "mutect2_only"]   # consensus calls only

# gnomAD columns written by VEP/vcf2maf (whichever are present)
gcols <- grep("^gnomAD.*AF$", names(maf), value = TRUE)
cat("gnomAD columns used for the tumour-only filter:", if (length(gcols)) paste(gcols, collapse = ", ") else "NONE FOUND", "\n")
gaf <- function(x) { v <- suppressWarnings(as.numeric(x)); !is.na(v) & v > 0 }
in_gnomad <- rep(FALSE, nrow(maf))
if (length(gcols)) in_gnomad <- maf[, Reduce(`|`, lapply(.SD, gaf)), .SDcols = gcols]
maf[, in_gnomad := in_gnomad]

run <- function(m, label) {
  muts <- unique(m[, .(sampleID = patient, chr = sub("^chr", "", Chromosome), pos = Start_Position,
                       ref = Reference_Allele, mut = Tumor_Seq_Allele2)])
  cat("\n=====", label, ":", nrow(muts), "mutations from", uniqueN(muts$sampleID), "tumours =====\n")
  res <- tryCatch(dndscv(muts, refdb = refcds),
                  error = function(e) { message("default covariates failed; retrying cv = NULL"); dndscv(muts, refdb = refcds, cv = NULL) })
  sel <- as.data.table(res$sel_cv)
  tag <- gsub("[^a-z]+", "_", tolower(label))
  fwrite(sel, file.path(out, paste0("dndscv_", tag, "_all_genes.tsv")), sep = "\t")
  sig <- sel[qglobal_cv < 0.1, .(gene_name, n_syn, n_mis, n_non, n_spl, n_ind, qglobal_cv = signif(qglobal_cv, 2))]
  fwrite(sig, file.path(out, paste0("dndscv_", tag, "_significant_q0.1.tsv")), sep = "\t")
  print(sig)
  invisible(sig)
}

a_sig <- run(maf[mode == "paired"], "A paired only")
b_maf <- rbind(maf[mode == "paired"],
               maf[mode == "tumour_only" & !in_gnomad & VAF >= MIN_VAF_TUMOUR_ONLY])
b_sig <- run(b_maf, "B all tumours")

cat("\n===== Comparison =====\n")
cat("Significant in both:          ", paste(intersect(a_sig$gene_name, b_sig$gene_name), collapse = ", "), "\n")
cat("Only with tumour-only added:  ", paste(setdiff(b_sig$gene_name, a_sig$gene_name), collapse = ", "), "\n")
cat("Only in pairs:                ", paste(setdiff(a_sig$gene_name, b_sig$gene_name), collapse = ", "), "\n")
cat("\nGenes appearing only when tumour-only samples are added need checking before they are reported:",
    "\nlong genes (TTN, MUC16, OBSCN...) or genes with mostly missense and no truncating calls are usually",
    "\ninherited variants or artefacts, not drivers.\n")
