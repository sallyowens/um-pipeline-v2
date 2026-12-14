#!/usr/bin/env Rscript
# =====================================================================
# Recurrently mutated genes beyond the 5 UM drivers (run on MeluXina)
#
#   module load env/release/2023.1 2>/dev/null; conda activate um_v2_r
#   cd /project/home/p201492/um_v2/wgs
#   Rscript recurrent_genes.R cohort.maf tmb.tsv sample_lists.R
#
# Counts tumours with a protein-altering mutation in each gene, using the same filters as TMB:
# consensus calls (Mutect2 + Strelka2), VAF >= 0.10, contaminated/hypermutated tumours left out.
# Then pulls in the dNdScv result (if it has been run) - dNdScv is the proper test for
# "mutated more often than chance", because it corrects for gene length and mutation rate.
# Writes recurrent_genes.tsv and recurrent_genes_matrix.tsv (bring the matrix back to poster_data).
# =====================================================================
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
MAF <- if (length(a) >= 1) a[1] else "cohort.maf"
TMB <- if (length(a) >= 2) a[2] else "tmb.tsv"
SL <- if (length(a) >= 3) a[3] else "sample_lists.R"   # patient IDs, kept off GitHub
if (file.exists(SL)) source(SL) else { warning("no sample_lists.R - nothing excluded"); WGS_EXCLUDE <- character(0) }
EXCLUDE <- WGS_EXCLUDE            # contaminated / no tumour signal
MIN_TUMOURS <- 3
DRIVERS <- c("GNAQ", "GNA11", "BAP1", "SF3B1", "EIF1AX")
UM_SECONDARY <- c("PLCB4", "CYSLTR2", "SRSF2", "MBD4", "TP53", "PIK3CA", "BRAF", "NRAS", "KIT", "TERT", "CDKN2A")
NONSYN <- c("Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
            "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site")

maf <- fread(MAF, sep = "\t", quote = "")
tmb <- fread(TMB)
hyper <- tmb[hypermutated == "yes", patient]
cat("Left out: contaminated", paste(EXCLUDE, collapse = ", "), "| hypermutated", paste(hyper, collapse = ", "), "\n")

m <- maf[!patient %in% c(EXCLUDE, hyper) & Variant_Classification %in% NONSYN & as.numeric(VAF) >= 0.10]
m <- m[mode == "tumour_only" | callers != "mutect2_only"]     # consensus for pairs
n_tum <- uniqueN(maf[!patient %in% c(EXCLUDE, hyper), patient])
cat(nrow(m), "protein-altering mutations in", n_tum, "tumours\n")

rec <- m[, .(n_tumours = uniqueN(patient), tumours = paste(sort(unique(patient)), collapse = ","),
             changes = paste(head(unique(HGVSp_Short), 6), collapse = ","),
             median_VAF = round(median(as.numeric(VAF)), 2),
             tumour_only_calls = sum(mode == "tumour_only")), by = .(gene = Hugo_Symbol)]
rec[, type := fifelse(gene %in% DRIVERS, "UM driver", fifelse(gene %in% UM_SECONDARY, "known UM/melanoma gene", "other"))]

# dNdScv: look for its output anywhere under this folder
dn <- list.files(".", "dndscv_sel_cv.tsv", recursive = TRUE, full.names = TRUE)
if (length(dn)) {
  cat("dNdScv results:", dn[1], "\n")
  sel <- fread(dn[1])[, .(gene = gene_name, dndscv_q = signif(qglobal_cv, 2))]
  rec <- merge(rec, sel, by = "gene", all.x = TRUE)
  cat("\n== dNdScv significant (q < 0.1) ==\n"); print(sel[dndscv_q < 0.1][order(dndscv_q)])
} else cat("No dndscv_sel_cv.tsv found - run R/dndscv_run.R (see README) for the formal test.\n")

out <- rec[n_tumours >= MIN_TUMOURS | type != "other"][order(-n_tumours)]
cat(sprintf("\n== Genes mutated in >= %d tumours, plus known UM/melanoma genes ==\n", MIN_TUMOURS))
print(out[, !"tumours"], nrows = 200)
cat("\nNote: very long genes (TTN, MUC16, OBSCN, SYNE1, CSMD1, LRP1B, FAT ...) are often hit by chance;",
    "\n'tumour_only_calls' may be germline. Without a low dNdScv q, treat 'other' genes as passengers.\n")
fwrite(out, "recurrent_genes.tsv", sep = "\t")

# one row per tumour x recurrent non-driver gene (TRUE/FALSE), for the stats script
g <- out[type != "UM driver" & n_tumours >= MIN_TUMOURS, gene]
mat <- dcast(CJ(patient = unique(maf[!patient %in% c(EXCLUDE, hyper), patient]), gene = g)[
  , mutated := paste(patient, gene) %in% m[, paste(patient, Hugo_Symbol)]], patient ~ gene, value.var = "mutated")
fwrite(mat, "recurrent_genes_matrix.tsv", sep = "\t")
cat("\nWrote recurrent_genes.tsv and recurrent_genes_matrix.tsv\n")
