#!/usr/bin/env Rscript
# Arm-level copy-number calls for the whole cohort (FACETS first, CNVkit fallback).
# Rscript cn_arm_calls.R <out_root> <mono3_frac> <partial_min> <gain8q_frac> <arm_frac> <subclonal_ratio> [fish.tsv]
#
# Rules (agreed draft - change the numbers in config.sh, not here):
#   baseline copy number = 4 if FACETS ploidy >= 3.2 (genome doubled), else 2
#   loss = tcn < baseline ; gain = tcn > baseline ; CN-LOH = tcn >= baseline and lcn == 0
#   fractions are length-weighted over the region
#   monosomy 3  : loss over >= mono3_frac of chr3
#   isodisomy 3 : CN-LOH over >= mono3_frac of chr3
#   chr3 loss/LOH (prognostic group) = monosomy 3, isodisomy 3, or loss+LOH together >= mono3_frac
#   partial 3   : loss/LOH over partial_min .. mono3_frac
#   8q gain     : gain over >= gain8q_frac of 8q ; 1p loss / 6p gain : >= arm_frac of the arm
#   subclonal   : mean FACETS cellular fraction of the altered segments < subclonal_ratio x purity
#   category 1 = no chr3 loss/LOH, no 8q gain ; 2 = no chr3 loss/LOH, 8q gain
#            3 = chr3 loss/LOH, no 8q gain    ; 4 = chr3 loss/LOH, 8q gain
# fish.tsv (optional): patient, fish_chr3 (monosomy/disomy), fish_8q (gain/normal) -> concordance + kappa,
#   plus (a) a like-for-like chr3 comparison (FISH counts copies, so it cannot see isodisomy 3 ->
#   compare FISH monosomy with WGS copy LOSS only), (b) a threshold sensitivity table, and
#   (c) the discordant cases with purity / subclonal flags for review.
# fish_probes.tsv (optional): probe, chrom, start, end, measures (chr3|8q) -> copy number AT the
#   probe locus instead of across the arm (FISH only sees the probe's locus).
suppressPackageStartupMessages({ library(data.table) })
a <- commandArgs(TRUE)
root <- a[1]; th <- as.numeric(a[2:6]); names(th) <- c("mono3", "partial", "gain8q", "arm", "subcl")
fish_file <- if (length(a) >= 7) a[7] else NA
probe_file <- if (length(a) >= 8) a[8] else NA

# GRCh38 arm coordinates (UCSC hg38 cytoBand acen bands)
regions <- data.table(
  region = c("chr3", "8q", "1p", "6p"),
  chrom  = c(3, 8, 1, 6),
  start  = c(1, 47200000, 1, 1),
  end    = c(198295559, 145138636, 121700000, 58500000))

overlap_frac <- function(seg, r, cond) {
  s <- seg[chrom == r$chrom & end > r$start & start < r$end]
  if (!nrow(s)) return(NA_real_)
  len <- pmin(s$end, r$end) - pmax(s$start, r$start)
  sum(len[cond(s)], na.rm = TRUE) / sum(len)
}
mean_cf <- function(seg, r, cond) {
  s <- seg[chrom == r$chrom & end > r$start & start < r$end]
  s <- s[cond(s)]
  if (!nrow(s) || all(is.na(s$cf))) return(NA_real_)
  len <- pmin(s$end, r$end) - pmax(s$start, r$start)
  weighted.mean(s$cf, len, na.rm = TRUE)
}

call_sample <- function(seg, purity, ploidy, source) {
  base <- if (!is.na(ploidy) && ploidy >= 3.2) 4 else 2
  loss  <- function(s) s$tcn < base
  gain  <- function(s) s$tcn > base
  cnloh <- function(s) !is.na(s$lcn) & s$tcn >= base & s$lcn == 0
  lol   <- function(s) loss(s) | cnloh(s)
  r3 <- regions[region == "chr3"]; r8 <- regions[region == "8q"]
  f_loss3 <- overlap_frac(seg, r3, loss); f_loh3 <- overlap_frac(seg, r3, cnloh)
  f_lol3  <- overlap_frac(seg, r3, lol);  f_gain8 <- overlap_frac(seg, r8, gain)
  chr3 <- if (is.na(f_lol3)) NA_character_ else
          if (f_loss3 >= th["mono3"]) "monosomy3" else
          if (f_loh3  >= th["mono3"]) "isodisomy3" else
          if (f_lol3  >= th["mono3"]) "loss_LOH_mixed" else
          if (f_lol3  >= th["partial"]) "partial3" else "disomy3"
  chr3_lol <- chr3 %in% c("monosomy3", "isodisomy3", "loss_LOH_mixed")
  g8 <- !is.na(f_gain8) && f_gain8 >= th["gain8q"]
  sub <- function(r, cond) { cf <- mean_cf(seg, r, cond)
    !is.na(cf) && !is.na(purity) && cf < th["subcl"] * purity }
  data.table(
    source = source, purity = purity, ploidy = ploidy, baseline_cn = base,
    chr3_frac_loss = round(f_loss3, 3), chr3_frac_cnloh = round(f_loh3, 3), chr3_frac_loss_or_loh = round(f_lol3, 3),
    chr3_status = chr3, chr3_loss_or_LOH = chr3_lol,
    chr3_subclonal = chr3_lol && sub(r3, lol),
    q8_frac_gain = round(f_gain8, 3), q8_gain = g8, q8_subclonal = g8 && sub(r8, gain),
    p1_loss = isTRUE(overlap_frac(seg, regions[region == "1p"], loss) >= th["arm"]),
    p6_gain = isTRUE(overlap_frac(seg, regions[region == "6p"], gain) >= th["arm"]),
    category = if (is.na(chr3)) NA_integer_ else 1L + as.integer(g8) + 2L * as.integer(chr3_lol),
    review = paste(c(if (identical(chr3, "partial3")) "partial_chr3",
                     if (source == "cnvkit") "no_FACETS_fit_LOH_not_assessed",
                     if (!is.na(purity) && purity < 0.3) "low_purity"), collapse = ";"))
}

out <- list(); segs <- list()
fits <- list.files(file.path(root, "facets"), "\\.fit\\.tsv$", full.names = TRUE)
for (f in fits) {
  s <- sub("\\.fit\\.tsv$", "", basename(f)); fit <- fread(f)
  if (is.na(fit$purity)) next                       # FACETS could not fit -> CNVkit fallback below
  seg <- fread(file.path(root, "facets", paste0(s, ".cncf.tsv")))
  seg <- seg[, .(chrom, start, end, tcn = tcn.em, lcn = lcn.em, cf = cf.em)]
  out[[s]] <- cbind(sample = s, call_sample(seg, fit$purity, fit$ploidy, "facets"))
  segs[[s]] <- list(seg = seg, purity = fit$purity, ploidy = fit$ploidy, source = "facets")
}
for (f in list.files(file.path(root, "cnvkit", "out"), "\\.call\\.cns$", full.names = TRUE)) {
  s <- sub("\\.call\\.cns$", "", basename(f))
  if (s %in% names(out)) next
  seg <- fread(f)[, .(chrom = suppressWarnings(as.integer(sub("^chr", "", chromosome))),
                      start, end, tcn = cn, lcn = NA_real_, cf = NA_real_)][!is.na(chrom)]
  out[[s]] <- cbind(sample = s, call_sample(seg, NA_real_, NA_real_, "cnvkit"))
  segs[[s]] <- list(seg = seg, purity = NA_real_, ploidy = NA_real_, source = "cnvkit")
}
res <- rbindlist(out)
fwrite(res, file.path(root, "cn_arm_calls.tsv"), sep = "\t")
cat("samples:", nrow(res), "\n"); print(res[, .N, by = .(source, chr3_status)])
print(res[, .N, by = category][order(category)])

if (!is.na(fish_file) && file.exists(fish_file)) {
  fish <- fread(fish_file)[, .(patient = as.character(patient), fish_chr3, fish_8q)]
  pat <- function(x) sub("\\.final$", "", sub("^T_", "", x))
  kappa <- function(x, y) { t <- table(factor(x, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE)))
    n <- sum(t); po <- sum(diag(t)) / n; pe <- sum(rowSums(t) * colSums(t)) / n^2
    c(n = n, agreement = round(po, 3), kappa = round((po - pe) / (1 - pe), 2)) }
  compare <- function(r) {
    m <- merge(r[, patient := pat(sample)], fish, by = "patient")
    m3 <- m[!is.na(fish_chr3) & fish_chr3 != "" & !is.na(chr3_status)]
    m8 <- m[!is.na(fish_8q) & fish_8q != "" & !is.na(q8_gain)]
    rbind(chr3_loss_or_LOH = m3[, kappa(chr3_loss_or_LOH, fish_chr3 == "monosomy")],
          chr3_copy_loss_only = m3[, kappa(chr3_status == "monosomy3", fish_chr3 == "monosomy")],
          q8_gain = m8[, kappa(q8_gain, fish_8q == "gain")])
  }
  conc <- compare(copy(res)); print(conc)
  fwrite(data.table(test = rownames(conc), conc), file.path(root, "fish_concordance.tsv"), sep = "\t")

  # (b) sensitivity: how much does concordance depend on the thresholds?  (report, don't pick the best)
  th0 <- th; sens <- list()
  for (m3 in seq(0.3, 0.9, 0.1)) for (g8 in c(0.3, 0.5, 0.7)) {
    th["mono3"] <- m3; th["gain8q"] <- g8
    r <- rbindlist(lapply(names(segs), function(s) cbind(sample = s,
           call_sample(segs[[s]]$seg, segs[[s]]$purity, segs[[s]]$ploidy, segs[[s]]$source))))
    k <- compare(r)
    sens[[length(sens) + 1]] <- data.table(chr3_frac = m3, q8_frac = g8,
      kappa_chr3_lossLOH = k["chr3_loss_or_LOH", "kappa"], kappa_chr3_lossonly = k["chr3_copy_loss_only", "kappa"],
      kappa_8q = k["q8_gain", "kappa"])
  }
  th <- th0
  fwrite(rbindlist(sens), file.path(root, "fish_threshold_sensitivity.tsv"), sep = "\t")

  # (c) discordant cases with the things that usually explain them
  m <- merge(copy(res)[, patient := pat(sample)], fish, by = "patient")
  disc <- m[(fish_chr3 %in% c("monosomy", "disomy") & chr3_loss_or_LOH != (fish_chr3 == "monosomy")) |
            (fish_8q %in% c("gain", "normal") & q8_gain != (fish_8q == "gain")),
            .(patient, fish_chr3, chr3_status, chr3_frac_loss, chr3_frac_cnloh, fish_8q, q8_gain, q8_frac_gain,
              purity, ploidy, chr3_subclonal, q8_subclonal, source, review)]
  fwrite(disc, file.path(root, "fish_discordant.tsv"), sep = "\t")
  cat("discordant with FISH:", nrow(disc), "-> fish_discordant.tsv (check purity, subclonal, isodisomy, partial)\n")

  # (d) probe-locus copy number
  if (!is.na(probe_file) && file.exists(probe_file)) {
    probes <- fread(probe_file)
    pc <- rbindlist(lapply(names(segs), function(s) {
      x <- segs[[s]]; base <- if (!is.na(x$ploidy) && x$ploidy >= 3.2) 4 else 2
      rbindlist(lapply(seq_len(nrow(probes)), function(i) {
        p <- probes[i]; mid <- (p$start + p$end) / 2
        g <- x$seg[chrom == p$chrom & start <= mid & end >= mid]
        data.table(sample = s, probe = p$probe, measures = p$measures,
                   tcn = if (nrow(g)) g$tcn[1] else NA_real_, lcn = if (nrow(g)) g$lcn[1] else NA_real_, baseline = base)
      }))
    }))
    pc[, call := fifelse(is.na(tcn), NA_character_, fifelse(tcn < baseline, "loss", fifelse(tcn > baseline, "gain", "neutral")))]
    fwrite(pc, file.path(root, "fish_probe_calls.tsv"), sep = "\t")
    pm <- merge(pc[, patient := pat(sample)], fish, by = "patient")
    k3 <- pm[measures == "chr3" & fish_chr3 %in% c("monosomy", "disomy") & !is.na(call), kappa(call == "loss", fish_chr3 == "monosomy")]
    k8 <- pm[measures == "8q" & fish_8q %in% c("gain", "normal") & !is.na(call), kappa(call == "gain", fish_8q == "gain")]
    pk <- rbind(chr3_probe = k3, q8_probe = k8); print(pk)
    fwrite(data.table(test = rownames(pk), pk), file.path(root, "fish_probe_concordance.tsv"), sep = "\t")
  }
}
