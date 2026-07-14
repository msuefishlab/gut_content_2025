#!/usr/bin/env Rscript
# =============================================================================
# Stage 1 -- Rarefaction depth: sweep, do not optimize (analysis_plan_v2.md 1)
#
#  1.1 Rarefy at three depths (1500 / 3000 / 6000); report samples retained AND
#      the composition of the DROPPED samples by waveform / region / creek.
#  1.2 Is depth confounded with the test axes? (dropped-ness vs waveform/region.)
#  1.3 Coverage: Good's coverage per sample + iNEXT coverage/richness at ASV and
#      family rank; fraction of each fish's diversity captured at the depth.
#  1.4 Estimand x depth table (built from these diagnostics).
#  1.5 Headline waveform R^2 at all three depths (moving materially IS the result).
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(iNEXT); library(dplyr); library(tidyr)})

STAGE <- "01_rarefaction_sweep"
open_log(STAGE)
set.seed(RERUN_SEED)
rr_log(sprintf("seed = %d ; sweep depths = %s", RERUN_SEED,
               paste(SWEEP_DEPTHS, collapse = ", ")))

meta <- load_canonical_meta()
raw <- list(PS1 = build_ps_raw(1, meta), PS2 = build_ps_raw(2, meta))

## ---- 1.1 / 1.2 dropout composition + depth confounding ----
rr_log("\n=== 1.1/1.2 Retention and dropout composition across depths ===")
dropout_rows <- list()
for (ps_name in names(raw)) {
  ps <- raw[[ps_name]]
  ss <- sample_sums(ps)
  sd <- as(sample_data(ps), "data.frame")
  for (d in SWEEP_DEPTHS) {
    dropped <- ss < d
    retained_n <- sum(!dropped)
    # composition of dropped samples
    comp <- function(var) {
      tb <- table(sd[[var]][dropped])
      if (length(tb) == 0) return("(none dropped)")
      paste(sprintf("%s=%d", names(tb), as.integer(tb)), collapse = "; ")
    }
    rr_log(sprintf("%s depth %d: retained %d / %d (dropped %d)",
                   ps_name, d, retained_n, nsamples(ps), sum(dropped)))
    rr_log(sprintf("    dropped by waveform: %s", comp("Waveform_Type")))
    rr_log(sprintf("    dropped by region2 : %s", comp("region2")))
    rr_log(sprintf("    dropped by creek   : %s", comp("creek")))
    dropout_rows[[paste(ps_name, d)]] <- data.frame(
      primerset = ps_name, depth = d,
      n_total = nsamples(ps), n_retained = retained_n, n_dropped = sum(dropped),
      dropped_BP = sum(dropped & sd$Waveform_Type == "BP", na.rm = TRUE),
      dropped_TP = sum(dropped & sd$Waveform_Type == "TP", na.rm = TRUE),
      dropped_North = sum(dropped & sd$region2 == "North", na.rm = TRUE),
      dropped_South = sum(dropped & sd$region2 == "South", na.rm = TRUE)
    )
  }
  # 1.2 formal confounding check: is depth associated with waveform/region?
  pk <- sd$pk_core
  if (sum(pk) > 5) {
    wf <- sd$Waveform_Type[pk]; rg <- sd$region2[pk]; dp <- ss[pk]
    kw_wf <- suppressWarnings(kruskal.test(dp, factor(wf))$p.value)
    kw_rg <- suppressWarnings(kruskal.test(dp, factor(rg))$p.value)
    rr_log(sprintf("%s depth-vs-axis (PK core): KW p depth~waveform=%.3g ; depth~region=%.3g",
                   ps_name, kw_wf, kw_rg))
    tag_finding(STAGE, sprintf("1.2-depth-confound-%s", ps_name),
                "verified-by-execution",
                sprintf("%s: read depth vs waveform p=%.3g, vs region p=%.3g (PK core). If small, a higher threshold is the biased choice.",
                        ps_name, kw_wf, kw_rg))
  }
}
dropout_tab <- do.call(rbind, dropout_rows)
write_table(dropout_tab, STAGE, "dropout_composition.csv")

## ---- 1.3 coverage diagnostics ----
rr_log("\n=== 1.3 Coverage diagnostics (Good's + iNEXT) ===")
cov_rows <- list()
for (ps_name in names(raw)) {
  ps <- raw[[ps_name]]
  # abundance list per sample (ASV rank) on the FULL (unrarefied) reads
  mat <- as(otu_table(ps), "matrix")
  if (!taxa_are_rows(ps)) mat <- t(mat)
  abund_list <- lapply(seq_len(ncol(mat)), function(j) {
    v <- mat[, j]; v[v > 0]
  })
  names(abund_list) <- colnames(mat)
  # Good's coverage per sample (exact)
  goods <- vapply(abund_list, goods_coverage, numeric(1))
  # iNEXT coverage (sample completeness SC) + richness at the sweep depths
  # nboot = 0 for speed; size-based estimation at each sweep depth.
  inx <- tryCatch(
    iNEXT::estimateD(abund_list, q = 0, datatype = "abundance",
                     base = "size", level = as.numeric(SWEEP_DEPTHS),
                     nboot = 0),
    error = function(e) { rr_log(sprintf("  iNEXT ASV failed: %s", e$message)); NULL })
  for (d in SWEEP_DEPTHS) {
    sc <- NA_real_; qd <- NA_real_
    if (!is.null(inx) && "m" %in% names(inx)) {
      sub <- inx[inx$m == d, , drop = FALSE]
      if (nrow(sub)) { sc <- median(sub$SC, na.rm = TRUE)
                       qd <- median(sub$qD, na.rm = TRUE) }
    }
    cov_rows[[paste(ps_name, d, "asv")]] <- data.frame(
      primerset = ps_name, rank = "ASV", depth = d,
      median_goods = round(median(goods, na.rm = TRUE), 4),
      median_iNEXT_SC = round(sc, 4),
      median_richness_at_depth = round(qd, 1))
  }
  rr_log(sprintf("%s ASV: median Good's coverage (full reads) = %.4f",
                 ps_name, median(goods, na.rm = TRUE)))

  # family rank coverage
  psf <- family_glom(ps)
  matf <- as(otu_table(psf), "matrix"); if (!taxa_are_rows(psf)) matf <- t(matf)
  fam_list <- lapply(seq_len(ncol(matf)), function(j) { v <- matf[, j]; v[v > 0] })
  goodsf <- vapply(fam_list, goods_coverage, numeric(1))
  for (d in SWEEP_DEPTHS) {
    cov_rows[[paste(ps_name, d, "family")]] <- data.frame(
      primerset = ps_name, rank = "Family", depth = d,
      median_goods = round(median(goodsf, na.rm = TRUE), 4),
      median_iNEXT_SC = NA_real_, median_richness_at_depth = NA_real_)
  }
  rr_log(sprintf("%s Family: median Good's coverage = %.4f",
                 ps_name, median(goodsf, na.rm = TRUE)))
}
cov_tab <- do.call(rbind, cov_rows)
write_table(cov_tab, STAGE, "coverage_diagnostics.csv")
tag_finding(STAGE, "1.3-coverage", "verified-by-execution",
            "Good's + iNEXT coverage written to coverage_diagnostics.csv (ASV & family, both primer sets, 3 depths).")

## ---- 1.4 estimand x depth table (interpretation guide) ----
estimand_tab <- data.frame(
  estimand = c("Bray-Curtis (abundance-weighted)", "Dominant prey / family composition",
               "Richness / Shannon", "Jaccard / ASV turnover"),
  depth_sensitivity = c("saturates early", "abundant end", "rare tail",
                        "singleton-weighted"),
  consequence = c("robust at modest depth", "robust",
                  "coverage-limited -- caveat", "needs abundance filtering (Stage 2)"))
write_table(estimand_tab, STAGE, "estimand_by_depth.csv")

## ---- 1.5 headline waveform R^2 at all three depths ----
rr_log("\n=== 1.5 Headline waveform R^2 across depths (family grain) ===")
headline_rows <- list()
for (d in SWEEP_DEPTHS) {
  for (ps_n in 1:2) {
    ps_name <- paste0("PS", ps_n)
    psr <- rarefy_to(raw[[ps_name]], d)
    psm <- pk_core_model_ps(psr, grain = "family")
    if (nsamples(psm) < 10 || ntaxa(psm) < 2) next
    dmat <- diet_dist(psm, "bray")
    md <- meta_df(psm)
    at <- tryCatch(
      marginal_adonis(dmat, md,
        "Waveform_Type + region2 + Sex + body_size + Parasite",
        nperm = 499, seed = RERUN_SEED),
      error = function(e) { rr_log(sprintf("  adonis failed %s d=%d: %s",
                                           ps_name, d, e$message)); NULL })
    if (is.null(at)) next
    wf <- at[at$term == "Waveform_Type", ]
    headline_rows[[paste(ps_name, d)]] <- data.frame(
      primerset = ps_name, depth = d, n = nsamples(psm),
      waveform_R2 = round(wf$R2, 4), waveform_F = round(wf$F, 3),
      waveform_p = wf$`Pr(>F)`)
    rr_log(sprintf("%s depth %d: waveform R2=%.4f F=%.2f p=%.3f (n=%d)",
                   ps_name, d, wf$R2, wf$F, wf$`Pr(>F)`, nsamples(psm)))
  }
}
headline_tab <- do.call(rbind, headline_rows)
write_table(headline_tab, STAGE, "headline_R2_by_depth.csv")
# stability finding
r2_range <- range(headline_tab$waveform_R2)
tag_finding(STAGE, "1.5-depth-stability", "verified-by-execution",
            sprintf("Headline waveform R2 range across depths = [%.3f, %.3f]. Reported at all depths; no depth selected.",
                    r2_range[1], r2_range[2]))

write_session_info(STAGE)
close_log()
cat("\nStage 1 complete.\n")
