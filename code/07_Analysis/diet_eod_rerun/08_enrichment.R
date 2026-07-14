#!/usr/bin/env Rscript
# =============================================================================
# Stage 8 -- DIRECT TEST 2: does the waveform signal reproduce across two
# independent prey communities? (analysis_plan_v2.md Stage 8)
#
# Two regions (North, South) each contain both morphs (in different creeks). If
# waveform genuinely structures diet, the SAME families should be enriched in the
# SAME morph, in the SAME direction, in BOTH regions. Reproducibility across
# regions -- not any single p-value -- is the test. Never touches environmental data.
#
#  - Per region, per-family enrichment = log2((meanRelAbund_TP+eps)/(...BP+eps)).
#  - Restrict to families shared between regions.
#  - Spearman(North, South); stratified bootstrap CI; labeled y=x scatter.
#  - TWO pre-specified prevalence floors (strict: present in all region x waveform
#    cells; permissive: present per region). Report both. Sign flip across floors
#    IS the result (Rule 2).
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(phyloseq); library(dplyr)})

STAGE <- "08_enrichment"
open_log(STAGE)
set.seed(RERUN_SEED)
EPS <- 1e-6; NBOOT <- 999
rr_log(sprintf("seed=%d ; depth=%d ; pseudocount=%g ; nboot=%d",
               RERUN_SEED, ANALYSIS_DEPTH, EPS, NBOOT))

meta <- load_canonical_meta()
obj  <- rr_objects(ANALYSIS_DEPTH, meta)

# family relative-abundance matrix (fish x family) + fish metadata for PK core
relabund_family <- function(psr) {
  psm <- family_glom(subset_pk_core(psr))
  M <- otu_prop_matrix(psm)                     # fish x family, proportions
  list(M = M, meta = meta_df(psm))
}

# per-region enrichment vector (log2 TP/BP), given a family keep-set
enrich_vec <- function(M, md, region, families) {
  idx <- which(md$region2 == region)
  tp <- idx[md$Waveform_Type[idx] == "TP"]
  bp <- idx[md$Waveform_Type[idx] == "BP"]
  mtp <- colMeans(M[tp, families, drop = FALSE])
  mbp <- colMeans(M[bp, families, drop = FALSE])
  log2((mtp + EPS) / (mbp + EPS))
}

# prevalence keep-sets
keep_strict <- function(M, md) {  # present in all 4 region x waveform cells
  cells <- interaction(md$region2, md$Waveform_Type, drop = TRUE)
  pres <- sapply(levels(cells), function(cl) {
    colSums(M[cells == cl, , drop = FALSE] > 0) > 0 })
  colnames(M)[rowSums(pres) == ncol(pres)]
}
keep_permissive <- function(M, md) {  # present in each region
  presN <- colSums(M[md$region2 == "North", , drop = FALSE] > 0) > 0
  presS <- colSums(M[md$region2 == "South", , drop = FALSE] > 0) > 0
  colnames(M)[presN & presS]
}

results <- list(); scatter_data <- list()
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  rr_log(sprintf("\n=== %s ===", ps_name))
  ra <- relabund_family(obj$rare[[paste0("ps", ps_n)]])
  M <- ra$M; md <- ra$meta
  md <- md[md$region2 %in% c("North", "South"), ]
  M <- M[rownames(md), , drop = FALSE]

  for (floor_name in c("strict", "permissive")) {
    fams <- if (floor_name == "strict") keep_strict(M, md) else keep_permissive(M, md)
    if (length(fams) < 4) { rr_log(sprintf("  %s floor: only %d families, skipped",
                                           floor_name, length(fams))); next }
    eN <- enrich_vec(M, md, "North", fams)
    eS <- enrich_vec(M, md, "South", fams)
    ct <- suppressWarnings(cor.test(eN, eS, method = "spearman"))
    rho <- unname(ct$estimate); pval <- ct$p.value

    # stratified bootstrap: resample fish within each region x waveform cell
    cells <- interaction(md$region2, md$Waveform_Type, drop = TRUE)
    boot_rho <- replicate(NBOOT, {
      bidx <- unlist(lapply(levels(cells), function(cl) {
        ii <- which(cells == cl); sample(ii, length(ii), replace = TRUE) }))
      Mb <- M[bidx, , drop = FALSE]; mdb <- md[bidx, ]
      eNb <- enrich_vec(Mb, mdb, "North", fams)
      eSb <- enrich_vec(Mb, mdb, "South", fams)
      suppressWarnings(cor(eNb, eSb, method = "spearman"))
    })
    ci <- quantile(boot_rho, c(.025, .975), na.rm = TRUE)
    rr_log(sprintf("  %s floor: n_shared=%d Spearman rho=%.3f p=%.3f 95%% CI [%.3f, %.3f]",
                   floor_name, length(fams), rho, pval, ci[1], ci[2]))
    results[[paste(ps_name, floor_name)]] <- data.frame(
      primerset = ps_name, floor = floor_name, n_shared = length(fams),
      spearman_rho = round(rho, 4), p = round(pval, 4),
      ci_lo = round(ci[1], 3), ci_hi = round(ci[2], 3),
      ci_excludes_zero = (ci[1] > 0 | ci[2] < 0))
    scatter_data[[paste(ps_name, floor_name)]] <- data.frame(
      primerset = ps_name, floor = floor_name, family = fams,
      north = eN, south = eS)
  }
}
res_tab <- do.call(rbind, results)
rownames(res_tab) <- NULL
write_table(res_tab, STAGE, "enrichment_reproducibility.csv")
write_table(do.call(rbind, scatter_data), STAGE, "enrichment_scatter_data.csv")

## ---- reading it (8.4) ----
# positive with CI excluding zero in BOTH primer sets => strongest affirmative
# evidence; sign flip across floors => instability IS the result.
sign_flip <- any(sapply(split(res_tab, res_tab$primerset), function(d)
  length(unique(sign(d$spearman_rho))) > 1))
both_pos_ci <- all(res_tab$spearman_rho > 0 & res_tab$ci_excludes_zero)
tag_finding(STAGE, "8-direct-test-2", "verified-by-execution",
            sprintf(paste("DIRECT TEST 2 (cross-region enrichment reproducibility):",
                          "positive with CI excluding zero in all cells = %s;",
                          "sign flip across prevalence floors = %s (if TRUE, the",
                          "lever is underpowered and diagnostic of nothing)."),
                    both_pos_ci, sign_flip))

## ---- scatter figure ----
fig <- file.path(stage_dir(STAGE), "figures", "enrichment_scatter.pdf")
pdf(fig, width = 9, height = 8)
op <- par(mfrow = c(2, 2))
for (key in names(scatter_data)) {
  d <- scatter_data[[key]]
  st <- res_tab[paste(res_tab$primerset, res_tab$floor) == key, ]
  lim <- range(c(d$north, d$south), na.rm = TRUE)
  plot(d$north, d$south, xlim = lim, ylim = lim, pch = 19,
       col = adjustcolor("#377eb8", alpha.f = 0.6),
       xlab = "North enrichment log2(TP/BP)",
       ylab = "South enrichment log2(TP/BP)", main = key)
  abline(0, 1, lty = 2, col = "grey40"); abline(h = 0, v = 0, col = "grey85")
  if (nrow(st))
    legend("topleft", bty = "n", cex = 0.9,
           legend = c(sprintf("rho = %.2f (p = %.2f)", st$spearman_rho, st$p),
                      sprintf("n = %d shared families", st$n_shared),
                      "dashed = y = x (perfect reproducibility)"))
}
par(op); dev.off()
rr_log(sprintf("[written] %s", fig))

write_session_info(STAGE)
close_log()
cat("\nStage 8 complete.\n")
