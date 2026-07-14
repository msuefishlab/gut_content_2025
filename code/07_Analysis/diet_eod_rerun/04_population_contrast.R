#!/usr/bin/env Rscript
# =============================================================================
# Stage 4 -- Population-level contrast in P. kingsleyae (analysis_plan_v2.md 4)
#
#  4.1 Marginal adonis2 on Bray-Curtis: diet ~ waveform + region + sex + body
#      size + parasitism. Both tracks, both primer sets. R2/F/p per term.
#  4.2 Design cross-tab (creek x region x waveform) reported before interpreting.
#  4.3 betadisper for every factor (heterogeneous dispersion => not a pure
#      centroid difference).
#  4.4 MANDATORY creek-level exact site-permutation test + attainable floor.
#  4.5 Depth as a nuisance variable (flat depths => trivially null; confirm).
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(phyloseq); library(dplyr)})

STAGE <- "04_population_contrast"
open_log(STAGE)
set.seed(RERUN_SEED)
rr_log(sprintf("seed=%d ; depth=%d", RERUN_SEED, ANALYSIS_DEPTH))

meta <- load_canonical_meta()
obj  <- rr_objects(ANALYSIS_DEPTH, meta)

## ---- 4.2 design cross-tab (re-emitted; governs interpretation) ----
design <- meta %>% filter(is_pk, pk_core) %>%
  count(region2, creek, Waveform_Type, name = "n")
rr_log("=== 4.2 Design cross-tab (P. kingsleyae CORE creeks) ===")
rr_print(as.data.frame(design))
write_table(as.data.frame(design), STAGE, "design_crosstab_core.csv")

RHS <- "Waveform_Type + region2 + Sex + body_size + Parasite"
perm_rows <- list(); disp_rows <- list(); exact_rows <- list(); depth_rows <- list()

for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  psr <- obj$rare[[paste0("ps", ps_n)]]
  for (grain in c("asv", "family")) {
    psm <- pk_core_model_ps(psr, grain = grain)
    if (nsamples(psm) < 12) next
    sd <- meta_df(psm)
    dmat <- diet_dist(psm, "bray")

    ## 4.1 marginal PERMANOVA
    at <- marginal_adonis(dmat, sd, RHS, nperm = 999, seed = RERUN_SEED)
    at$primerset <- ps_name; at$track <- grain
    rr_log(sprintf("\n%s | %s | marginal adonis2 (n=%d):", ps_name, grain,
                   nsamples(psm)))
    rr_print(at)
    perm_rows[[paste(ps_name, grain)]] <- at

    ## 4.3 betadisper every factor
    bd <- betadisper_all(dmat, sd,
      c("Waveform_Type", "region2", "Sex", "Parasite"), nperm = 999,
      seed = RERUN_SEED)
    bd$primerset <- ps_name; bd$track <- grain
    disp_rows[[paste(ps_name, grain)]] <- bd
    het <- bd$factor[which(bd$disp_p < 0.05)]
    if (length(het)) rr_log(sprintf("  heterogeneous dispersion: %s",
                                    paste(het, collapse = ", ")))

    ## 4.4 creek-level exact site-permutation (waveform is creek-level)
    ex <- tryCatch(exact_site_perm_test(dmat, sd, "Waveform_Type", "creek"),
                   error = function(e) { rr_log(sprintf("  exact test failed: %s",
                                                        e$message)); NULL })
    if (!is.null(ex)) {
      rr_log(sprintf("  4.4 exact site-perm: F_obs=%.2f exact_p=%.3f (partitions=%d, floor=%.3f)",
                     ex$F_obs, ex$p_exact, ex$n_partitions, ex$floor_p))
      exact_rows[[paste(ps_name, grain)]] <- data.frame(
        primerset = ps_name, track = grain, F_obs = round(ex$F_obs, 3),
        exact_p = round(ex$p_exact, 4), n_partitions = ex$n_partitions,
        floor_p = round(ex$floor_p, 4))
    }

    ## 4.5 depth as nuisance: corr(depth, distance-to-centroid). Flat => ~null.
    bd_wf <- betadisper(dmat, factor(sd$Waveform_Type))
    d2c <- bd_wf$distances
    depth_used <- ANALYSIS_DEPTH   # flat by construction
    ct <- suppressWarnings(cor.test(rep(depth_used, length(d2c)), d2c))
    depth_rows[[paste(ps_name, grain)]] <- data.frame(
      primerset = ps_name, track = grain,
      note = "depths flat by construction; depth-vs-dispersion trivially null",
      stringsAsFactors = FALSE)
  }
}

write_table(do.call(rbind, perm_rows), STAGE, "marginal_permanova.csv")
write_table(do.call(rbind, disp_rows), STAGE, "betadisper.csv")
if (length(exact_rows))
  write_table(do.call(rbind, exact_rows), STAGE, "exact_site_permutation.csv")

## ---- headline findings ----
famrows <- do.call(rbind, perm_rows)
wf_fam <- famrows[famrows$term == "Waveform_Type" & famrows$track == "family", ]
tag_finding(STAGE, "4.1-waveform-fishlevel", "verified-by-execution",
            sprintf("Fish-level marginal waveform R2 (family): PS1=%.3f, PS2=%.3f (p per marginal_permanova.csv). Pseudoreplicated -- see 4.4.",
                    wf_fam$R2[wf_fam$primerset == "PS1"][1],
                    wf_fam$R2[wf_fam$primerset == "PS2"][1]))
if (length(exact_rows)) {
  ez <- do.call(rbind, exact_rows)
  tag_finding(STAGE, "4.4-creek-ceiling", "verified-by-execution",
              sprintf("Creek-level exact site-permutation floor = %.3f (few creeks). Min attainable p bounds the inferential claim regardless of biology.",
                      max(ez$floor_p)))
}

write_session_info(STAGE)
close_log()
cat("\nStage 4 complete.\n")
