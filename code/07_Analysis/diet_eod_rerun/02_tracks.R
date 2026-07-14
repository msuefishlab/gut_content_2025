#!/usr/bin/env Rscript
# =============================================================================
# Stage 2 -- Two analysis tracks (analysis_plan_v2.md Stage 2)
#
# Track A: ASV level, abundance-filtered (prevalence floor >=2 samples & >=10
#          reads, pre-specified and fixed by Rule 1).
# Track B: family level (the grain at which the environment was measured).
#
# Deliverable: the headline waveform effect at BOTH grains, in BOTH primer sets,
# in a single table, with cross-primer concordance stated plainly. Disagreement
# between grains or primer sets is a FINDING (Rule 2), not resolved by preference.
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))

STAGE <- "02_tracks"
open_log(STAGE)
set.seed(RERUN_SEED)
rr_log(sprintf("seed=%d ; analysis depth=%d ; Track A floor: >=%d samples & >=%d reads",
               RERUN_SEED, ANALYSIS_DEPTH, TRACKA_MIN_PREV, TRACKA_MIN_READS))

meta <- load_canonical_meta()
obj <- rr_objects(ANALYSIS_DEPTH, meta)

rows <- list()
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  psr <- obj$rare[[paste0("ps", ps_n)]]
  for (grain in c("asv", "family")) {
    psm <- pk_core_model_ps(psr, grain = grain)
    if (nsamples(psm) < 10 || ntaxa(psm) < 2) {
      rr_log(sprintf("%s %s: too few samples/taxa, skipped", ps_name, grain))
      next
    }
    for (metric in c("bray", "jaccard")) {
      dmat <- diet_dist(psm, metric)
      md <- meta_df(psm)
      at <- marginal_adonis(dmat, md,
        "Waveform_Type + region2 + Sex + body_size + Parasite",
        nperm = 999, seed = RERUN_SEED)
      wf <- at[at$term == "Waveform_Type", ]
      rows[[paste(ps_name, grain, metric)]] <- data.frame(
        primerset = ps_name, track = ifelse(grain == "asv", "A (ASV)", "B (Family)"),
        metric = metric, n_samples = nsamples(psm), n_taxa = ntaxa(psm),
        waveform_R2 = round(wf$R2, 4), waveform_F = round(wf$F, 3),
        waveform_p = wf$`Pr(>F)`)
      rr_log(sprintf("%s | %s | %s: waveform R2=%.4f F=%.2f p=%.3f (n=%d, taxa=%d)",
                     ps_name, grain, metric, wf$R2, wf$F, wf$`Pr(>F)`,
                     nsamples(psm), ntaxa(psm)))
    }
  }
}
tab <- do.call(rbind, rows)
write_table(tab, STAGE, "two_track_headline.csv")

## ---- cross-primer / cross-grain concordance statement ----
rr_log("\n=== Cross-primer & cross-grain concordance (Bray-Curtis) ===")
bc <- tab[tab$metric == "bray", ]
concord <- bc %>% dplyr::group_by(track) %>%
  dplyr::summarize(
    PS1_p = waveform_p[primerset == "PS1"][1],
    PS2_p = waveform_p[primerset == "PS2"][1],
    both_sig = all(c(waveform_p[primerset == "PS1"][1],
                     waveform_p[primerset == "PS2"][1]) < 0.05),
    .groups = "drop")
rr_print(as.data.frame(concord))
write_table(as.data.frame(concord), STAGE, "concordance_summary.csv")
tag_finding(STAGE, "2.1-two-track", "verified-by-execution",
            paste("Headline waveform effect reported at both grains x both primer",
                  "sets (two_track_headline.csv). Concordance summarized;",
                  "any grain/primer disagreement is reported, not resolved."))

write_session_info(STAGE)
close_log()
cat("\nStage 2 complete.\n")
