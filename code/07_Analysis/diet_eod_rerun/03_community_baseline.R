#!/usr/bin/env Rscript
# =============================================================================
# Stage 3 -- Community baseline: the multi-species site (analysis_plan_v2.md 3)
#
# Bale Creek holds a diverse mormyrid assemblage. It is the ONLY analysis free of
# the waveform-site confound, because it contrasts SPECIES within a single site.
#  * Complete-case; exclude species with too few individuals (cutoff stated).
#  * Marginal (Type III) PERMANOVA: Species + Waveform + Sex + body size.
#  * betadisper for every factor.
#  * Alpha diversity by species (carrying the Stage 1.4 coverage caveat).
# INTERPRETIVE WARNING: waveform is nested within species here; a waveform term is
# a species effect wearing a different label. Report only to show it explains
# negligible variance once species is included. Do NOT interpret it.
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(phyloseq); library(dplyr)})

STAGE <- "03_community_baseline"
open_log(STAGE)
set.seed(RERUN_SEED)
MIN_PER_SPECIES <- 3L    # pre-specified cutoff for stable per-group estimates
rr_log(sprintf("seed=%d ; depth=%d ; min individuals/species = %d",
               RERUN_SEED, ANALYSIS_DEPTH, MIN_PER_SPECIES))

meta <- load_canonical_meta()
obj  <- rr_objects(ANALYSIS_DEPTH, meta)

results <- list(); disp <- list(); alpha <- list()
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  psr <- obj$rare[[paste0("ps", ps_n)]]
  psb <- subset_bale(psr)
  psb <- family_glom(psb)                 # family grain (Track B)
  # complete cases + species cutoff
  psb <- complete_cases_ps(psb, c("Species", "Waveform_Type", "Sex", "body_size"))
  sd <- meta_df(psb)
  keep_sp <- names(which(table(sd$Species) >= MIN_PER_SPECIES))
  psb <- prune_samples(sd$Species %in% keep_sp, psb)
  psb <- prune_taxa(taxa_sums(psb) > 0, psb)
  sd <- meta_df(psb)
  rr_log(sprintf("\n%s Bale: %d fish, %d species (>=%d), %d families",
                 ps_name, nsamples(psb), length(unique(sd$Species)),
                 MIN_PER_SPECIES, ntaxa(psb)))
  rr_print(table(sd$Species, sd$Waveform_Type))
  if (nsamples(psb) < 12) { rr_log("  too few; skipped"); next }

  dmat <- diet_dist(psb, "bray")
  at <- marginal_adonis(dmat, sd,
    "Species + Waveform_Type + Sex + body_size", nperm = 999, seed = RERUN_SEED)
  at$primerset <- ps_name
  rr_print(at)
  results[[ps_name]] <- at
  wf <- at[at$term == "Waveform_Type", ]
  tag_finding(STAGE, sprintf("3-waveform-nested-%s", ps_name),
              "verified-by-execution",
              sprintf("%s Bale: once Species is included, Waveform R2=%.4f (p=%.3f) -- negligible; nested in species, not interpreted.",
                      ps_name, wf$R2, wf$`Pr(>F)`))

  bd <- betadisper_all(dmat, sd, c("Species", "Waveform_Type", "Sex"),
                       nperm = 999, seed = RERUN_SEED)
  bd$primerset <- ps_name
  disp[[ps_name]] <- bd

  # alpha diversity by species (Shannon) -- coverage caveat carried
  sh <- estimate_richness(psb, measures = "Shannon")$Shannon
  a <- data.frame(primerset = ps_name, Species = sd$Species, Shannon = sh)
  alpha[[ps_name]] <- a
}
if (length(results)) write_table(do.call(rbind, results), STAGE,
                                 "bale_permanova.csv")
if (length(disp)) write_table(do.call(rbind, disp), STAGE, "bale_betadisper.csv")
if (length(alpha)) {
  ad <- do.call(rbind, alpha)
  asum <- ad %>% group_by(primerset, Species) %>%
    summarize(n = n(), Shannon_med = round(median(Shannon), 3), .groups = "drop")
  write_table(as.data.frame(asum), STAGE, "bale_alpha_by_species.csv")
  rr_log("\nAlpha (Shannon) by species -- interpret with Stage 1.4 coverage caveat")
  rr_print(as.data.frame(asum))
}

write_session_info(STAGE)
close_log()
cat("\nStage 3 complete.\n")
