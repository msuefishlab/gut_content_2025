#!/usr/bin/env Rscript
# =============================================================================
# RETIRE -- NO MANUSCRIPT CLAIM (PIPELINE_DIFF Sec 7B).
#
#   The variance partitioning below (2-way: ecological vs individual; 3-way:
#   region vs waveform vs individual) measures BALANCED-DESIGN ORTHOGONALITY --
#   a property of the crossed sampling design (each region has one BP creek and
#   one TP creek; each creek carries one waveform) -- NOT deconfounding.
#
#   "Pure waveform X%, shared variance ~0%" is a restatement of the fact that
#   waveform and region are near-orthogonal by construction. It is NOT evidence
#   that the waveform effect is robust to confounding. The real confound is
#   CREEK, which sits below region and is aliased one-to-one with waveform; no
#   variance partition on region/waveform can separate it. See analysis_plan_v2
#   Sec 4.2 and the creek-level exact site-permutation test (Stage 4, Sec 4.4).
#
#   This code is retained for reference ONLY. It is deliberately NOT sourced by
#   any knitted .Rmd and produces NO manuscript-facing output. Do not cite it.
#
# Extracted from: code/07_Analysis/04_population_contrast.Rmd
#                 (former Section 4.2, chunks variance-partition-2way / -3way)
# =============================================================================

stop("varpart_pk.R is RETIRED (no manuscript claim). Comment out this stop() ",
     "only for exploratory inspection; see the banner above.")

## ---- object layer -----------------------------------------------------------
root <- rprojroot::find_root(".git/index")
source(file.path(root, "code/07_Analysis/core_setup.R"))
suppressPackageStartupMessages({library(vegan); library(dplyr)})

# Core-creek model objects (Bray-Curtis on proportions), family grain, both
# primer sets -- the same objects Section 4.2 uses for the marginal PERMANOVA.
run_varpart <- function(ps, grain = "family") {
  psm <- pk_core_model_ps(ps, grain = grain)
  d   <- diet_dist(psm, "bray")
  md  <- meta_df(psm)

  cat("\n=== TWO-WAY: ecological (waveform+region2) vs individual (sex+size+parasite) ===\n")
  vp2 <- varpart(d,
                 ~ region2 + Waveform_Type,
                 ~ Sex + body_size + Parasite,
                 data = md)
  print(vp2)

  cat("\n=== THREE-WAY: region2 vs waveform vs individual ===\n")
  vp3 <- varpart(d,
                 ~ region2,
                 ~ Waveform_Type,
                 ~ Sex + body_size + Parasite,
                 data = md)
  print(vp3)

  invisible(list(two_way = vp2, three_way = vp3))
}

cat("################################################################\n")
cat("# RETIRED varpart -- orthogonality, NOT deconfounding. Do not cite.\n")
cat("################################################################\n")
for (ps_n in 1:2) {
  cat(sprintf("\n########## PRIMERSET %d (family grain) ##########\n", ps_n))
  run_varpart(get(paste0("ps", ps_n)), grain = "family")
}
