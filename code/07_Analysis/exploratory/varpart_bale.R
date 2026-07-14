# =============================================================================
# RETIRE -- no manuscript claim (PIPELINE_DIFF Sec 7B):
#   balanced-design orthogonality, NOT deconfounding.
# -----------------------------------------------------------------------------
# This variance-partitioning (varpart) code was extracted verbatim (modulo the
# object-layer port) from 03_community_baseline.Rmd during the
# 2026 re-analysis migration. It is QUARANTINED here and carries NO manuscript
# claim.
#
# WHY IT IS RETIRED (analysis_plan_v2.md Stage 4.2; PIPELINE_DIFF Sec 7B):
#   A varpart Venn that reads "pure waveform X%, shared variance ~0%" reflects
#   BALANCED-DESIGN ORTHOGONALITY -- a consequence of the design being crossed --
#   NOT robustness to confounding. At Bale specifically, waveform is nested
#   WITHIN species, so the "waveform" fraction is a species effect wearing a
#   different label. Partitioning it out does not deconfound anything; it merely
#   re-expresses the crossing of the design. This is precisely the misreading the
#   audit exists to prevent, and the figure plan retires the Venn.
#
# The correct Stage 3 result -- marginal (Type III) PERMANOVA at both grains and
# both primer sets, betadisper for every factor, alpha diversity by species with
# the Stage 1.4 coverage caveat -- lives in the knitted Rmd. Do NOT reinstate the
# code below into the manuscript pipeline.
#
# This script is kept runnable for the record only. It is NOT sourced by any
# knittable document and produces no manuscript-facing output.
# =============================================================================

stop("RETIRED: varpart carries no manuscript claim (PIPELINE_DIFF Sec 7B). ",
     "This file is quarantined for the record. Remove this stop() only if you ",
     "are re-running it as an explicitly-labeled exploratory diagnostic.")

## ---- object layer (unrun; for the record) -----------------------------------
## Assumes the manuscript object layer is available:
##   source(file.path(root, "code/07_Analysis/core_setup.R"))
## and that `comp_ps1`/`comp_ps2` carry $distance (Track A Bray on proportions)
## and $metadata (complete-case, species >= 3), exactly as the migrated Rmd
## builds them.

suppressPackageStartupMessages(library(vegan))

# --- Two-way partition: Ecological (Species + Waveform) vs Individual ----------
vp_2way_ps1 <- varpart(
  comp_ps1$distance,
  ~ Species + Waveform_Type,   # Ecological
  ~ Sex + body_size,           # Individual
  data = comp_ps1$metadata
)
cat("PS1 - Ecological (Species + Waveform) vs Individual (Sex + Body size):\n")
print(vp_2way_ps1)

vp_2way_ps2 <- varpart(
  comp_ps2$distance,
  ~ Species + Waveform_Type,
  ~ Sex + body_size,
  data = comp_ps2$metadata
)
cat("\nPS2 - Ecological vs Individual:\n")
print(vp_2way_ps2)

# --- Three-way partition: Species vs Waveform vs Individual --------------------
vp_3way_ps1 <- varpart(
  comp_ps1$distance,
  ~ Species,              # Taxonomic identity
  ~ Waveform_Type,        # Electrosensory phenotype
  ~ Sex + body_size,      # Individual factors
  data = comp_ps1$metadata
)
cat("\nPS1 - Species vs Waveform vs Individual:\n")
print(vp_3way_ps1)

vp_3way_ps2 <- varpart(
  comp_ps2$distance,
  ~ Species,
  ~ Waveform_Type,
  ~ Sex + body_size,
  data = comp_ps2$metadata
)
cat("\nPS2 - Species vs Waveform vs Individual:\n")
print(vp_3way_ps2)
