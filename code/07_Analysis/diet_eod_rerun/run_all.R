#!/usr/bin/env Rscript
# =============================================================================
# run_all.R -- execute the diet/EOD rerun in order (analysis_plan_v2.md Part IV).
#
#   builder : 00_reconcile_metadata -> 00_build_and_audit (HARD GATE 0.4) ->
#             01_rarefaction_sweep -> 02_tracks
#   fan-out : 03..10 (independent; run sequentially here)
#   synthesis : 12_synthesis (last)
#
# If GATE 0.4 fails, the whole plan halts (the builder script exits non-zero).
# Each stage runs as its own Rscript process (clean environment).
# =============================================================================

here <- tryCatch(dirname(sub("^--file=", "",
  commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))])),
  error = function(e) getwd())

stages <- c(
  "00_reconcile_metadata.R",
  "00_build_and_audit.R",       # HARD GATE 0.4
  "01_rarefaction_sweep.R",
  "02_tracks.R",
  "03_community_baseline.R",
  "04_population_contrast.R",
  "05_noise_floor.R",
  "06_eod_within_creek.R",
  "07_spatial.R",
  "08_enrichment.R",
  "09_genetics.R",
  "10_availability.R",
  "11_independent.R",
  "12_synthesis.R"
)

rscript <- file.path(R.home("bin"), "Rscript")
for (s in stages) {
  cat(sprintf("\n========== RUN %s ==========\n", s))
  status <- system2(rscript, shQuote(file.path(here, s)))
  if (status != 0) {
    if (grepl("00_build_and_audit", s)) {
      stop(sprintf("HALT: %s failed (GATE 0.4). Plan stopped per spec 0.4.", s))
    }
    warning(sprintf("Stage %s exited with status %d; continuing.", s, status))
  }
}
cat("\n========== run_all complete ==========\n")
