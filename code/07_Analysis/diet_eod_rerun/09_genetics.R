#!/usr/bin/env Rscript
# =============================================================================
# Stage 9 -- Rival elimination 2: population history (analysis_plan_v2.md Stage 9)
#
# If genome-wide pairwise genetic distances are available, condition the diet
# dbRDA on them alongside the spatial basis. If they are NOT present or reachable
# from this branch: REPORT THAT AND STOP. Do not simulate, approximate, or
# substitute a proxy.
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))

STAGE <- "09_genetics"
open_log(STAGE)

## ---- search this branch for population-genetic distance data ----
rr_log("Searching this branch for genome-wide pairwise genetic distances...")
patterns <- c("fst", "dxy", "\\.vcf", "genetic.?dist", "pairwise.*gen",
              "plink", "\\.bed$", "popgen", "\\.phylip")
hits <- character(0)
search_dirs <- c(file.path(RERUN_ROOT, "input_data"),
                 file.path(RERUN_ROOT, "output_data"))
for (d in search_dirs) {
  if (!dir.exists(d)) next
  ff <- list.files(d, recursive = TRUE, full.names = TRUE)
  for (p in patterns) hits <- c(hits, ff[grepl(p, ff, ignore.case = TRUE)])
}
hits <- unique(hits)
# The only phylogenetic asset is a CROSS-SPECIES dated tree, not within-P.
# kingsleyae population distances.
species_tree <- list.files(file.path(RERUN_ROOT, "input_data"),
                           pattern = "timtree|iqtree", full.names = TRUE)
rr_log(sprintf("candidate genetic-distance files found: %d", length(hits)))
if (length(hits)) rr_print(hits)
rr_log(sprintf("cross-species dated tree(s) present (NOT population distances): %s",
               paste(basename(species_tree), collapse = ", ")))

available <- length(hits) > 0
if (available) {
  rr_log("Genetic-distance candidates found -- MANUAL REVIEW required before use.")
  tag_finding(STAGE, "9-genetics", "verified-by-execution",
              "Candidate genetic-distance files exist; conditioning NOT auto-run -- requires manual confirmation these are within-P. kingsleyae population distances.")
} else {
  rr_log("\nNo genome-wide within-P. kingsleyae pairwise genetic distances exist on")
  rr_log("this branch. Per spec Stage 9: REPORT AND STOP. No proxy is substituted.")
  tag_finding(STAGE, "9-genetics", "verified-by-execution",
              paste("ABSENT: no genome-wide within-P. kingsleyae genetic distances",
                    "on this branch (only a cross-species dated tree). Ancestry",
                    "cannot be conditioned out here; rival not tested. No proxy used."))
}

write_session_info(STAGE)
close_log()
cat("\nStage 9 complete (rival not testable on this branch; reported and stopped).\n")
