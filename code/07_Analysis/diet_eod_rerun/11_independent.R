#!/usr/bin/env Rscript
# =============================================================================
# Stage 11 -- Independent findings (analysis_plan_v2.md Stage 11)
#
# Any finding that does not depend on the waveform contrast (parasite prevalence;
# reference-database performance) is unaffected by everything above and needs no
# rerun. Confirm only that the underlying counts match the CORRECTED metadata.
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
suppressPackageStartupMessages({library(dplyr); library(tidyr)})

STAGE <- "11_independent"
open_log(STAGE)
meta <- load_canonical_meta()

## ---- parasite prevalence against the corrected metadata ----
rr_log("=== Parasite prevalence (P. kingsleyae, canonical metadata) ===")
pk <- meta %>% filter(is_pk)
overall <- pk %>% summarize(n = n(), infected = sum(Parasite == 1, na.rm = TRUE),
                            prevalence = round(mean(Parasite == 1, na.rm = TRUE), 3))
rr_print(as.data.frame(overall))
by_creek <- pk %>% filter(role %in% c("core", "outlier")) %>%
  group_by(region2, creek, Waveform_Type) %>%
  summarize(n = n(), infected = sum(Parasite == 1, na.rm = TRUE),
            prevalence = round(mean(Parasite == 1, na.rm = TRUE), 3), .groups = "drop")
rr_print(as.data.frame(by_creek))
write_table(as.data.frame(overall), STAGE, "parasite_prevalence_overall.csv")
write_table(as.data.frame(by_creek), STAGE, "parasite_prevalence_by_creek.csv")

# whole-study parasite count (all species) for cross-check with raw metadata
allsp <- meta %>% summarize(n = n(), infected = sum(Parasite == 1, na.rm = TRUE))
tag_finding(STAGE, "11-parasite", "verified-by-execution",
            sprintf("Parasite prevalence (canonical): all fish %d/%d infected; P. kingsleyae %d/%d (%.1f%%). Independent of the waveform contrast.",
                    allsp$infected, allsp$n, overall$infected, overall$n,
                    100 * overall$prevalence))

## ---- reference-database performance pointer ----
refdb <- file.path(RERUN_ROOT, "output_data", "04_Reference_Database")
blastdir <- file.path(RERUN_ROOT, "output_data", "07_Analysis")
tag_finding(STAGE, "11-refdb", "verified-by-static-reading",
            sprintf(paste("Reference-database performance (assignment rates, local-barcode",
                          "contribution, BLAST of unassigned ASVs) is produced by steps",
                          "04-06 and the existing 04/05 diagnostics; unaffected by the",
                          "waveform contrast. RefDB dir present: %s."),
                    dir.exists(refdb)))
rr_log("Reference-database performance is independent of the waveform contrast;")
rr_log("see steps 04-06 and existing diagnostics 04_/05_ (not re-run here).")

write_session_info(STAGE)
close_log()
cat("\nStage 11 complete.\n")
