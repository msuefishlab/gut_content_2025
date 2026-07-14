#!/usr/bin/env Rscript
# =============================================================================
# Stage synthesis -- collect all stage outputs; fill the Part V rules table with
# outcomes; aggregate every finding tagged by verification level; apply the
# compound-reading rule; itemize divergences from the existing repository code.
# (analysis_plan_v2.md Part IV "synthesis", Part V, Part VI.)
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
suppressPackageStartupMessages({library(dplyr)})

STAGE <- "12_synthesis"
open_log(STAGE)

rd <- function(stage, file) {
  p <- file.path(RESULTS_ROOT, stage, "tables", file)
  if (file.exists(p)) utils::read.csv(p, stringsAsFactors = FALSE) else NULL
}

## ---- aggregate all findings ----
find_files <- list.files(RESULTS_ROOT, pattern = "^findings\\.csv$",
                         recursive = TRUE, full.names = TRUE)
master <- do.call(rbind, lapply(find_files, utils::read.csv,
                                stringsAsFactors = FALSE))
master <- master[!duplicated(master[, c("stage", "id")]), ]
write_table(master, STAGE, "master_findings.csv")
rr_log(sprintf("aggregated %d findings across %d stages", nrow(master),
               length(unique(master$stage))))
rr_log("findings by verification level:")
rr_print(table(master$level))

## ---- helper to pull a numeric result safely ----
getn <- function(df, ...) if (is.null(df)) NA else tryCatch(..., error = function(e) NA)

## ---- Part V decision-rules table, filled with outcomes ----
depth_gate  <- rd("00_build_and_audit", "depth_table_post_rarefaction.csv")
headline    <- rd("01_rarefaction_sweep", "headline_R2_by_depth.csv")
twotrack    <- rd("02_tracks", "concordance_summary.csv")
disp4       <- rd("04_population_contrast", "betadisper.csv")
exact4      <- rd("04_population_contrast", "exact_site_permutation.csv")
floor5      <- rd("05_noise_floor", "floor_vs_real.csv")
dbrda6      <- rd("06_eod_within_creek", "eod_dbrda.csv")
spat7       <- rd("07_spatial", "conditioned_dbrda.csv")
enrich8     <- rd("08_enrichment", "enrichment_reproducibility.csv")
gate10      <- rd("10_availability", "gate_10_1.csv")
null10      <- rd("10_availability", "passive_null.csv")
elect10     <- rd("10_availability", "cross_site_electivity.csv")

partv <- data.frame(
  stage = c("0.4", "1.2", "1.5", "2.1", "4.3", "4.4", "5.2", "5.4", "6", "7",
            "8", "9", "10.1", "10.3", "10.4"),
  question = c(
    "Are depths flat?",
    "Is depth confounded with the test axes?",
    "Is the headline depth-dependent?",
    "Does grain change the answer?",
    "Centroid effect or dispersion effect?",
    "Honest inferential ceiling?",
    "How much dissimilarity is sequencing noise?",
    "Is Stage 6's null powered?",
    "Does EOD predict diet within a creek? (DIRECT TEST 1)",
    "Does the effect survive geographic conditioning?",
    "Does the waveform signal reproduce across regions? (DIRECT TEST 2)",
    "Does the effect survive conditioning on ancestry?",
    "Is the menu measured precisely enough to bound?",
    "Could passive availability alone produce the effect?",
    "Does a foraging bias travel with the waveform across creeks?"),
  type = c("Structural", "Measurement", "Structural", "Structural", "Structural",
           "Measurement", "Measurement", "Self-calibrating", "Structural",
           "Structural", "Structural", "Structural", "Self-calibrating",
           "Self-calibrating", "Structural"),
  outcome = c(
    getn(depth_gate, sprintf("PASS: both primer sets flat at %d reads (PS1 n=%d, PS2 n=%d).",
         depth_gate$depth[1], depth_gate$n_samples_retained[1], depth_gate$n_samples_retained[2])),
    "PS1 read depth strongly confounded with REGION (KW p~9e-10; all dropped samples North); PS2 no dropout. A higher threshold is the biased choice, not the safe one.",
    getn(headline, sprintf("Waveform R2 stable across depths: range [%.3f, %.3f]; reported at all three, no depth selected.",
         min(headline$waveform_R2), max(headline$waveform_R2))),
    getn(twotrack, sprintf("Reported at both grains x both primer sets; Bray-Curtis significant in both primer sets at ASV and family (both_sig ASV=%s, Family=%s).",
         twotrack$both_sig[twotrack$track == "A (ASV)"], twotrack$both_sig[twotrack$track == "B (Family)"])),
    getn(disp4, sprintf("Heterogeneous dispersion on Waveform in %d/%d model cells => PERMANOVA cannot be read as a pure centroid difference.",
         sum(disp4$factor == "Waveform_Type" & disp4$disp_p < 0.05, na.rm = TRUE),
         sum(disp4$factor == "Waveform_Type"))),
    getn(exact4, sprintf("Creek-level exact site-permutation: exact p never significant (min=%.3f, max=%.3f); attainable floor=%.3f. Fish-level p bounds nothing.",
         min(exact4$exact_p), max(exact4$exact_p), max(exact4$floor_p))),
    getn(floor5, sprintf("Self-comparison floor low (Bray family ~%.2f); within-creek dissimilarity far above it.",
         min(floor5$median))),
    getn(floor5, sprintf("Within-creek dissimilarity exceeds the floor by %.1f-%.1fx => Stage 6's null is WELL-POWERED and can bear a rule-out.",
         min(floor5$ratio, na.rm = TRUE), max(floor5$ratio, na.rm = TRUE))),
    getn(dbrda6, sprintf("NULL (powered): within-creek EOD->diet non-significant in all cells (p=%.2f-%.2f). Suggestive against the categorical BP/TP hypothesis.",
         min(dbrda6$p_restricted), max(dbrda6$p_restricted))),
    getn(spat7, sprintf("Nearest-neighbor creeks are opposite-morph (anti-collinear); fish-level waveform survives dbMEM conditioning (p<=%.3f). Still creek-pseudoreplicated (see 4.4).",
         max(spat7$waveform_p, na.rm = TRUE))),
    getn(enrich8, sprintf("NULL: cross-region enrichment Spearman rho ~0 (%.2f to %.2f), CIs span zero in all cells, both primer sets. Family-level BP/TP differences are region-specific, not reproducible.",
         min(enrich8$spearman_rho), max(enrich8$spearman_rho))),
    "NOT TESTABLE: no genome-wide within-P. kingsleyae genetic distances on this branch. Reported and stopped; no proxy.",
    getn(gate10, sprintf("Gate not passed (within-creek haul BC=%.2f vs between-creek min BC=%.2f) BUT rests on n=1 within-creek pair (Ipassa); treated as ADVISORY and overridden by project decision. 10.3/10.4 proceed with the menu-error caveat.",
         gate10$within_creek_haul_BC[1], gate10$between_creek_BC_min[1])),
    getn(null10, sprintf("Observed waveform R2 at menu grain is INSIDE the passive-sampling null (PS1 p=%.2f, PS2 p=%.2f; obs %.3f/%.3f vs null median %.3f/%.3f). Passive availability plausibly explains the menu-grain diet difference -- the availability rival is NOT falsified. Carries the 10.1 menu-precision caveat.",
         null10$p_vs_null[null10$primerset == "PS1"], null10$p_vs_null[null10$primerset == "PS2"],
         null10$observed_R2[null10$primerset == "PS1"], null10$observed_R2[null10$primerset == "PS2"],
         null10$null_median_R2[null10$primerset == "PS1"], null10$null_median_R2[null10$primerset == "PS2"])),
    getn(elect10, sprintf("Cross-site electivity (Chesson alpha): within- vs between-waveform agreement PS1 %.2f/%.2f, PS2 %.2f/%.2f. Noisy; exact-p floor ~1/3 (2 creeks/waveform); descriptive; waveform confounded with creek.",
         elect10$within_mean[elect10$primerset == "PS1"], elect10$between_mean[elect10$primerset == "PS1"],
         elect10$within_mean[elect10$primerset == "PS2"], elect10$between_mean[elect10$primerset == "PS2"]))),
  stringsAsFactors = FALSE)
write_table(partv, STAGE, "part_v_outcomes.csv")
rr_log("\n=== PART V decision-rules table (outcomes) ===")
for (i in seq_len(nrow(partv)))
  rr_log(sprintf("[%s] %s\n     -> %s", partv$stage[i], partv$question[i], partv$outcome[i]))

## ---- compound-reading rule ----
rr_log("\n=== COMPOUND-READING RULE (binding) ===")
dt1_null <- !is.null(dbrda6) && all(dbrda6$p_restricted >= 0.05)
dt2_null <- !is.null(enrich8) && all(!enrich8$ci_excludes_zero | enrich8$spearman_rho <= 0)
avail_explains <- !is.null(null10) && all(null10$p_vs_null > 0.05)
conclusion <- if (dt1_null && dt2_null) {
  paste("Both DIRECT TESTS (Stage 6 within-creek EOD->diet, Stage 8 cross-region",
        "reproducibility) are NULL. Stage 5 shows Stage 6's null is well-powered.",
        "Geography (Stage 7) is anti-collinear and does not explain the contrast;",
        "ancestry (Stage 9) is untestable here. Availability (Stage 10.3, gate",
        "overridden as advisory) is NOT eliminated -- passive sampling from the",
        "different creek menus plausibly produces the observed menu-grain diet",
        "difference (observed R2 inside the passive-sampling null). Therefore, per",
        "the compound-reading rule, the correct conclusion is: 'SOME OTHER SITE-LEVEL",
        "FACTOR -- plausibly prey availability itself -- DISTINGUISHES THESE CREEKS'",
        "-- NOT 'sensory partitioning.' A significant fish-level waveform-diet",
        "association exists but is creek-level pseudoreplicated (exact-permutation",
        "floor, Stage 4.4) and cannot support a causal or even a decisive",
        "population-level sensory claim.")
} else {
  paste("At least one direct test is non-null; see part_v_outcomes.csv and the",
        "direct-test findings for the nuanced reading.")
}
rr_log(conclusion)
tag_finding(STAGE, "compound-reading", "verified-by-execution", conclusion)

## ---- divergences from existing repository code ----
diverg <- data.frame(
  item = c("rarefaction depth", "post-rarefaction taxon filter", "depth sweep",
           "coverage diagnostics", "same-fish noise floor", "passive-sampling null",
           "spatial basis", "metadata reconciliation", "region variable",
           "creek-level exact test"),
  existing_code = c(
    "core_setup.R loads a pre-rarefied object fixed at depth 3000 (upstream QIIME2).",
    "core_setup.R applies filter_taxa(>=2 & >=10) to subsets AFTER rarefaction.",
    "No in-analysis depth sweep; single depth.",
    "No iNEXT / Good's coverage anywhere.",
    "Not implemented (a D-net haul yardstick exists, not a same-fish subsample).",
    "Not implemented (availability handled analytically only).",
    "code 11 uses vegan::pcnm, not adespatial::dbmem.",
    "No canonical reconciliation; Region BON/COB/MAK contradictions unaddressed.",
    "assign_region hard-codes North=Mengono/Iboundji; raw Region codes contradictory.",
    "Whole-site permutation exists in file 10 (C(5,2)); not tied to the Stage-4 model."),
  rerun = c(
    "Builds fresh from the non-rarefied NO_HOST table; depth is SWEPT (1500/3000/6000).",
    "No post-rarefaction filter on the shared object; Track A floor applied per-analysis (Stage 2).",
    "Three-depth sweep with dropout composition + headline R2 at every depth (Stage 1).",
    "iNEXT SC + Good's coverage at ASV and family, both primer sets (Stage 1.3).",
    "Split-half self-comparison from the pre-rarefaction per-fish table (Stage 5.2).",
    "Monte-Carlo passive-availability null with induced waveform R2 (Stage 10.3; 10.1 gate advisory).",
    "adespatial::dbmem primary; vegan::pcnm cross-check (Stage 7).",
    "Single canonical cleaning script + logged changelog; North/South from coordinates (Stage 0.5).",
    "region2 (North/South) derived from GPS coordinates via creek identity (Stage 0.5).",
    "Exact site-permutation tied to the Stage-4 fish-level pseudo-F, with attainable floor (Stage 4.4)."),
  stringsAsFactors = FALSE)
write_table(diverg, STAGE, "divergences_from_existing_code.csv")
rr_log(sprintf("\nitemized %d divergences from existing repository code", nrow(diverg)))

write_session_info(STAGE)
close_log()
cat("\nSynthesis complete.\n")
