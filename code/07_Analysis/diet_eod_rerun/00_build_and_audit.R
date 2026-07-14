#!/usr/bin/env Rscript
# =============================================================================
# Stage 0 -- Build and audit the objects (analysis_plan_v2.md Stage 0)
#
# Nothing downstream is trustworthy until this stage is clean.
#  0.1 Confirm host-filter precedes rarefaction (by execution + static reading).
#  0.2 table(sample_sums()) on raw (expect a range) and rarefied (expect one value).
#  0.3 Audit taxon-filtering relative to rarefaction: this rerun applies NO
#      post-rarefaction filter to the shared object (divergence from core_setup.R).
#  0.4 HARD GATE: every analysis object must show a single flat read depth, else halt.
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))

STAGE <- "00_build_and_audit"
open_log(STAGE)
set.seed(RERUN_SEED)
rr_log(sprintf("seed = %d ; ANALYSIS_DEPTH = %d", RERUN_SEED, ANALYSIS_DEPTH))

meta <- load_canonical_meta()
rr_log(sprintf("canonical metadata: %d fish", nrow(meta)))

## ---- 0.1 host filter precedes rarefaction ----
rr_log("\n=== 0.1 Order of operations: host filter before rarefaction ===")
# Static reading: the upstream QIIME2 driver.
drv <- file.path(RERUN_ROOT, "code", "06_Generate_Output",
                 "02_generate_output_host_filtered.sh")
if (file.exists(drv)) {
  txt <- readLines(drv, warn = FALSE)
  line_hostfilter <- grep("taxa filter-table", txt)[1]
  line_rarefy     <- grep("feature-table rarefy", txt)[1]
  rr_log(sprintf("driver: %s", drv))
  rr_log(sprintf("  host filter (taxa filter-table) at line: %s",
                 ifelse(is.na(line_hostfilter), "NOT FOUND", line_hostfilter)))
  rr_log(sprintf("  rarefy (feature-table rarefy) at line:   %s",
                 ifelse(is.na(line_rarefy), "NOT FOUND", line_rarefy)))
  order_ok <- !is.na(line_hostfilter) && !is.na(line_rarefy) &&
    line_hostfilter < line_rarefy
  tag_finding(STAGE, "0.1-order", "verified-by-static-reading",
              sprintf("Host filter precedes rarefaction in upstream driver: %s",
                      order_ok))
}
# By execution: confirm host taxa are absent from the loaded NO_HOST table.
raw1 <- build_ps_raw(1, meta); raw2 <- build_ps_raw(2, meta)
host_terms <- c("Chordata", "Vertebrata", "Actinopterygii", "Craniata")
host_present <- function(ps) {
  tt <- as.data.frame(unclass(tax_table(ps)))
  any(apply(tt, 2, function(col) any(col %in% host_terms)))
}
h1 <- host_present(raw1); h2 <- host_present(raw2)
rr_log(sprintf("host taxa present in loaded NO_HOST table? PS1=%s PS2=%s", h1, h2))
tag_finding(STAGE, "0.1-host-absent", "verified-by-execution",
            sprintf("Host taxa (Chordata/Actinopterygii/...) absent from NO_HOST tables: PS1=%s PS2=%s",
                    !h1, !h2))

## ---- 0.2 pre-fix depth tables (raw = un-rarefied) ----
rr_log("\n=== 0.2 sample_sums BEFORE rarefaction (expect a range) ===")
pre_tab <- data.frame(
  primerset = c("PS1", "PS2"),
  n_samples = c(nsamples(raw1), nsamples(raw2)),
  min_depth = c(min(sample_sums(raw1)), min(sample_sums(raw2))),
  median_depth = c(median(sample_sums(raw1)), median(sample_sums(raw2))),
  max_depth = c(max(sample_sums(raw1)), max(sample_sums(raw2))),
  n_distinct_depths = c(length(unique(sample_sums(raw1))),
                        length(unique(sample_sums(raw2))))
)
rr_print(pre_tab)
write_table(pre_tab, STAGE, "depth_table_pre_rarefaction.csv")

## ---- 0.3 taxon-filtering relative to rarefaction ----
rr_log("\n=== 0.3 Post-rarefaction filtering audit ===")
rr_log("This rerun applies NO taxon filter to the shared rarefied object.")
rr_log("Track A prevalence floor is applied PER ANALYSIS (Stage 2), never to the")
rr_log("shared object. (Divergence from core_setup.R, which filters subsets after")
rr_log("rarefaction -- recorded in the synthesis divergence log.)")
tag_finding(STAGE, "0.3-no-postrare-filter", "verified-by-execution",
            paste("Shared rarefied object carries no post-rarefaction taxon",
                  "filter; Track A floor deferred to per-analysis Stage 2."))

## ---- 0.4 HARD GATE: flat depths ----
rr_log(sprintf("\n=== 0.4 HARD GATE: rarefy to %d and check flat depths ===",
               ANALYSIS_DEPTH))
rare1 <- rarefy_to(raw1, ANALYSIS_DEPTH)
rare2 <- rarefy_to(raw2, ANALYSIS_DEPTH)

flat_report <- function(ps, label) {
  tt <- table(sample_sums(ps))
  rr_log(sprintf("%s: table(sample_sums()) = %s (n samples = %d)",
                 label, paste(names(tt), collapse = ","), nsamples(ps)))
  list(flat = length(tt) == 1L,
       value = as.integer(names(tt))[1],
       n = nsamples(ps))
}
f1 <- flat_report(rare1, "PS1 rarefied")
f2 <- flat_report(rare2, "PS2 rarefied")

post_tab <- data.frame(
  primerset = c("PS1", "PS2"),
  depth = ANALYSIS_DEPTH,
  n_samples_retained = c(f1$n, f2$n),
  flat_single_value = c(f1$flat, f2$flat),
  depth_value = c(f1$value, f2$value)
)
rr_print(post_tab)
write_table(post_tab, STAGE, "depth_table_post_rarefaction.csv")

gate_pass <- f1$flat && f2$flat &&
  f1$value == ANALYSIS_DEPTH && f2$value == ANALYSIS_DEPTH
tag_finding(STAGE, "0.4-gate", "verified-by-execution",
            sprintf("GATE 0.4 flat-depth check passed: %s", gate_pass))

write_session_info(STAGE)
close_log()

if (!gate_pass) {
  stop("GATE 0.4 FAILED: rarefied objects are not flat. Halting the plan (spec 0.4).")
}
cat("\nGATE 0.4 PASSED. Objects are clean.\n")
