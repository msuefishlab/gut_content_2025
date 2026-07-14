# =============================================================================
# _setup.R  --  fresh phyloseq object builder for the diet/EOD rerun
#
# Independent of core_setup.R. Builds objects from the PRE-RAREFACTION,
# host-filtered, per-fish tables and re-derives rarefaction / filtering here so
# that no prior threshold is inherited (analysis_plan_v2.md, Stage 0/1/2).
#
# Inputs consumed:
#   output_data/06_Generate_Output/primerset{1,2}_all_p985_table_filtd_NO_HOST.qza
#   output_data/06_Generate_Output/primerset{1,2}_all_p985_taxa_filtd_ALL.qza
#   output_data/07_Analysis/diet_eod_rerun/canonical_metadata.tsv  (from Stage 0.5)
# =============================================================================

suppressPackageStartupMessages({
  library(qiime2R)
  library(phyloseq)
  library(vegan)
  library(dplyr)
  library(tibble)
  library(readr)
})

# helpers live next to this file
.setup_dir <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NA)
if (is.na(.setup_dir) || is.null(.setup_dir)) {
  .setup_dir <- file.path(RERUN_ROOT, "code", "07_Analysis", "diet_eod_rerun")
}
if (!exists("rr_log")) source(file.path(.setup_dir, "_helpers.R"))

# ---- fixed analysis constants (pre-specified; Part II) ---------------------
SWEEP_DEPTHS   <- c(low = 1500L, mid = 3000L, high = 6000L)  # Stage 1 sweep
ANALYSIS_DEPTH <- unname(SWEEP_DEPTHS["mid"])                 # 3000 = prior depth

# Track A ASV abundance floor (Stage 2; pre-specified, then fixed by Rule 1):
# keep ASVs present in >= TRACKA_MIN_PREV samples AND >= TRACKA_MIN_READS reads.
TRACKA_MIN_PREV  <- 2L
TRACKA_MIN_READS <- 10L

# CANON_META_PATH is defined in _helpers.R (shared with Stage 0.5).

# ---- raw-table loaders ------------------------------------------------------

.tab_path <- function(ps_n) file.path(
  RERUN_ROOT, "output_data", "06_Generate_Output",
  sprintf("primerset%d_all_p985_table_filtd_NO_HOST.qza", ps_n))
.tax_path <- function(ps_n) file.path(
  RERUN_ROOT, "output_data", "06_Generate_Output",
  sprintf("primerset%d_all_p985_taxa_filtd_ALL.qza", ps_n))

#' Load the canonical (reconciled) metadata as a data.frame keyed by sampleid.
load_canonical_meta <- function() {
  if (!file.exists(CANON_META_PATH)) {
    stop("canonical_metadata.tsv not found. Run 00_reconcile_metadata.R first.")
  }
  readr::read_tsv(CANON_META_PATH, show_col_types = FALSE) %>%
    as.data.frame()
}

#' Build a NON-rarefied phyloseq object for one primer set from the host-filtered
#' per-fish NO_HOST table + taxonomy + canonical metadata.
#' Drops the stray "NA" fish column and any sample lacking canonical metadata.
build_ps_raw <- function(ps_n, meta = load_canonical_meta()) {
  feat <- read_qza(.tab_path(ps_n))$data
  feat <- feat[, colnames(feat) != "NA", drop = FALSE]  # stray grouping artifact
  tax  <- read_qza(.tax_path(ps_n))$data %>% parse_taxonomy()

  keep <- intersect(colnames(feat), meta$sampleid)
  feat <- feat[, keep, drop = FALSE]
  m <- meta[match(keep, meta$sampleid), , drop = FALSE]
  rownames(m) <- m$sampleid

  OTU <- otu_table(as.matrix(feat), taxa_are_rows = TRUE)
  TAX <- tax_table(as.matrix(tax))
  MET <- sample_data(m)
  ps  <- phyloseq(OTU, TAX, MET)
  ps  <- prune_taxa(taxa_sums(ps) > 0, ps)
  ps
}

#' Rarefy to a common depth with a fixed seed (equal library sizes by
#' construction). replace = FALSE; drops samples below `depth`. trimOTUs removes
#' taxa that become all-zero AFTER subsampling -- this does NOT unequalize the
#' retained samples (each still sums to exactly `depth`).
rarefy_to <- function(ps, depth, seed = RERUN_SEED) {
  suppressWarnings(
    rarefy_even_depth(ps, sample.size = depth, rngseed = seed,
                      replace = FALSE, trimOTUs = TRUE, verbose = FALSE)
  )
}

#' Collapse an ASV-level phyloseq to Family rank (Track B grain).
#' Uses tax_glom(NArm = TRUE) then relabels taxa with clean family names.
family_glom <- function(ps) {
  psf <- tax_glom(ps, taxrank = "Family", NArm = TRUE)
  fam <- clean_family_name(as.character(tax_table(psf)[, "Family"]))
  keep <- !is.na(fam)
  psf <- prune_taxa(keep, psf)
  taxa_names(psf) <- make.unique(clean_family_name(
    as.character(tax_table(psf)[, "Family"])))
  psf
}

#' Track A ASV abundance floor (Stage 2). Applied PER ANALYSIS, never to a shared
#' object. Note: filtering after rarefaction makes per-sample sums unequal, so
#' Track A distances are computed on relative abundances / presence downstream.
track_A_filter <- function(ps, min_prev = TRACKA_MIN_PREV,
                           min_reads = TRACKA_MIN_READS) {
  filter_taxa(ps, function(x) sum(x > 0) >= min_prev && sum(x) >= min_reads, TRUE)
}

# ---- convenient subsetters (operate on canonical metadata columns) ----------

subset_pk        <- function(ps) subset_samples(ps, is_pk)
subset_pk_core   <- function(ps) subset_samples(ps, pk_core)   # 4 core creeks
subset_pk_design <- function(ps) subset_samples(ps, pk_core | (is_pk & role == "outlier"))
subset_bale      <- function(ps) subset_samples(ps, creek == "Bale Creek")

#' Build the P. kingsleyae CORE-creek model object at a given grain.
#' grain "family" collapses to family (Track B); grain "asv" applies the Track A
#' prevalence floor. Prunes to complete cases on the Stage-4 model covariates and
#' codes Parasite as a factor. Used by Stage 1 (headline sweep) and Stage 4.
MODEL_VARS <- c("Waveform_Type", "region2", "Sex", "body_size", "Parasite")

pk_core_model_ps <- function(ps, grain = c("family", "asv")) {
  grain <- match.arg(grain)
  psx <- subset_pk_core(ps)
  psx <- if (grain == "family") family_glom(psx) else track_A_filter(psx)
  # complete cases on model covariates
  sd <- as(sample_data(psx), "data.frame")
  keep <- rownames(sd)[stats::complete.cases(sd[, MODEL_VARS, drop = FALSE])]
  psx <- prune_samples(keep, psx)
  psx <- prune_taxa(taxa_sums(psx) > 0, psx)
  sample_data(psx)$Parasite <- factor(sample_data(psx)$Parasite)
  psx
}

#' One call to build rarefied ps1/ps2 (+ raw) at a given depth. Returns a list.
rr_objects <- function(depth = ANALYSIS_DEPTH, meta = load_canonical_meta()) {
  raw1 <- build_ps_raw(1, meta); raw2 <- build_ps_raw(2, meta)
  list(
    depth = depth,
    raw = list(ps1 = raw1, ps2 = raw2),
    rare = list(ps1 = rarefy_to(raw1, depth), ps2 = rarefy_to(raw2, depth))
  )
}
