# =============================================================================
# _helpers.R  --  shared, threshold-free utilities for the diet/EOD rerun
#
# This file implements the audit-oriented rerun specified in analysis_plan_v2.md.
# It is DELIBERATELY independent of code/07_Analysis/core_setup.R: the rerun does
# not inherit any prior rarefaction depth, prevalence floor, or filtering choice.
# Only pure math / string utilities are carried over from
# gut_analysis_2026_helpers.R (their behaviour, not their embedded thresholds).
#
# American spelling throughout (per spec I.4.5).
# =============================================================================

# ---- results-directory + logging infrastructure ----------------------------

# Repository root (works regardless of the caller's working directory).
.rr_root <- function() {
  r <- tryCatch(rprojroot::find_root(rprojroot::has_file(".git") | rprojroot::is_git_root),
                error = function(e) NULL)
  if (is.null(r)) r <- "/Users/jasongallant/Desktop/for_github/gut_content_2025"
  r
}

RERUN_ROOT    <- .rr_root()
RESULTS_ROOT  <- file.path(RERUN_ROOT, "output_data", "07_Analysis", "diet_eod_rerun")
CANON_META_PATH <- file.path(RESULTS_ROOT, "canonical_metadata.tsv")

#' Create (if needed) and return a stage results directory with tables/figures/logs.
stage_dir <- function(stage_name) {
  base <- file.path(RESULTS_ROOT, stage_name)
  for (sub in c("tables", "figures", "logs")) {
    dir.create(file.path(base, sub), recursive = TRUE, showWarnings = FALSE)
  }
  base
}

#' Open a per-stage text log. Everything cat()'d through rr_log() is teed to it.
.rr_logcon <- new.env(parent = emptyenv())
open_log <- function(stage_name) {
  d <- stage_dir(stage_name)
  path <- file.path(d, "logs", paste0(stage_name, ".log"))
  con <- file(path, open = "wt")
  .rr_logcon$con <- con
  .rr_logcon$path <- path
  rr_log(sprintf("=== %s : log opened ===", stage_name))
  rr_log(sprintf("timestamp (system): %s", format(Sys.time())))
  invisible(path)
}
close_log <- function() {
  if (!is.null(.rr_logcon$con)) {
    rr_log("=== log closed ===")
    close(.rr_logcon$con); .rr_logcon$con <- NULL
  }
}
#' Print to console AND to the open stage log.
rr_log <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  if (!is.null(.rr_logcon$con)) cat(msg, "\n", file = .rr_logcon$con)
  invisible(NULL)
}
#' Capture a printed object into the log too (e.g. tables).
rr_print <- function(x) {
  out <- paste(utils::capture.output(print(x)), collapse = "\n")
  rr_log(out)
  invisible(x)
}

#' Write a data.frame as CSV into a stage's tables/ dir and log the path.
write_table <- function(df, stage_name, filename) {
  d <- stage_dir(stage_name)
  path <- file.path(d, "tables", filename)
  utils::write.csv(df, path, row.names = FALSE)
  rr_log(sprintf("[written] %s (%d rows x %d cols)", path, nrow(df), ncol(df)))
  invisible(path)
}

#' Save session info for a stage (reproducibility trail).
write_session_info <- function(stage_name) {
  d <- stage_dir(stage_name)
  path <- file.path(d, "session_info.txt")
  writeLines(utils::capture.output(sessionInfo()), path)
  invisible(path)
}

#' Tag a finding by verification level (spec I.4.3 / Part V).
#' level in { "verified-by-execution", "verified-by-static-reading", "inferred" }
tag_finding <- function(stage_name, id, level, statement) {
  stopifnot(level %in% c("verified-by-execution", "verified-by-static-reading", "inferred"))
  d <- stage_dir(stage_name)
  path <- file.path(d, "tables", "findings.csv")
  row <- data.frame(stage = stage_name, id = id, level = level,
                    statement = statement, stringsAsFactors = FALSE)
  if (file.exists(path)) {
    prev <- utils::read.csv(path, stringsAsFactors = FALSE)
    row <- rbind(prev, row)
  }
  utils::write.csv(row, path, row.names = FALSE)
  rr_log(sprintf("[FINDING %s | %s] %s", id, level, statement))
  invisible(path)
}

# ---- fixed seeds (logged; spec Part II) ------------------------------------
RERUN_SEED <- 20260711L   # fixed a priori; a date, carries no prior expectation

# ---- design constants (from site_coordinates.csv; verified empirically in 00)
# Canonical creek -> region2 (North / South / Outlier) and P. kingsleyae morph.
# region2 is the analysis "region" (two regions each containing both morphs in
# different creeks). It is derived from creek identity via GPS coordinates, NOT
# from the internally-contradictory BON/COB/MAK Region codes in the raw metadata.
CORE_CREEKS <- c("Mengono Creek", "Iboundji Creek", "Bambomo Creek", "Ipassa Creek")
CREEK_DESIGN <- tibble::tribble(
  ~creek,           ~region2,   ~pk_morph, ~role,
  "Mengono Creek",  "North",    "BP",      "core",
  "Iboundji Creek", "North",    "TP",      "core",
  "Bambomo Creek",  "South",    "BP",      "core",
  "Ipassa Creek",   "South",    "TP",      "core",
  "Bale Creek",     "Outlier",  "TP",      "outlier"   # ~330 km spatial outlier
)

# ---- pure string / taxonomy utilities (adapted, threshold-free) ------------

#' Normalize a locality/creek name: strip " Creek"/" River", fold Apassa->Ipassa,
#' title-case, trim. (Adapted from gut_analysis_2026_helpers.R::normalize_locality.)
normalize_locality <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("\\s+(Creek|River)$", "", x, ignore.case = TRUE)
  x <- ifelse(grepl("^apassa$", x, ignore.case = TRUE), "Ipassa", x)
  tools::toTitleCase(tolower(x))
}

#' Canonical creek label (adds back " Creek") for the five focal creeks; other
#' localities keep their normalized bare name.
canonical_creek <- function(locality_name) {
  base <- normalize_locality(locality_name)
  focal <- c("Mengono", "Iboundji", "Bambomo", "Ipassa", "Bale")
  ifelse(base %in% focal, paste0(base, " Creek"), locality_name)
}

#' Clean a QIIME2 family string to a bare family name; NA if unassigned/blank.
#' Handles this pipeline's format "f__Hydroptilidae_57995" (rank prefix + NCBI
#' taxid suffix). (Adapted from clean_family_name.)
clean_family_name <- function(family_string) {
  x <- as.character(family_string)
  x <- sub("^[a-z]__", "", x)             # drop rank prefix f__
  x <- sub("_[0-9]+$", "", x)             # drop trailing _<ncbi taxid>
  x <- trimws(x)
  bad <- is.na(x) | x == "" | grepl("unassigned|unclassified|uncultured|metagenome|^NA$",
                                    x, ignore.case = TRUE)
  x[bad] <- NA_character_
  x
}

# ---- electivity indices (density (in)variant); adapted verbatim in behaviour --

#' Ivlev's electivity E = (r - p)/(r + p).  Saturates at +/-1; density-sensitive.
#' Shown only to demonstrate the artifact (spec 10.4); NOT used for inference.
ivlev_index <- function(r, p) {
  d <- r + p
  ifelse(d == 0, NA_real_, (r - p) / d)
}

#' Chesson's alpha (density-invariant electivity), vectorized over taxa.
#' r = diet proportions, p = availability proportions (each sums to ~1).
#' alpha_i = (r_i / p_i) / sum_j (r_j / p_j).  Primary electivity metric (10.4).
chesson_alpha <- function(r, p) {
  ratio <- ifelse(p > 0, r / p, NA_real_)
  denom <- sum(ratio, na.rm = TRUE)
  if (!is.finite(denom) || denom == 0) return(rep(NA_real_, length(r)))
  ratio / denom
}

#' Jacobs' D = (r - p)/(r + p - 2 r p).  Density-corrected Ivlev variant.
jacobs_index <- function(r, p) {
  d <- r + p - 2 * r * p
  ifelse(d == 0, NA_real_, (r - p) / d)
}

# ---- small numeric helpers -------------------------------------------------

#' Good's coverage estimator for one sample's integer count vector:
#'   C = 1 - F1 / N,  F1 = number of singletons, N = total reads.
#' (Computed directly; does not require iNEXT.)
goods_coverage <- function(counts) {
  counts <- counts[counts > 0]
  N  <- sum(counts)
  F1 <- sum(counts == 1)
  if (N == 0) return(NA_real_)
  1 - F1 / N
}

#' Haversine great-circle distance (km) between two lon/lat points.
haversine_km <- function(lon1, lat1, lon2, lat2) {
  R <- 6371.0088
  to <- pi / 180
  dlat <- (lat2 - lat1) * to; dlon <- (lon2 - lon1) * to
  a <- sin(dlat/2)^2 + cos(lat1*to) * cos(lat2*to) * sin(dlon/2)^2
  2 * R * asin(pmin(1, sqrt(a)))
}

#' Pretty one-line adonis2 term summary as a data.frame (Df, R2, F, p).
tidy_adonis <- function(a) {
  df <- as.data.frame(a)
  df$term <- rownames(df)
  rownames(df) <- NULL
  keep <- intersect(c("term", "Df", "SumOfSqs", "R2", "F", "Pr(>F)"), names(df))
  df[, keep]
}
