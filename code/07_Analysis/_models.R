# =============================================================================
# _models.R  --  ported audit-rerun infrastructure for the manuscript pipeline
#
# MIGRATION (2026-07): lifts the correct object/metadata/distance core from
# code/07_Analysis/diet_eod_rerun/ into the manuscript pipeline. Sourced by
# core_setup.R (after gut_analysis_2026_helpers.R) and by _reconcile_metadata.R.
#
# Provides:
#   * fixed analysis constants + logging/audit harness (RESULTS_ROOT retargeted
#     to output_data/07_Analysis/, NOT the rerun's diet_eod_rerun/ tree)
#   * deduped, vectorized pure math (clean_family_name is the P9-cleared NEW
#     policy: 2026-07-13 family-set diff found ZERO casualties vs OLD)
#   * fresh object builders: non-rarefied NO_HOST -> in-R rarefy(3000, seed) ->
#     Track A / Track B grains  (replaces the upstream .rarefied.qza input)
#   * distances on relative-abundance / presence-absence (required once the
#     Track A floor runs post-rarefaction; raw-count Bray is then invalid)
#   * marginal PERMANOVA, betadisper, and the creek-level exact site-perm test
#
# Design principle (spec Stage 2): the SHARED rarefied object is never taxon-
# filtered; the Track A prevalence floor is a per-analysis modeling choice, and
# distances are computed on proportions / p-a so tracks stay comparable.
# =============================================================================

suppressPackageStartupMessages({
  library(qiime2R); library(phyloseq); library(vegan)
  library(dplyr); library(tibble); library(readr); library(permute)
})

# repo root (reuse core_setup's `root` if already set; else find it)
if (!exists("root") || is.null(root)) {
  root <- rprojroot::find_root(rprojroot::has_file(".git") | rprojroot::is_git_root)
}

# ---- fixed analysis constants (pre-specified; analysis_plan_v2 Part II) ------
RERUN_SEED       <- 20260711L                       # fixed a priori; a date
SWEEP_DEPTHS     <- c(low = 1500L, mid = 3000L, high = 6000L)
ANALYSIS_DEPTH   <- unname(SWEEP_DEPTHS["mid"])      # 3000 = upstream driver depth
TRACKA_MIN_PREV  <- 2L                              # Track A ASV floor: >=2 samples
TRACKA_MIN_READS <- 10L                             #                and >=10 reads

# ---- results-directory + logging/audit harness ------------------------------
# NOTE: retargeted from the rerun's diet_eod_rerun/ tree to the OLD pipeline's
# output_data/07_Analysis/ convention (migration Phase 5 decision 4).
RESULTS_ROOT    <- file.path(root, "output_data", "07_Analysis")
CANON_META_PATH <- file.path(RESULTS_ROOT, "canonical_metadata.tsv")

stage_dir <- function(stage_name) {
  base <- file.path(RESULTS_ROOT, stage_name)
  for (sub in c("tables", "figures", "logs"))
    dir.create(file.path(base, sub), recursive = TRUE, showWarnings = FALSE)
  base
}
.rr_logcon <- new.env(parent = emptyenv())
open_log <- function(stage_name) {
  d <- stage_dir(stage_name)
  path <- file.path(d, "logs", paste0(stage_name, ".log"))
  con <- file(path, open = "wt"); .rr_logcon$con <- con; .rr_logcon$path <- path
  rr_log(sprintf("=== %s : log opened ===", stage_name))
  rr_log(sprintf("timestamp (system): %s", format(Sys.time())))
  invisible(path)
}
close_log <- function() {
  if (!is.null(.rr_logcon$con)) { rr_log("=== log closed ==="); close(.rr_logcon$con); .rr_logcon$con <- NULL }
}
rr_log <- function(...) {
  msg <- paste0(...); cat(msg, "\n")
  if (!is.null(.rr_logcon$con)) cat(msg, "\n", file = .rr_logcon$con)
  invisible(NULL)
}
rr_print <- function(x) { rr_log(paste(utils::capture.output(print(x)), collapse = "\n")); invisible(x) }
write_table <- function(df, stage_name, filename) {
  path <- file.path(stage_dir(stage_name), "tables", filename)
  utils::write.csv(df, path, row.names = FALSE)
  rr_log(sprintf("[written] %s (%d rows x %d cols)", path, nrow(df), ncol(df)))
  invisible(path)
}
write_session_info <- function(stage_name) {
  path <- file.path(stage_dir(stage_name), "session_info.txt")
  writeLines(utils::capture.output(sessionInfo()), path); invisible(path)
}
tag_finding <- function(stage_name, id, level, statement) {
  stopifnot(level %in% c("verified-by-execution", "verified-by-static-reading", "inferred"))
  path <- file.path(stage_dir(stage_name), "tables", "findings.csv")
  row <- data.frame(stage = stage_name, id = id, level = level, statement = statement,
                    stringsAsFactors = FALSE)
  if (file.exists(path)) row <- rbind(utils::read.csv(path, stringsAsFactors = FALSE), row)
  utils::write.csv(row, path, row.names = FALSE)
  rr_log(sprintf("[FINDING %s | %s] %s", id, level, statement)); invisible(path)
}

# ---- design constants (from site_coordinates.csv; verified in Stage 0.5) -----
# region2 is the analysis region (North/South), derived from creek identity via
# GPS coordinates -- NOT the internally-contradictory BON/COB/MAK Region codes.
CORE_CREEKS <- c("Mengono Creek", "Iboundji Creek", "Bambomo Creek", "Ipassa Creek")
CREEK_DESIGN <- tibble::tribble(
  ~creek,           ~region2,   ~pk_morph, ~role,
  "Mengono Creek",  "North",    "BP",      "core",
  "Iboundji Creek", "North",    "TP",      "core",
  "Bambomo Creek",  "South",    "BP",      "core",
  "Ipassa Creek",   "South",    "TP",      "core",
  "Bale Creek",     "Outlier",  "TP",      "outlier"   # ~330 km spatial outlier
)

# ---- deduped pure math (vectorized; override OLD helpers when sourced after) -

#' Normalize a locality/creek name: strip " Creek"/" River", fold Apassa->Ipassa.
normalize_locality <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\s+(Creek|River)$", "", x, ignore.case = TRUE)
  x <- ifelse(grepl("^apassa$", x, ignore.case = TRUE), "Ipassa", x)
  tools::toTitleCase(tolower(x))
}
#' Canonical creek label (adds back " Creek") for the five focal creeks.
canonical_creek <- function(locality_name) {
  base <- normalize_locality(locality_name)
  focal <- c("Mengono", "Iboundji", "Bambomo", "Ipassa", "Bale")
  ifelse(base %in% focal, paste0(base, " Creek"), locality_name)
}
#' P9-cleared clean_family_name (vectorized). Drops rank prefix + NCBI taxid
#' suffix; NA for unassigned/unclassified/uncultured/metagenome/blank. The
#' 2026-07-13 family-set diff confirmed this yields the SAME family set as OLD.
clean_family_name <- function(family_string) {
  x <- as.character(family_string)
  x <- sub("^[a-z]__", "", x); x <- sub("_[0-9]+$", "", x); x <- trimws(x)
  bad <- is.na(x) | x == "" |
    grepl("unassigned|unclassified|uncultured|metagenome|^NA$", x, ignore.case = TRUE)
  x[bad] <- NA_character_; x
}

#' Ivlev's E (saturating, density-sensitive; artifact demo only, spec 10.4).
ivlev_index <- function(r, p) { d <- r + p; ifelse(d == 0, NA_real_, (r - p) / d) }
#' Chesson's alpha (density-invariant electivity; the primary metric, spec 10.4).
chesson_alpha <- function(r, p) {
  ratio <- ifelse(p > 0, r / p, NA_real_); denom <- sum(ratio, na.rm = TRUE)
  if (!is.finite(denom) || denom == 0) return(rep(NA_real_, length(r)))
  ratio / denom
}
#' Jacobs' D (density-corrected Ivlev variant).
jacobs_index <- function(r, p) { d <- r + p - 2 * r * p; ifelse(d == 0, NA_real_, (r - p) / d) }

#' Good's coverage C = 1 - F1/N for one integer count vector.
goods_coverage <- function(counts) {
  counts <- counts[counts > 0]; N <- sum(counts); F1 <- sum(counts == 1)
  if (N == 0) return(NA_real_); 1 - F1 / N
}
#' Haversine great-circle distance (km).
haversine_km <- function(lon1, lat1, lon2, lat2) {
  R <- 6371.0088; to <- pi / 180
  dlat <- (lat2 - lat1) * to; dlon <- (lon2 - lon1) * to
  a <- sin(dlat/2)^2 + cos(lat1*to) * cos(lat2*to) * sin(dlon/2)^2
  2 * R * asin(pmin(1, sqrt(a)))
}
#' Tidy adonis2 term table (Df, R2, F, p).
tidy_adonis <- function(a) {
  df <- as.data.frame(a); df$term <- rownames(df); rownames(df) <- NULL
  df[, intersect(c("term", "Df", "SumOfSqs", "R2", "F", "Pr(>F)"), names(df))]
}

# ---- fresh object builders (non-rarefied NO_HOST -> in-R rarefy) -------------

.tab_path <- function(ps_n) file.path(root, "output_data", "06_Generate_Output",
  sprintf("primerset%d_all_p985_table_filtd_NO_HOST.qza", ps_n))
.tax_path <- function(ps_n) file.path(root, "output_data", "06_Generate_Output",
  sprintf("primerset%d_all_p985_taxa_filtd_ALL.qza", ps_n))

#' Load canonical (reconciled) metadata, keyed by sampleid, WITH compatibility
#' aliases so legacy 07-12 code (Locality_Name / Sample_Name / Region /
#' Parasite_status) keeps working against the canonical columns.
load_canonical_meta <- function() {
  if (!file.exists(CANON_META_PATH))
    stop("canonical_metadata.tsv not found. Run code/07_Analysis/_reconcile_metadata.R first.")
  m <- as.data.frame(readr::read_tsv(CANON_META_PATH, show_col_types = FALSE))
  m$Locality_Name   <- m$creek
  m$Sample_Name     <- m$sampleid
  m$Region          <- m$region2
  m$Parasite_status <- ifelse(is.na(m$Parasite), NA_character_,
                              ifelse(m$Parasite > 0, "Yes", "No"))
  m
}

#' Build a NON-rarefied phyloseq object for one primer set from the host-filtered
#' NO_HOST table + taxonomy + canonical metadata. Drops the stray "NA" column.
build_ps_raw <- function(ps_n, meta = load_canonical_meta()) {
  feat <- read_qza(.tab_path(ps_n))$data
  feat <- feat[, colnames(feat) != "NA", drop = FALSE]
  tax  <- read_qza(.tax_path(ps_n))$data %>% parse_taxonomy()
  keep <- intersect(colnames(feat), meta$sampleid)
  feat <- feat[, keep, drop = FALSE]
  m <- meta[match(keep, meta$sampleid), , drop = FALSE]; rownames(m) <- m$sampleid
  ps <- phyloseq(otu_table(as.matrix(feat), taxa_are_rows = TRUE),
                 tax_table(as.matrix(tax)), sample_data(m))
  prune_taxa(taxa_sums(ps) > 0, ps)
}

#' Rarefy to a common depth with a fixed seed (equal library sizes).
rarefy_to <- function(ps, depth = ANALYSIS_DEPTH, seed = RERUN_SEED) {
  suppressWarnings(rarefy_even_depth(ps, sample.size = depth, rngseed = seed,
                                     replace = FALSE, trimOTUs = TRUE, verbose = FALSE))
}

#' Collapse an ASV-level phyloseq to Family rank (Track B grain).
family_glom <- function(ps) {
  psf <- tax_glom(ps, taxrank = "Family", NArm = TRUE)
  fam <- clean_family_name(as.character(tax_table(psf)[, "Family"]))
  psf <- prune_taxa(!is.na(fam), psf)
  taxa_names(psf) <- make.unique(clean_family_name(as.character(tax_table(psf)[, "Family"])))
  psf
}

#' Track A ASV abundance floor (Stage 2). Applied PER ANALYSIS, never to the
#' shared object. Filtering after rarefaction unequalizes per-sample sums, so
#' Track A distances must be computed on proportions / presence downstream.
track_A_filter <- function(ps, min_prev = TRACKA_MIN_PREV, min_reads = TRACKA_MIN_READS) {
  filter_taxa(ps, function(x) sum(x > 0) >= min_prev && sum(x) >= min_reads, TRUE)
}

# ---- convenient subsetters (operate on canonical metadata columns) ----------
subset_pk        <- function(ps) subset_samples(ps, is_pk)
subset_pk_core   <- function(ps) subset_samples(ps, pk_core)
subset_pk_design <- function(ps) subset_samples(ps, pk_core | (is_pk & role == "outlier"))
subset_bale      <- function(ps) subset_samples(ps, creek == "Bale Creek")

#' P. kingsleyae CORE-creek model object at a grain. "family" -> Track B glom;
#' "asv" -> Track A floor. Prunes to complete cases on the Stage-4 covariates.
MODEL_VARS <- c("Waveform_Type", "region2", "Sex", "body_size", "Parasite")
pk_core_model_ps <- function(ps, grain = c("family", "asv")) {
  grain <- match.arg(grain)
  psx <- subset_pk_core(ps)
  psx <- if (grain == "family") family_glom(psx) else track_A_filter(psx)
  sd <- as(sample_data(psx), "data.frame")
  keep <- rownames(sd)[stats::complete.cases(sd[, MODEL_VARS, drop = FALSE])]
  psx <- prune_samples(keep, psx); psx <- prune_taxa(taxa_sums(psx) > 0, psx)
  sample_data(psx)$Parasite <- factor(sample_data(psx)$Parasite)
  psx
}

#' Build rarefied ps1/ps2 (+ raw) at a given depth. Returns a list.
rr_objects <- function(depth = ANALYSIS_DEPTH, meta = load_canonical_meta()) {
  raw1 <- build_ps_raw(1, meta); raw2 <- build_ps_raw(2, meta)
  list(depth = depth, raw = list(ps1 = raw1, ps2 = raw2),
       rare = list(ps1 = rarefy_to(raw1, depth), ps2 = rarefy_to(raw2, depth)))
}

# ---- distances + models (on proportions / presence-absence) -----------------
otu_prop_matrix <- function(ps) {
  m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m)
  rs <- rowSums(m); rs[rs == 0] <- 1; m / rs
}
otu_pa_matrix <- function(ps) {
  m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m); (m > 0) * 1
}
diet_dist <- function(ps, metric = c("bray", "jaccard")) {
  metric <- match.arg(metric)
  if (metric == "bray") vegdist(otu_prop_matrix(ps), method = "bray")
  else vegdist(otu_pa_matrix(ps), method = "jaccard", binary = TRUE)
}
complete_cases_ps <- function(ps, vars) {
  sd <- as(sample_data(ps), "data.frame")
  keep <- rownames(sd)[stats::complete.cases(sd[, vars, drop = FALSE])]
  prune_taxa(taxa_sums(prune_samples(keep, ps)) > 0, prune_samples(keep, ps))
}
meta_df <- function(ps) as(sample_data(ps), "data.frame")

#' Marginal (Type III) PERMANOVA -> tidy term table.
marginal_adonis <- function(dist, meta, rhs, nperm = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  a <- adonis2(stats::as.formula(paste("dist ~", rhs)), data = meta,
               permutations = nperm, by = "margin")
  tidy_adonis(a)
}
#' betadisper + permutest per factor (heterogeneous dispersion => centroid claim
#' cannot be read cleanly; spec 4.3). NA/1-level safe.
betadisper_all <- function(dist, meta, factors, nperm = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  do.call(rbind, lapply(factors, function(f) {
    g <- meta[[f]]; ok <- !is.na(g)
    if (length(unique(g[ok])) < 2)
      return(data.frame(factor = f, disp_F = NA, disp_p = NA, note = "fewer than 2 levels"))
    d <- as.dist(as.matrix(dist)[ok, ok])
    pt <- permutest(betadisper(d, factor(g[ok])), permutations = nperm)
    data.frame(factor = f, disp_F = pt$tab[1, "F"], disp_p = pt$tab[1, "Pr(>F)"], note = "")
  }))
}
#' Exact site-permutation test (spec 4.4): waveform is a creek-level property;
#' permute whole creeks, rank the true labeling, report the attainable floor.
exact_site_perm_test <- function(dist, meta, group_col = "Waveform_Type", site_col = "creek") {
  D <- as.matrix(dist)
  ok <- !is.na(meta[[group_col]]) & !is.na(meta[[site_col]])
  D <- D[ok, ok]; meta <- meta[ok, , drop = FALSE]
  site <- as.character(meta[[site_col]]); grp <- as.character(meta[[group_col]])
  creek_grp <- tapply(grp, site, function(x) unique(x))
  if (any(vapply(creek_grp, length, integer(1)) != 1))
    stop("exact_site_perm_test: a creek carries >1 group; not creek-level.")
  creek_grp <- unlist(creek_grp); creeks <- names(creek_grp); C <- length(creeks)
  groups <- unique(creek_grp)
  if (length(groups) != 2) stop("exact_site_perm_test: need exactly 2 groups.")
  n_g1 <- sum(creek_grp == groups[1])
  pseudoF <- function(lab_by_creek) {
    g <- factor(lab_by_creek[site])
    adonis2(as.dist(D) ~ g, permutations = 0, by = NULL)$F[1]
  }
  F_obs <- pseudoF(creek_grp)
  combos <- utils::combn(creeks, n_g1, simplify = FALSE)
  Fs <- vapply(combos, function(sel) {
    lab <- setNames(rep(groups[2], C), creeks); lab[sel] <- groups[1]; pseudoF(lab)
  }, numeric(1))
  list(F_obs = F_obs, p_exact = mean(Fs >= F_obs), n_partitions = length(Fs),
       floor_p = 1 / length(Fs), creeks = creeks, creek_grp = creek_grp)
}
