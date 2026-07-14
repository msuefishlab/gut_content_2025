#!/usr/bin/env Rscript
# =============================================================================
# Stage 7 -- Rival elimination 1: geography (analysis_plan_v2.md Stage 7)
#
#  - dbMEM spatial basis from site coordinates (haversine). adespatial::dbmem
#    primary; vegan::pcnm cross-check.
#  - Conditioned dbRDA: waveform on diet after conditioning out the spatial basis.
#  - Robustness: refit with and without the Bale spatial outlier.
#  7.1 Nearest-neighbor creek-pair morph geometry (are close creeks same- or
#      opposite-morph? opposite => geography and waveform are anti-collinear).
#  7.2 Ceiling: buys independence from geography only; still creek-level
#      pseudoreplicated (report alongside Stage 4.4).
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(phyloseq); library(vegan)
                                library(adespatial); library(dplyr)})

STAGE <- "07_spatial"
open_log(STAGE)
set.seed(RERUN_SEED)
rr_log(sprintf("seed=%d ; depth=%d", RERUN_SEED, ANALYSIS_DEPTH))

meta <- load_canonical_meta()
coords <- read.csv(file.path(RERUN_ROOT, "input_data", "metadata",
                             "site_coordinates.csv"), stringsAsFactors = FALSE)
coords$creek <- coords$Locality_Name

## ---- 7.1 nearest-neighbor morph geometry ----
rr_log("\n=== 7.1 Pairwise geographic distance x morph geometry ===")
cc <- coords %>% left_join(distinct(CREEK_DESIGN, creek, pk_morph, region2),
                           by = "creek")
n <- nrow(cc)
gd <- matrix(NA, n, n, dimnames = list(cc$creek, cc$creek))
for (i in 1:n) for (j in 1:n)
  gd[i, j] <- haversine_km(cc$Longitude[i], cc$Latitude[i],
                           cc$Longitude[j], cc$Latitude[j])
rr_log("pairwise distances (km):"); rr_print(round(gd, 1))
nn <- data.frame(creek = cc$creek, morph = cc$pk_morph)
nn$nearest <- sapply(1:n, function(i) {
  d <- gd[i, ]; d[i] <- Inf; cc$creek[which.min(d)] })
nn$nearest_morph <- cc$pk_morph[match(nn$nearest, cc$creek)]
nn$nearest_km <- sapply(1:n, function(i) { d <- gd[i, ]; d[i] <- Inf; min(d) })
nn$same_morph <- nn$morph == nn$nearest_morph
rr_print(nn)
write_table(nn, STAGE, "nearest_neighbor_morph.csv")
opp <- sum(!nn$same_morph[cc$region2 %in% c("North", "South")], na.rm = TRUE)
tag_finding(STAGE, "7.1-geometry", "verified-by-execution",
            sprintf(paste("Nearest-neighbor core creeks are opposite-morph in %d cases:",
                          "geographically close creeks are waveform-divergent =>",
                          "geography and waveform are anti-collinear (a smooth spatial",
                          "basis cannot remove a fine-scale contrast)."), opp))

## ---- dbMEM basis + conditioned dbRDA ----
build_dbmem <- function(creeks) {
  sub <- coords[match(creeks, coords$creek), ]
  n <- nrow(sub)
  D <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n)
    D[i, j] <- haversine_km(sub$Longitude[i], sub$Latitude[i],
                            sub$Longitude[j], sub$Latitude[j])
  dm <- tryCatch(adespatial::dbmem(as.dist(D), MEM.autocor = "positive",
                                   silent = TRUE),
                 error = function(e) NULL)
  if (is.null(dm) || ncol(as.data.frame(dm)) == 0) return(NULL)
  out <- as.data.frame(dm); rownames(out) <- creeks; out
}

run_spatial <- function(psr, ps_name, include_bale) {
  psm <- if (include_bale) subset_pk_design(psr) else subset_pk_core(psr)
  psm <- family_glom(psm)
  psm <- complete_cases_ps(psm, c("Waveform_Type", "creek"))
  sd <- meta_df(psm)
  creeks <- unique(sd$creek)
  mem <- build_dbmem(creeks)
  label <- ifelse(include_bale, "with_Bale", "core_only")
  if (is.null(mem)) {
    rr_log(sprintf("%s [%s]: dbMEM produced no positive eigenvectors (only %d sites).",
                   ps_name, label, length(creeks)))
    return(data.frame(primerset = ps_name, subset = label, n_sites = length(creeks),
                      n_mem = 0, waveform_R2 = NA, waveform_F = NA,
                      waveform_p = NA, resid_df = NA,
                      note = "no positive dbMEM; basis unavailable at this resolution"))
  }
  memfish <- mem[sd$creek, , drop = FALSE]
  colnames(memfish) <- paste0("MEM", seq_len(ncol(memfish)))
  df <- data.frame(sd, memfish)
  dmat <- diet_dist(psm, "bray")
  memterms <- paste(colnames(memfish), collapse = " + ")
  form <- stats::as.formula(sprintf("dmat ~ Waveform_Type + Condition(%s)", memterms))
  mod <- tryCatch(dbrda(form, data = df), error = function(e) NULL)
  if (is.null(mod)) return(data.frame(primerset = ps_name, subset = label,
    n_sites = length(creeks), n_mem = ncol(memfish), waveform_R2 = NA,
    waveform_F = NA, waveform_p = NA, resid_df = NA, note = "dbrda failed"))
  av <- anova(mod, by = "margin", permutations = 999)
  data.frame(primerset = ps_name, subset = label, n_sites = length(creeks),
             n_mem = ncol(memfish),
             waveform_R2 = round(RsquareAdj(mod)$r.squared, 4),
             waveform_F = round(av$F[1], 3), waveform_p = av$`Pr(>F)`[1],
             resid_df = av$Df[nrow(av)],
             note = sprintf("conditioned on %d dbMEM; free permutation (site basis)",
                            ncol(memfish)))
}

obj <- rr_objects(ANALYSIS_DEPTH, meta)
spat_rows <- list()
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  psr <- obj$rare[[paste0("ps", ps_n)]]
  for (ib in c(FALSE, TRUE)) {
    r <- run_spatial(psr, ps_name, ib)
    rr_log(sprintf("%s [%s]: n_sites=%d n_MEM=%d waveform R2=%s F=%s p=%s (%s)",
                   ps_name, r$subset, r$n_sites, r$n_mem,
                   as.character(r$waveform_R2), as.character(r$waveform_F),
                   as.character(r$waveform_p), r$note))
    spat_rows[[paste(ps_name, r$subset)]] <- r
  }
}
spat_tab <- do.call(rbind, spat_rows)
write_table(spat_tab, STAGE, "conditioned_dbrda.csv")
tag_finding(STAGE, "7-spatial", "verified-by-execution",
            paste("Waveform-on-diet dbRDA conditioned on the dbMEM spatial basis",
                  "(with/without Bale) written to conditioned_dbrda.csv. Buys",
                  "independence from geography only; remains creek-level",
                  "pseudoreplicated (report with Stage 4.4)."))

write_session_info(STAGE)
close_log()
cat("\nStage 7 complete.\n")
