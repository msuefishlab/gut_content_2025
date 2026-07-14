# =============================================================================
# RETIRE — no manuscript claim (PIPELINE_DIFF §7B / §3B).
#
# Each region has exactly ONE BP creek and ONE TP creek, so "waveform within
# region" IS a single creek contrast with zero residual creek-level df — aliased
# with creek by construction. These WILL return significant p and mimic
# within-region confirmation; if shown at all, label "a creek contrast, shown
# for completeness," NEVER within-region replication.
#
# -----------------------------------------------------------------------------
# Provenance: extracted verbatim (Part A) from the pre-migration
#   code/07_Analysis/08_enrichment.Rmd
# during migration Phase 2+3. The two retired models are:
#   (A) per-region  adonis2(diet ~ Waveform_Type)          + betadisper
#   (C) nested      adonis2(diet ~ Region + Region:Waveform_Type, by="terms")
# Both are the positivity violation wearing a different variable name (the
# Region:Waveform_Type interaction carries one creek per cell => no residual
# creek-level degrees of freedom). Kept here for reproducibility ONLY; the
# knitted manuscript document (09/08 enrichment) no longer runs them.
#
# The design region is the CANONICAL region2 column (derived from creek GPS in
# _reconcile_metadata.R), NOT the retired inline `north_sites_3b`/`south_sites_3b`
# redefinition that the original chunk used.
#
# Run standalone:  Rscript code/07_Analysis/exploratory/09_within_region_creek_contrast.R
# =============================================================================

suppressWarnings(suppressMessages({
  root <- rprojroot::find_root(".git/index")
  source(file.path(root, "code/07_Analysis/core_setup.R"))
}))
suppressPackageStartupMessages({ library(vegan); library(dplyr); library(tidyr) })

# ---- clean 2x2 subset directly from the shared rarefied object --------------
# subset_pk_core() = the four core creeks (Mengono/Iboundji North, Bambomo/Ipassa
# South), each fixed for one waveform. region2 is canonical. Recompute everything
# on the subset.
prep_2x2 <- function(ps) {
  psc <- subset_pk_core(ps)
  md  <- as(sample_data(psc), "data.frame")
  md$Waveform_Type <- as.character(md$Waveform_Type)
  keep <- !is.na(md$region2) & md$region2 %in% c("North", "South") &
          !is.na(md$Waveform_Type) & md$Waveform_Type %in% c("BP", "TP")
  psc <- prune_samples(rownames(md)[keep], psc)
  psc <- prune_taxa(taxa_sums(psc) > 0, psc)
  sd  <- as(sample_data(psc), "data.frame")
  sd$region2       <- factor(sd$region2, levels = c("North", "South"))
  sd$Waveform_Type <- factor(sd$Waveform_Type, levels = c("BP", "TP"))
  sd$SampleID      <- rownames(sd)
  sample_data(psc) <- sample_data(sd)
  list(ps = psc, meta = sd)
}

asv_mat <- function(ps) { m <- as.matrix(otu_table(ps)); if (taxa_are_rows(ps)) m <- t(m); m }

wr1 <- prep_2x2(ps1)
wr2 <- prep_2x2(ps2)

# =============================================================================
# (A) RETIRED — Per-region PERMANOVA on Waveform_Type (a creek contrast).
#     BC recomputed on each region's subset; betadisper flags dispersion.
# =============================================================================
region_adonis <- function(mat, meta_sub) {
  mat <- mat[meta_sub$SampleID, , drop = FALSE]
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]
  md  <- meta_sub[match(rownames(mat), meta_sub$SampleID), ]
  d   <- vegdist(mat, "bray")
  a   <- adonis2(d ~ Waveform_Type, data = md, permutations = 999, by = "terms")
  bd  <- betadisper(d, md$Waveform_Type)
  pt  <- permutest(bd, permutations = 999)
  data.frame(R2 = a$R2[1], p = a$`Pr(>F)`[1],
             n_BP = sum(md$Waveform_Type == "BP"),
             n_TP = sum(md$Waveform_Type == "TP"),
             betadisper_p = pt$tab$`Pr(>F)`[1])
}

run_analysisA <- function(P) {
  fmat <- family_count_matrix(P$ps); amat <- asv_mat(P$ps)
  rows <- list()
  for (rg in c("North", "South")) {
    md_r <- P$meta[P$meta$region2 == rg, ]
    rows[[paste(rg, "Family")]] <- cbind(Row = paste(rg, "Family"), region_adonis(fmat, md_r))
    rows[[paste(rg, "ASV")]]    <- cbind(Row = paste(rg, "ASV"),    region_adonis(amat, md_r))
  }
  do.call(rbind, rows)
}

# =============================================================================
# (C) RETIRED — Nested adonis2(dist ~ Region + Region:Waveform_Type).
#     The interaction has one creek per cell: aliased with creek.
# =============================================================================
nested_model <- function(P) {
  fmat <- family_count_matrix(P$ps); amat <- asv_mat(P$ps)
  meta <- P$meta
  out <- list()
  for (lvl in c("Family", "ASV")) {
    mat <- if (lvl == "Family") fmat else amat
    mat <- mat[meta$SampleID, , drop = FALSE]; mat <- mat[, colSums(mat) > 0, drop = FALSE]
    d <- vegdist(mat, "bray")
    a <- adonis2(d ~ region2 + region2:Waveform_Type, data = meta,
                 permutations = 999, by = "terms")
    rn <- grep("Waveform", rownames(a), value = TRUE)[1]
    out[[lvl]] <- data.frame(Row = paste0("Region:Waveform nested (", lvl, ")"),
      R2 = a[rn, "R2"], p = a[rn, "Pr(>F)"],
      n_BP = sum(meta$Waveform_Type == "BP"), n_TP = sum(meta$Waveform_Type == "TP"),
      betadisper_p = NA_real_)
  }
  do.call(rbind, out)
}

cat("\n######################################################################\n")
cat("# RETIRED PART A — CREEK CONTRASTS, SHOWN FOR COMPLETENESS ONLY.\n")
cat("# These are NOT within-region replication of a waveform effect.\n")
cat("######################################################################\n")

cat("\n=== (A) PRIMERSET 1 — per-region PERMANOVA (Waveform_Type = a creek contrast) ===\n")
print(run_analysisA(wr1), row.names = FALSE, digits = 4)
cat("\n=== (A) PRIMERSET 2 — per-region PERMANOVA (Waveform_Type = a creek contrast) ===\n")
print(run_analysisA(wr2), row.names = FALSE, digits = 4)

cat("\n=== (C) PRIMERSET 1 — nested Region:Waveform_Type (aliased with creek) ===\n")
print(nested_model(wr1), row.names = FALSE, digits = 4)
cat("\n=== (C) PRIMERSET 2 — nested Region:Waveform_Type (aliased with creek) ===\n")
print(nested_model(wr2), row.names = FALSE, digits = 4)

cat("\nRETIRED analyses complete (no manuscript claim).\n")
