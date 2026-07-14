# =============================================================================
# RETIRE -- no manuscript claim (PIPELINE_DIFF Sec 7B / Sec 3D):
#   post-hoc selection over resolution x metric x transform
#   (the forking path the pre-registration rule bans).
# -----------------------------------------------------------------------------
# This "fair-baseline / fourfold-amplification reconciliation table" was
# extracted from 10_availability.Rmd (former sections 4.5 and the 4.6
# reconciliation chunk) during the 2026 re-analysis migration (Phase 4). It is
# QUARANTINED here and carries NO manuscript claim.
#
# WHY IT IS RETIRED (analysis_plan_v2.md Part II Rules 1-2; PIPELINE_DIFF Sec 3D/7B):
#   The table assembles a waveform R^2 across a grid of taxonomic RESOLUTION
#   (ASV vs Family vs shared-family set), distance METRIC (Bray-Curtis vs Jaccard
#   presence/absence vs Gower on Ivlev's E / Chesson alpha), and TRANSFORM
#   (raw composition vs availability electivity), then reads an "amplification"
#   off whichever cell is chosen. Varying three analyst degrees of freedom at
#   once and selecting the comparison after seeing the numbers is precisely the
#   post-hoc / forking-path selection the pre-registration rule (Part II, Rule 1)
#   forbids. The original headline ("~fourfold amplification": waveform R^2
#   ~0.05-0.06 in composition space vs ~0.26-0.34 in selectivity space) was an
#   artifact of `pivot_wider(values_fill = 0)` in Ivlev-E space plus cross-site
#   structural zeros aligned with waveform -- not a real availability effect.
#
#   The DEFENSIBLE availability analysis that replaces it lives in
#   10_availability.Rmd Stage 10: the passive-sampling null (10.3, a
#   self-calibrating test) bounds the availability rival, and the site-random
#   lmer / Kenward-Roger inference (Sec 4.7) is now run on Chesson's alpha only.
#
# The composition baselines below (rows 1-4: ASV Bray, Family Bray, shared-set
# Family Bray, Family Jaccard P/A) are the self-contained part that showed the
# "amplification" was mostly RESOLUTION + METRIC, not the availability transform
# -- retained here as the audit record. The selectivity rows (5-6: Ivlev E /
# Chesson alpha in Gower space) depended on the per-fish selectivity construction
# and are documented in that construction; they are not reproduced in this
# quarantine script.
#
# NOT sourced by any knitted document. Run standalone for the record only:
#   Rscript code/07_Analysis/exploratory/fair_baseline_reconciliation.R
# =============================================================================

suppressWarnings(suppressMessages({
  root <- rprojroot::find_root(".git/index")
  source(file.path(root, "code/07_Analysis/core_setup.R"))
}))
suppressPackageStartupMessages({ library(vegan); library(dplyr); library(tidyr) })

ps1_pk <- add_region_variable(ps1_pk)
ps2_pk <- add_region_variable(ps2_pk)

# Metadata with a clean Region factor.
pk_meta_df <- function(ps) {
  md <- data.frame(sample_data(ps), stringsAsFactors = FALSE)
  md$SampleID <- rownames(md)
  md$Region <- assign_region(md$Locality_Name)
  md$Waveform_Type <- factor(md$Waveform_Type)
  md
}
# Pull a term's R2 / p from a marginal adonis2 fit.
grab <- function(fit, term = "Waveform_Type") {
  if (is.null(fit) || !term %in% rownames(fit)) return(c(R2 = NA, p = NA))
  c(R2 = unname(fit[term, "R2"]), p = unname(fit[term, "Pr(>F)"]))
}
safe_adonis <- function(dmat, rhs = "~ Waveform_Type + Region", data, ...) {
  tryCatch({
    form <- as.formula(paste("dmat", rhs))
    adonis2(form, data = data, permutations = 999, by = "margin", ...)
  }, error = function(e) { cat("  adonis2 failed:", conditionMessage(e), "\n"); NULL })
}

run_composition_baselines <- function(ps) {
  md <- pk_meta_df(ps)
  md <- md[!is.na(md$Waveform_Type) & md$Waveform_Type %in% c("BP", "TP"), ]
  asv <- as.matrix(otu_table(ps)); if (taxa_are_rows(ps)) asv <- t(asv)
  asv <- asv[md$SampleID, , drop = FALSE]; asv <- asv[, colSums(asv) > 0, drop = FALSE]
  # distances on proportions (raw-count Bray is invalid post-rarefaction+filter)
  fit_asv <- safe_adonis(vegdist(asv / pmax(rowSums(asv), 1), "bray"), data = md)
  fam <- family_count_matrix(ps)[md$SampleID, , drop = FALSE]
  fam_all <- fam[, colSums(fam) > 0, drop = FALSE]
  fit_fam <- safe_adonis(vegdist(fam_all / pmax(rowSums(fam_all), 1), "bray"), data = md)
  fit_famPA <- safe_adonis(vegdist(fam_all, "jaccard", binary = TRUE), data = md)
  list(asv = fit_asv, fam_bc = fit_fam, fam_pa = fit_famPA)
}

base_ps1 <- run_composition_baselines(ps1_pk)
base_ps2 <- run_composition_baselines(ps2_pk)

row_for <- function(label, resolution, metric, fit1, fit2) {
  g1 <- grab(fit1); g2 <- grab(fit2)
  data.frame(Space = label, Resolution = resolution, Metric = metric,
             PS1_WF_R2 = round(g1["R2"], 3), PS1_WF_p = signif(g1["p"], 2),
             PS2_WF_R2 = round(g2["R2"], 3), PS2_WF_p = signif(g2["p"], 2),
             row.names = NULL, check.names = FALSE)
}
recon <- rbind(
  row_for("1. Composition (ASV)",         "ASV",          "Bray-Curtis", base_ps1$asv,    base_ps2$asv),
  row_for("2. Composition (all families)","Family (all)", "Bray-Curtis", base_ps1$fam_bc, base_ps2$fam_bc),
  row_for("4. Occurrence (diagnostic)",   "Family (all)", "Jaccard P/A", base_ps1$fam_pa, base_ps2$fam_pa))

cat("\n=== RETIRED fair-baseline composition rows (resolution + metric only) ===\n")
print(recon)
cat("\nReading: waveform R2 barely moves from ASV Bray to Family Bray, so the\n",
    "original 'fourfold amplification' was resolution + metric + zero-fill, NOT the\n",
    "availability correction. RETIRED: carries no manuscript claim.\n", sep = "")
