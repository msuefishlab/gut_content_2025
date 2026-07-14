#!/usr/bin/env Rscript
# =============================================================================
# Stage 5 -- The noise floor: how similar are fish, really? (plan Stage 5)
# THE HINGE OF THE RULE-OUT.
#
#  5.2 From the PRE-RAREFACTION, host-filtered per-fish table, draw two
#      independent read subsamples from the SAME fish at the analysis depth and
#      compute their dissimilarity. This is the dissimilarity of a fish with
#      ITSELF -- pure sequencing stochasticity, zero biology. The floor below
#      which no dissimilarity is interpretable as biology.
#  5.3 Recompute abundance-filtered within-creek between-individual dissimilarity.
#  5.4 If filtering pulls within-creek dissimilarity well clear of the floor,
#      Stage 6's null is powered; if it stays at the floor, "consistent with
#      zero, not decisive." (Noise is waveform-random: it threatens the framing,
#      not the effect.)
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(phyloseq); library(vegan); library(dplyr)})

STAGE <- "05_noise_floor"
open_log(STAGE)
set.seed(RERUN_SEED)
depth <- ANALYSIS_DEPTH
rr_log(sprintf("seed=%d ; depth=%d ; self-comparison requires >= 2*depth reads",
               RERUN_SEED, depth))

meta <- load_canonical_meta()

## ---- 5.2 self-comparison floor ----
floor_rows <- list()
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  ps <- build_ps_raw(ps_n, meta)
  cts <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) cts <- t(cts)
  fam <- clean_family_name(as.character(tax_table(ps)[, "Family"]))  # per ASV
  tot <- colSums(cts)
  elig <- which(tot >= 2 * depth)
  rr_log(sprintf("%s: %d / %d fish eligible for self-comparison (>= %d reads)",
                 ps_name, length(elig), ncol(cts), 2 * depth))
  per_fish <- lapply(elig, function(j) {
    cvec <- cts[, j]
    s1 <- as.numeric(rrarefy(cvec, depth))
    s2 <- as.numeric(rrarefy(cvec, depth))
    bc_asv <- as.numeric(vegdist(rbind(s1, s2), "bray"))
    jc_asv <- as.numeric(vegdist(rbind(s1 > 0, s2 > 0), "jaccard", binary = TRUE))
    okf <- !is.na(fam)
    f1 <- tapply(s1[okf], fam[okf], sum); f2 <- tapply(s2[okf], fam[okf], sum)
    allf <- union(names(f1), names(f2))
    f1v <- ifelse(is.na(f1[allf]), 0, f1[allf]); f2v <- ifelse(is.na(f2[allf]), 0, f2[allf])
    bc_fam <- as.numeric(vegdist(rbind(f1v, f2v), "bray"))
    jc_fam <- as.numeric(vegdist(rbind(f1v > 0, f2v > 0), "jaccard", binary = TRUE))
    c(bc_asv = bc_asv, jc_asv = jc_asv, bc_fam = bc_fam, jc_fam = jc_fam)
  })
  M <- do.call(rbind, per_fish)
  qtab <- data.frame(
    primerset = ps_name,
    metric = c("Bray-Curtis", "Jaccard", "Bray-Curtis", "Jaccard"),
    rank = c("ASV", "ASV", "Family", "Family"),
    median = round(apply(M[, c("bc_asv", "jc_asv", "bc_fam", "jc_fam")], 2, median), 4),
    q25 = round(apply(M[, c("bc_asv", "jc_asv", "bc_fam", "jc_fam")], 2, quantile, .25), 4),
    q75 = round(apply(M[, c("bc_asv", "jc_asv", "bc_fam", "jc_fam")], 2, quantile, .75), 4),
    n_fish = nrow(M))
  rownames(qtab) <- NULL
  floor_rows[[ps_name]] <- qtab
  rr_log(sprintf("%s self-comparison floor (median): BC_ASV=%.3f JC_ASV=%.3f BC_fam=%.3f JC_fam=%.3f",
                 ps_name, qtab$median[1], qtab$median[2], qtab$median[3], qtab$median[4]))
}
floor_tab <- do.call(rbind, floor_rows)
write_table(floor_tab, STAGE, "self_comparison_floor.csv")

## ---- 5.3 within-creek between-individual dissimilarity (abundance-filtered) ----
obj <- rr_objects(depth, meta)
real_rows <- list()
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  psr <- obj$rare[[paste0("ps", ps_n)]]
  for (grain in c("asv", "family")) {
    psm <- subset_pk_core(psr)
    psm <- if (grain == "asv") track_A_filter(psm) else family_glom(psm)
    sd <- meta_df(psm)
    for (metric in c("bray", "jaccard")) {
      D <- as.matrix(diet_dist(psm, metric))
      # mean within-creek between-fish dissimilarity
      wc <- sapply(unique(sd$creek), function(ck) {
        idx <- which(sd$creek == ck)
        if (length(idx) < 2) return(NA)
        mean(D[idx, idx][upper.tri(D[idx, idx])])
      })
      real_rows[[paste(ps_name, grain, metric)]] <- data.frame(
        primerset = ps_name, rank = ifelse(grain == "asv", "ASV", "Family"),
        metric = ifelse(metric == "bray", "Bray-Curtis", "Jaccard"),
        within_creek_median = round(median(wc, na.rm = TRUE), 4))
    }
  }
}
real_tab <- do.call(rbind, real_rows)
write_table(real_tab, STAGE, "within_creek_dissimilarity.csv")

## ---- 5.4 floor vs real: is Stage 6's null powered? ----
rr_log("\n=== 5.4 Floor vs within-creek dissimilarity ===")
cmp <- merge(
  floor_tab[, c("primerset", "metric", "rank", "median")],
  real_tab, by = c("primerset", "rank", "metric"))
cmp$headroom <- round(cmp$within_creek_median - cmp$median, 4)
cmp$ratio <- round(cmp$within_creek_median / cmp$median, 2)
rr_print(cmp[order(cmp$primerset, cmp$rank, cmp$metric),
             c("primerset", "rank", "metric", "median", "within_creek_median",
               "headroom", "ratio")])
write_table(cmp, STAGE, "floor_vs_real.csv")
powered <- all(cmp$within_creek_median > cmp$median + 0.05, na.rm = TRUE)
tag_finding(STAGE, "5.4-null-power", "verified-by-execution",
            sprintf(paste("Within-creek between-fish dissimilarity exceeds the",
                          "self-comparison floor in all cells: %s. If TRUE,",
                          "Stage 6's null is well-powered; if the gap is small,",
                          "the null is 'consistent with zero, not decisive'."),
                    powered))
tag_finding(STAGE, "5.2-floor", "verified-by-execution",
            "Self-comparison (same-fish) dissimilarity floor measured; see self_comparison_floor.csv. Sequencing noise is waveform-random: threatens the framing, not the effect.")

write_session_info(STAGE)
close_log()
cat("\nStage 5 complete.\n")
