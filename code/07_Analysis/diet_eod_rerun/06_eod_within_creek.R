#!/usr/bin/env Rscript
# =============================================================================
# Stage 6 -- DIRECT TEST 1: does EOD variation predict diet WITHIN a creek?
# The most important analysis in the plan; the only test free of the site confound.
#
#  - Continuous EOD descriptors: PCA of the per-fish landmark measurements.
#  - FIRST report between- vs within-creek variance of each EOD axis (guard
#    against laundering geography through the EOD term).
#  - dbrda(diet ~ EOD_axes + Condition(creek + body_size + sex)), permutations
#    RESTRICTED WITHIN CREEK (how(blocks = creek)). Both tracks, both primer sets.
#  - Test dispersion as well as location.
#  - Per-creek distance-decay: pairwise EOD distance vs pairwise diet distance.
#
# Scope (6.3): this tests continuous WITHIN-morph EOD variation, adjacent to (not
# identical with) the discrete BP/TP polymorphism. A positive result must
# replicate across BOTH primer sets and BOTH tracks before it is believed.
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(phyloseq); library(vegan); library(dplyr)})

STAGE <- "06_eod_within_creek"
open_log(STAGE)
set.seed(RERUN_SEED)
N_EOD_PC <- 4L
rr_log(sprintf("seed=%d ; depth=%d ; EOD PCs used = %d",
               RERUN_SEED, ANALYSIS_DEPTH, N_EOD_PC))

meta <- load_canonical_meta()

## ---- EOD PCA ----
eod_path <- file.path(RERUN_ROOT, "output_data", "EOD_Plots", "measurement_data.csv")
eod <- read.csv(eod_path, stringsAsFactors = FALSE)
rr_log(sprintf("EOD landmark rows: %d ; cols: %d", nrow(eod), ncol(eod)))
# feature matrix: drop index/alignment columns (i*) and the id column
feat_cols <- setdiff(colnames(eod), "sample_name")
feat_cols <- feat_cols[!grepl("^i", feat_cols)]        # drop timing-index columns
X <- eod[, feat_cols, drop = FALSE]
X <- X[, apply(X, 2, function(z) stats::var(z, na.rm = TRUE) > 0), drop = FALSE]
rownames(X) <- eod$sample_name
# restrict the EOD morphospace to P. kingsleyae individuals (spec Stage 6.2)
pk_ids <- meta$sampleid[meta$is_pk]
X <- X[rownames(X) %in% pk_ids, , drop = FALSE]
X <- X[stats::complete.cases(X), , drop = FALSE]
rr_log(sprintf("EOD landmark matrix restricted to P. kingsleyae: %d fish", nrow(X)))
pca <- prcomp(X, center = TRUE, scale. = TRUE)
ve <- summary(pca)$importance[2, ]
rr_log(sprintf("EOD PCA variance explained (first %d): %s ; cum=%.3f",
               N_EOD_PC, paste(round(ve[1:N_EOD_PC], 3), collapse = ", "),
               sum(ve[1:N_EOD_PC])))
scores <- as.data.frame(pca$x[, 1:N_EOD_PC, drop = FALSE])
scores$sampleid <- rownames(scores)

# merge with canonical metadata; restrict to P. kingsleyae
edf <- scores %>% inner_join(meta, by = "sampleid") %>% filter(is_pk)
rr_log(sprintf("P. kingsleyae fish with EOD PCs: %d", nrow(edf)))

## ---- between- vs within-creek variance of each EOD axis (6.2 guard) ----
rr_log("\n=== EOD axis variance: between- vs within-creek (PK core) ===")
core_edf <- edf %>% filter(pk_core)
var_rows <- lapply(paste0("PC", 1:N_EOD_PC), function(pc) {
  fit <- stats::lm(core_edf[[pc]] ~ core_edf$creek)
  r2 <- summary(fit)$r.squared
  data.frame(EOD_axis = pc, between_creek_R2 = round(r2, 3),
             within_creek_R2 = round(1 - r2, 3))
})
var_tab <- do.call(rbind, var_rows)
rr_print(var_tab)
write_table(var_tab, STAGE, "eod_axis_variance.csv")
tag_finding(STAGE, "6.2-eod-geography", "verified-by-execution",
            sprintf("EOD PC1 between-creek R2 = %.2f. If high, leading EOD axes largely encode site -- the within-creek dbRDA (restricted perms) is the honest test.",
                    var_tab$between_creek_R2[1]))

## ---- dbRDA: diet ~ EOD | creek+size+sex, permutations restricted within creek --
dbrda_rows <- list(); decay_rows <- list()
obj <- rr_objects(ANALYSIS_DEPTH, meta)
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  psr <- obj$rare[[paste0("ps", ps_n)]]
  for (grain in c("asv", "family")) {
    psm <- subset_pk_core(psr)
    psm <- if (grain == "asv") track_A_filter(psm) else family_glom(psm)
    sd <- meta_df(psm)
    # fish with both diet and EOD PCs
    common <- intersect(rownames(sd), core_edf$sampleid)
    if (length(common) < 15) { rr_log(sprintf("%s %s: too few (%d) with EOD+diet",
                                               ps_name, grain, length(common))); next }
    psm <- prune_samples(common, psm); psm <- prune_taxa(taxa_sums(psm) > 0, psm)
    sd <- meta_df(psm)
    df <- data.frame(sd, core_edf[match(rownames(sd), core_edf$sampleid),
                                  paste0("PC", 1:N_EOD_PC)])
    # complete cases on the conditioning covariates + EOD axes (dbrda needs them)
    cc <- stats::complete.cases(df[, c("body_size", "Sex",
                                       paste0("PC", 1:N_EOD_PC))])
    keep_ids <- rownames(df)[cc]
    psm <- prune_samples(keep_ids, psm); psm <- prune_taxa(taxa_sums(psm) > 0, psm)
    df <- df[cc, , drop = FALSE]
    if (nsamples(psm) < 15) { rr_log(sprintf("%s %s: too few after complete-case",
                                             ps_name, grain)); next }
    df$creek <- factor(df$creek)
    dmat <- diet_dist(psm, "bray")

    form <- stats::as.formula(sprintf(
      "dmat ~ %s + Condition(creek + body_size + Sex)",
      paste0("PC", 1:N_EOD_PC, collapse = " + ")))
    mod <- tryCatch(dbrda(form, data = df),
                    error = function(e) { rr_log(sprintf("  dbrda failed: %s",
                                                         e$message)); NULL })
    if (is.null(mod)) next
    ctrl <- how(blocks = df$creek, nperm = 999)
    av <- anova(mod, permutations = ctrl)
    r2 <- RsquareAdj(mod)$r.squared
    dbrda_rows[[paste(ps_name, grain)]] <- data.frame(
      primerset = ps_name, track = grain, n = nsamples(psm),
      constrained_R2 = round(r2, 4),
      F = round(av$F[1], 3), p_restricted = av$`Pr(>F)`[1])
    rr_log(sprintf("%s | %s | dbRDA(diet~EOD|creek+size+sex) n=%d: R2=%.4f F=%.2f p(restricted)=%.3f",
                   ps_name, grain, nsamples(psm), r2, av$F[1], av$`Pr(>F)`[1]))

    # dispersion channel: does EOD structure diet spread? (regress distance-to-
    # centroid on PC1 within creek)
    bd <- betadisper(dmat, df$creek)
    disp_fit <- summary(stats::lm(bd$distances ~ df$PC1 + df$creek))
    # per-creek distance-decay: EOD distance vs diet distance (Mantel within creek)
    for (ck in unique(as.character(df$creek))) {
      idx <- which(df$creek == ck)
      if (length(idx) < 8) next
      eucl <- dist(df[idx, paste0("PC", 1:N_EOD_PC)])
      dd <- as.dist(as.matrix(dmat)[idx, idx])
      mt <- suppressWarnings(vegan::mantel(eucl, dd, permutations = 999))
      decay_rows[[paste(ps_name, grain, ck)]] <- data.frame(
        primerset = ps_name, track = grain, creek = ck, n = length(idx),
        mantel_r = round(mt$statistic, 3), mantel_p = mt$signif)
    }
  }
}
if (length(dbrda_rows)) {
  dbt <- do.call(rbind, dbrda_rows)
  write_table(dbt, STAGE, "eod_dbrda.csv")
  both_ps_sig <- all(dbt$p_restricted[dbt$track == "family"] < 0.05) &&
    length(unique(dbt$primerset[dbt$track == "family"])) == 2
  tag_finding(STAGE, "6-direct-test-1", "verified-by-execution",
              sprintf(paste("DIRECT TEST 1 (within-creek EOD->diet, restricted perms):",
                            "family-grain significant in both primer sets = %s. A",
                            "positive claim requires BOTH primer sets AND both tracks."),
                      both_ps_sig))
}
if (length(decay_rows))
  write_table(do.call(rbind, decay_rows), STAGE, "eod_distance_decay.csv")

## ---- EOD PCA figure ----
fig <- file.path(stage_dir(STAGE), "figures", "eod_pca.pdf")
pdf(fig, width = 7, height = 6)
cols <- ifelse(core_edf$Waveform_Type == "BP", "#1b9e77", "#d95f02")
plot(core_edf$PC1, core_edf$PC2, col = cols, pch = 19,
     xlab = sprintf("PC1 (%.1f%%)", 100 * ve[1]),
     ylab = sprintf("PC2 (%.1f%%)", 100 * ve[2]),
     main = "EOD waveform PCA (P. kingsleyae core creeks)")
legend("topright", legend = c("BP", "TP"), col = c("#1b9e77", "#d95f02"), pch = 19)
dev.off()
rr_log(sprintf("[written] %s", fig))

write_session_info(STAGE)
close_log()
cat("\nStage 6 complete.\n")
