# =============================================================================
# _availability_null.R -- passive-sampling null (analysis_plan_v2 Stage 10.3)
# with the §5B fixes applied to the LIFTED manuscript pipeline (the frozen rerun
# stays as-is; these corrections land here):
#   FIX 1: TWO-SIDED test. The rerun reports only p_upper = mean(sim >= obs), an
#          upper-tail test. A LOW observed R^2 (fish eat MORE alike than passive
#          creek-menu sampling predicts) is a low-side departure = convergent /
#          conserved selection -- a result the one-sided test misreads as p~=1
#          "inside the null." We report p_lower, p_upper, p_two (add-one
#          corrected) and an explicit 3-way direction verdict.
#   FIX 2: Chironomidae-excluded rerun. Chironomidae dominates every creek menu;
#          run_passive_null(..., drop_taxa="Chironomidae") tests whether any
#          low-side departure survives removing the shared dominant prey.
#
# Menu source: input_data/menu_data/dnet_normalized.csv is AUTHORITATIVE
# (EB-confirmed; user decision 2026-07-13). Requires the object layer
# (core_setup.R) for subset_pk_core / clean_family_name / MODEL_VARS / etc.
# =============================================================================

suppressPackageStartupMessages({library(phyloseq); library(vegan); library(dplyr); library(tidyr)})

#' Load + clean the authoritative D-net menu to creek x NormTaxon proportions.
load_menu <- function(root. = root) {
  dn <- read.csv(file.path(root., "input_data", "menu_data", "dnet_normalized.csv"),
                 stringsAsFactors = FALSE)
  site_to_creek <- c(Apassa = "Ipassa Creek", Ipassa = "Ipassa Creek",
                     Bale = "Bale Creek", Bambomo = "Bambomo Creek",
                     Iboundji = "Iboundji Creek", Mengono = "Mengono Creek")
  dn %>% filter(!Excluded, !SharedLocality, NormTaxon != "Unidentified") %>%
    mutate(creek = site_to_creek[Site]) %>% filter(!is.na(creek))
}
menu_creek_prop <- function(dn) {
  mw <- dn %>% group_by(creek, NormTaxon) %>% summarize(Count = sum(Count), .groups = "drop") %>%
    pivot_wider(names_from = NormTaxon, values_from = Count, values_fill = 0) %>% as.data.frame()
  rownames(mw) <- mw$creek; mw$creek <- NULL
  sweep(mw, 1, rowSums(mw), "/")
}

#' Marginal (Type III) waveform R^2, permutation-free, via partial dbRDA.
waveform_marginal_R2 <- function(dist, sd) {
  m <- vegan::dbrda(dist ~ Waveform_Type + Condition(region2 + Sex + body_size + Parasite), data = sd)
  as.numeric(m$CCA$tot.chi / m$tot.chi)
}

#' Map diet ASV taxonomy to the menu NormTaxon vocabulary (family, else order).
diet_to_norm <- function(psr, menu_taxa) {
  tt <- as.data.frame(unclass(tax_table(psr)))
  fam <- clean_family_name(as.character(tt$Family)); ord <- clean_family_name(as.character(tt$Order))
  nt <- ifelse(fam %in% menu_taxa, fam, ifelse(ord %in% menu_taxa, ord, NA))
  names(nt) <- taxa_names(psr); nt
}
#' PK-core fish x NormTaxon diet count matrix (ASVs collapsed to NormTaxon).
diet_norm_matrix <- function(psr, menu_taxa) {
  psm <- subset_pk_core(psr); nt <- diet_to_norm(psm, menu_taxa)
  cts <- as(otu_table(psm), "matrix"); if (!taxa_are_rows(psm)) cts <- t(cts)
  keep <- !is.na(nt)
  t(rowsum(cts[keep, , drop = FALSE], group = nt[keep]))
}

#' Passive-sampling null for one primer set, TWO-SIDED, with optional taxon drop.
#' Returns a one-row data.frame + the simulated null vector.
run_passive_null <- function(psr, dn, menu_prop, meta, ps_name,
                             drop_taxa = NULL, NSIM = 199L, seed = RERUN_SEED) {
  set.seed(seed)
  menu_taxa <- setdiff(unique(dn$NormTaxon), drop_taxa)
  Dm <- diet_norm_matrix(psr, menu_taxa)
  if (!is.null(drop_taxa)) Dm <- Dm[, setdiff(colnames(Dm), drop_taxa), drop = FALSE]
  sd <- meta[match(rownames(Dm), meta$sampleid), ]
  cc <- stats::complete.cases(sd[, MODEL_VARS]); Dm <- Dm[cc, , drop = FALSE]; sd <- sd[cc, ]
  sd$Parasite <- factor(sd$Parasite)
  mp0 <- menu_prop[, setdiff(colnames(menu_prop), drop_taxa), drop = FALSE]
  shared_taxa <- intersect(colnames(Dm), colnames(mp0))
  if (length(shared_taxa) < 3 || nrow(Dm) < 12)
    return(list(row = data.frame(primerset = ps_name, drop = ifelse(is.null(drop_taxa), "none", drop_taxa),
                                 n_menu_taxa = length(shared_taxa), note = "skipped: too few shared taxa / fish"),
                sim = numeric(0)))
  Dms <- Dm[, shared_taxa, drop = FALSE]
  # Drop fish whose entire diet falls OUTSIDE the shared menu vocabulary (all-zero
  # rows): they are not placeable against availability and produce undefined
  # Bray distances. Report how many are dropped (they inherit no signal).
  keep_fish <- rowSums(Dms) > 0
  n_dropped <- sum(!keep_fish)
  Dms <- Dms[keep_fish, , drop = FALSE]; sd <- sd[keep_fish, , drop = FALSE]
  if (nrow(Dms) < 12)
    return(list(row = data.frame(primerset = ps_name, drop = ifelse(is.null(drop_taxa), "none", drop_taxa),
                                 n_menu_taxa = length(shared_taxa), note = "skipped: <12 fish with menu-mappable diet"),
                sim = numeric(0)))
  depth_i <- pmax(rowSums(Dms), 1)
  obs_R2 <- waveform_marginal_R2(vegdist(Dms / depth_i, "bray"), sd)
  dn_use <- dn %>% filter(!NormTaxon %in% drop_taxa)
  sim_R2 <- rep(NA_real_, NSIM)
  for (s in seq_len(NSIM)) {
    dn_b <- dn_use %>% group_by(creek) %>% slice_sample(prop = 1, replace = TRUE) %>% ungroup() %>%
      group_by(creek, NormTaxon) %>% summarize(Count = sum(Count), .groups = "drop")
    mp <- dn_b %>% pivot_wider(names_from = NormTaxon, values_from = Count, values_fill = 0) %>% as.data.frame()
    rownames(mp) <- mp$creek; mp$creek <- NULL
    mp_full <- matrix(0, nrow(mp), length(shared_taxa), dimnames = list(rownames(mp), shared_taxa))
    common <- intersect(shared_taxa, colnames(mp)); mp_full[, common] <- as.matrix(mp[, common, drop = FALSE])
    mp <- sweep(mp_full, 1, pmax(rowSums(mp_full), 1), "/")
    simM <- matrix(0, nrow(Dms), length(shared_taxa), dimnames = list(rownames(Dms), shared_taxa))
    for (i in seq_len(nrow(Dms))) {
      ck <- sd$creek[i]
      pr <- if (ck %in% rownames(mp)) as.numeric(mp[ck, ]) else rep(1, length(shared_taxa))
      if (sum(pr) == 0) pr <- rep(1, length(shared_taxa)); pr <- pr / sum(pr)
      simM[i, ] <- rmultinom(1, size = depth_i[i], prob = pr)
    }
    sim_R2[s] <- tryCatch(waveform_marginal_R2(vegdist(simM / pmax(rowSums(simM), 1), "bray"), sd),
                          error = function(e) NA_real_)
  }
  valid <- sim_R2[!is.na(sim_R2)]; B <- length(valid)
  lo <- unname(quantile(valid, .025)); hi <- unname(quantile(valid, .975))
  p_upper <- (1 + sum(valid >= obs_R2)) / (B + 1)   # add-one corrected, two-sided
  p_lower <- (1 + sum(valid <= obs_R2)) / (B + 1)
  p_two   <- min(1, 2 * min(p_upper, p_lower))
  direction <- if (obs_R2 < lo) "BELOW-null (convergent/conserved selection)"
               else if (obs_R2 > hi) "ABOVE-null (availability falsified & bounded)"
               else "INSIDE-null (availability plausibly explains the difference)"
  list(row = data.frame(primerset = ps_name, drop = ifelse(is.null(drop_taxa), "none", drop_taxa),
                        n_menu_taxa = length(shared_taxa), n_fish = nrow(Dms),
                        observed_R2 = round(obs_R2, 4), null_median = round(median(valid), 4),
                        null_lo = round(lo, 4), null_hi = round(hi, 4),
                        p_lower = round(p_lower, 4), p_upper = round(p_upper, 4),
                        p_two = round(p_two, 4), direction = direction),
       sim = valid)
}
