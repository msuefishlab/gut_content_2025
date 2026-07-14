#!/usr/bin/env Rscript
# =============================================================================
# Stage 10 -- Rival elimination 3: prey availability (analysis_plan_v2.md 10)
#
# The environmental (D-net) data BOUND the availability rival; they cannot
# identify preference (BP/TP fish are in different creeks by construction).
#
#  10.1 GATE: within-creek haul-to-haul menu error vs between-creek menu distance.
#       If not clearly smaller -> halt 10.3/10.4 and report the gate failure.
#  10.2 Menu structure: within-region vs between-region dissimilarity (descriptive).
#  10.3 Passive-sampling null: simulate each fish drawing prey from its creek's
#       menu with NO preference; induced waveform R^2 vs observed. Self-calibrating.
#  10.4 Cross-site electivity (Chesson's alpha primary; Ivlev shown for artifact):
#       does a foraging bias travel with the waveform across its two creeks?
#       Exact-p floor ~1/3 reported as the ceiling.
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
source(file.path(.here, "_setup.R"))
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(phyloseq); library(vegan); library(dplyr)})

STAGE <- "10_availability"
open_log(STAGE)
set.seed(RERUN_SEED)
NSIM <- 199L
# The 10.1 menu-precision gate rests on a SINGLE within-creek haul pair (Ipassa
# is the only creek with two haul codes). A single comparison cannot reliably
# characterize haul-to-haul error, so a failed gate is itself uninformative.
# Per explicit project decision, the gate is ADVISORY: it is still computed and
# reported (with the n=1 caveat), but 10.3/10.4 proceed regardless. Set TRUE to
# restore the spec's hard-halt behavior.
GATE_10_1_HARD_HALT <- FALSE
rr_log(sprintf("seed=%d ; depth=%d ; nsim=%d ; 10.1 gate hard-halt=%s",
               RERUN_SEED, ANALYSIS_DEPTH, NSIM, GATE_10_1_HARD_HALT))

meta <- load_canonical_meta()

## ---- load + normalize D-net menu ----
dn <- read.csv(file.path(RERUN_ROOT, "input_data", "menu_data",
                         "dnet_normalized.csv"), stringsAsFactors = FALSE)
site_to_creek <- c(Apassa = "Ipassa Creek", Ipassa = "Ipassa Creek",
                   Bale = "Bale Creek", Bambomo = "Bambomo Creek",
                   Iboundji = "Iboundji Creek", Mengono = "Mengono Creek")
dn <- dn %>%
  filter(!Excluded, !SharedLocality, NormTaxon != "Unidentified") %>%
  mutate(creek = site_to_creek[Site]) %>%
  filter(!is.na(creek))
rr_log(sprintf("menu records after cleaning: %d ; creeks: %s", nrow(dn),
               paste(sort(unique(dn$creek)), collapse = ", ")))
rr_log(sprintf("resolution normalized to NormTaxon grain (family/order/class harmonized upstream); %d distinct menu taxa",
               length(unique(dn$NormTaxon))))

# marginal (Type III) waveform R^2, permutation-free, via partial dbRDA
waveform_marginal_R2 <- function(dist, sd) {
  m <- vegan::dbrda(dist ~ Waveform_Type +
                    Condition(region2 + Sex + body_size + Parasite), data = sd)
  as.numeric(m$CCA$tot.chi / m$tot.chi)
}

# creek menu (proportions over NormTaxon)
menu_creek <- dn %>% group_by(creek, NormTaxon) %>%
  summarize(Count = sum(Count), .groups = "drop")
menu_wide <- menu_creek %>% tidyr::pivot_wider(names_from = NormTaxon,
  values_from = Count, values_fill = 0) %>% as.data.frame()
rownames(menu_wide) <- menu_wide$creek; menu_wide$creek <- NULL
menu_prop <- sweep(menu_wide, 1, rowSums(menu_wide), "/")

## ---- 10.1 GATE ----
rr_log("\n=== 10.1 GATE: within-creek haul error vs between-creek menu distance ===")
# Only Ipassa has two haul codes (2019-018, 2019-021) => the one within-creek pair.
haul <- dn %>% filter(creek == "Ipassa Creek") %>%
  group_by(LocalityCode, NormTaxon) %>% summarize(Count = sum(Count), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = NormTaxon, values_from = Count, values_fill = 0) %>%
  as.data.frame()
within_bc <- NA
if (nrow(haul) >= 2) {
  hp <- as.matrix(haul[, -1]); hp <- hp / rowSums(hp)
  within_bc <- as.numeric(vegdist(hp, "bray"))
  rr_log(sprintf("within-creek (Ipassa %s) haul-to-haul BC = %.3f",
                 paste(haul$LocalityCode, collapse = " vs "), within_bc))
}
between_bc <- as.matrix(vegdist(menu_prop, "bray"))
btw_vals <- between_bc[upper.tri(between_bc)]
rr_log(sprintf("between-creek menu BC: median=%.3f range=[%.3f, %.3f]",
               median(btw_vals), min(btw_vals), max(btw_vals)))
gate_pass <- !is.na(within_bc) && within_bc < min(btw_vals)
rr_log(sprintf("GATE 10.1: within (%.3f) clearly < between-min (%.3f)? %s",
               within_bc, min(btw_vals), gate_pass))
write_table(data.frame(within_creek_haul_BC = round(within_bc, 4),
                       between_creek_BC_min = round(min(btw_vals), 4),
                       between_creek_BC_median = round(median(btw_vals), 4),
                       gate_pass = gate_pass), STAGE, "gate_10_1.csv")
tag_finding(STAGE, "10.1-gate", "verified-by-execution",
            sprintf(paste("Menu-precision GATE: within-creek haul error BC=%.3f vs",
                          "between-creek menu BC min=%.3f (n=1 within-creek pair,",
                          "Ipassa only). Gate pass=%s."),
                    within_bc, min(btw_vals), gate_pass))

## ---- 10.2 menu structure: within- vs between-region ----
rr_log("\n=== 10.2 Menu structure: within- vs between-region (descriptive, n=1) ===")
cr_reg <- setNames(CREEK_DESIGN$region2, CREEK_DESIGN$creek)
reg_rows <- list()
for (met in c("bray", "jaccard")) {
  Dm <- as.matrix(vegdist(if (met == "bray") menu_prop else (menu_prop > 0) * 1,
                          method = met, binary = (met == "jaccard")))
  creeks <- rownames(Dm); rg <- cr_reg[creeks]
  wN <- if (sum(rg == "North") == 2) Dm[which(rg == "North")[1], which(rg == "North")[2]] else NA
  wS <- if (sum(rg == "South") == 2) Dm[which(rg == "South")[1], which(rg == "South")[2]] else NA
  btw <- mean(Dm[which(rg == "North"), which(rg == "South")], na.rm = TRUE)
  reg_rows[[met]] <- data.frame(metric = met, within_North = round(wN, 3),
                                within_South = round(wS, 3),
                                between_NS_mean = round(btw, 3))
}
reg_tab <- do.call(rbind, reg_rows)
rr_print(reg_tab); write_table(reg_tab, STAGE, "menu_within_between_region.csv")

## ---- map diet ASVs to the menu NormTaxon vocabulary ----
menu_taxa <- unique(dn$NormTaxon)
diet_to_norm <- function(psr) {
  tt <- as.data.frame(unclass(tax_table(psr)))
  fam <- clean_family_name(as.character(tt$Family))
  ord <- clean_family_name(as.character(tt$Order))     # same cleaner works
  nt <- ifelse(fam %in% menu_taxa, fam,
               ifelse(ord %in% menu_taxa, ord, NA))
  names(nt) <- taxa_names(psr); nt
}

# fish x NormTaxon diet count matrix (PK core), collapsing ASVs to NormTaxon
diet_norm_matrix <- function(psr) {
  psm <- subset_pk_core(psr)
  nt <- diet_to_norm(psm)
  cts <- as(otu_table(psm), "matrix"); if (!taxa_are_rows(psm)) cts <- t(cts)
  # cts: taxa x samples
  keep <- !is.na(nt)
  agg <- rowsum(cts[keep, , drop = FALSE], group = nt[keep])   # NormTaxon x sample
  t(agg)                                                       # sample x NormTaxon
}

## ---- GATE decision (ADVISORY): the 10.1 gate rests on n=1 within-creek pair ----
obj <- rr_objects(ANALYSIS_DEPTH, meta)
if (!gate_pass) {
  if (GATE_10_1_HARD_HALT) {
    rr_log("\n*** GATE 10.1 FAILED and hard-halt is ON: Stages 10.3/10.4 HALTED.")
    tag_finding(STAGE, "10.3-10.4-halted", "verified-by-execution",
                paste("Stages 10.3/10.4 HALTED: menu-precision gate (10.1) failed",
                      "under hard-halt mode."))
    write_session_info(STAGE); close_log()
    cat("\nStage 10 halted at gate 10.1.\n"); quit(save = "no", status = 0)
  }
  rr_log("\n*** GATE 10.1 did not pass, but it is based on a SINGLE within-creek haul")
  rr_log("*** pair (Ipassa only) and so cannot reliably characterize haul-to-haul")
  rr_log("*** error. Per explicit project decision, the gate is ADVISORY and 10.3/10.4")
  rr_log("*** PROCEED. The gate result stands on record; results below inherit the")
  rr_log("*** caveat that menu measurement error is not well quantified.")
  tag_finding(STAGE, "10.1-override", "verified-by-execution",
              paste("10.1 gate not passed but OVERRIDDEN (advisory): it rests on a",
                    "single within-creek haul pair (Ipassa), too thin to bound",
                    "haul error. 10.3/10.4 proceed; results carry the caveat that",
                    "menu measurement error is not well quantified."))
}

## ---- 10.3 passive-sampling null ----
rr_log("\n=== 10.3 Passive-sampling null: induced waveform R^2 vs observed ===")
null_rows <- list()
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  psr <- obj$rare[[paste0("ps", ps_n)]]
  Dm <- diet_norm_matrix(psr)
  sd <- meta[match(rownames(Dm), meta$sampleid), ]
  cc <- stats::complete.cases(sd[, MODEL_VARS])
  Dm <- Dm[cc, , drop = FALSE]; sd <- sd[cc, ]
  sd$Parasite <- factor(sd$Parasite)
  shared_taxa <- intersect(colnames(Dm), colnames(menu_prop))
  if (length(shared_taxa) < 3 || nrow(Dm) < 12) {
    rr_log(sprintf("%s: too few shared menu/diet taxa (%d) -- skipped",
                   ps_name, length(shared_taxa))); next
  }
  # observed waveform R^2 at menu grain (marginal, permutation-free)
  obs_dist <- vegdist(Dm[, shared_taxa] / pmax(rowSums(Dm[, shared_taxa]), 1), "bray")
  obs_R2 <- waveform_marginal_R2(obs_dist, sd)
  depth_i <- pmax(rowSums(Dm[, shared_taxa]), 1)

  # null: each fish draws items from its creek menu (resample vials for menu error)
  sim_R2 <- numeric(NSIM)
  for (s in seq_len(NSIM)) {
    # menu with resampled vials (measurement error propagation)
    dn_b <- dn %>% group_by(creek) %>% slice_sample(prop = 1, replace = TRUE) %>%
      ungroup() %>% group_by(creek, NormTaxon) %>%
      summarize(Count = sum(Count), .groups = "drop")
    mp <- dn_b %>% tidyr::pivot_wider(names_from = NormTaxon, values_from = Count,
                                      values_fill = 0) %>% as.data.frame()
    rownames(mp) <- mp$creek; mp$creek <- NULL
    # align resampled menu to the full shared-taxa set (zero-fill absent taxa),
    # so every probability vector has length == length(shared_taxa)
    mp_full <- matrix(0, nrow(mp), length(shared_taxa),
                      dimnames = list(rownames(mp), shared_taxa))
    common <- intersect(shared_taxa, colnames(mp))
    mp_full[, common] <- as.matrix(mp[, common, drop = FALSE])
    mp <- sweep(mp_full, 1, pmax(rowSums(mp_full), 1), "/")
    simM <- matrix(0, nrow(Dm), length(shared_taxa),
                   dimnames = list(rownames(Dm), shared_taxa))
    for (i in seq_len(nrow(Dm))) {
      ck <- sd$creek[i]
      pr <- if (ck %in% rownames(mp)) as.numeric(mp[ck, ]) else rep(1, length(shared_taxa))
      if (sum(pr) == 0) pr <- rep(1, length(shared_taxa))
      pr <- pr / sum(pr)
      simM[i, ] <- rmultinom(1, size = depth_i[i], prob = pr)
    }
    sdist <- vegdist(simM / pmax(rowSums(simM), 1), "bray")
    sim_R2[s] <- tryCatch(waveform_marginal_R2(sdist, sd),
                          error = function(e) NA_real_)
  }
  p_null <- mean(sim_R2 >= obs_R2, na.rm = TRUE)
  rr_log(sprintf("%s: observed waveform R2=%.4f ; null median=%.4f [%.4f, %.4f] ; p=%.3f (n_taxa=%d)",
                 ps_name, obs_R2, median(sim_R2, na.rm = TRUE),
                 quantile(sim_R2, .025, na.rm = TRUE),
                 quantile(sim_R2, .975, na.rm = TRUE), p_null, length(shared_taxa)))
  null_rows[[ps_name]] <- data.frame(
    primerset = ps_name, n_menu_taxa = length(shared_taxa),
    observed_R2 = round(obs_R2, 4),
    null_median_R2 = round(median(sim_R2, na.rm = TRUE), 4),
    null_lo = round(quantile(sim_R2, .025, na.rm = TRUE), 4),
    null_hi = round(quantile(sim_R2, .975, na.rm = TRUE), 4),
    p_vs_null = round(p_null, 4))
}
if (length(null_rows)) {
  nt <- do.call(rbind, null_rows); write_table(nt, STAGE, "passive_null.csv")
  outside <- all(nt$observed_R2 > nt$null_hi)
  tag_finding(STAGE, "10.3-passive-null", "verified-by-execution",
              sprintf(paste("Passive-availability null: observed waveform R2 outside",
                            "the null (falsified & bounded) in all primer sets = %s.",
                            "Inside => passive availability plausibly explains the",
                            "diet difference."), outside))
}

## ---- 10.4 cross-site electivity (Chesson's alpha) ----
rr_log("\n=== 10.4 Cross-site electivity consistency (Chesson's alpha) ===")
# per-creek diet proportions over shared menu taxa (pooled across that creek's fish)
elect_rows <- list(); alpha_store <- list()
for (ps_n in 1:2) {
  ps_name <- paste0("PS", ps_n)
  psr <- obj$rare[[paste0("ps", ps_n)]]
  Dm <- diet_norm_matrix(psr)
  sd <- meta[match(rownames(Dm), meta$sampleid), ]
  shared_taxa <- intersect(colnames(Dm), colnames(menu_prop))
  creeks <- intersect(rownames(menu_prop), CORE_CREEKS)
  alpha_creek <- sapply(creeks, function(ck) {
    fish <- which(sd$creek == ck)
    if (length(fish) == 0) return(setNames(rep(NA, length(shared_taxa)), shared_taxa))
    r <- colSums(Dm[fish, shared_taxa, drop = FALSE]); r <- r / sum(r)
    p <- as.numeric(menu_prop[ck, shared_taxa]); p <- p / sum(p)
    # structural zeros: taxon available at only this creek's menu = 0 handled by NA
    a <- chesson_alpha(r, p)
    setNames(a, shared_taxa)
  })
  alpha_store[[ps_name]] <- alpha_creek
  # within-waveform cross-creek agreement: TP (Iboundji vs Ipassa), BP (Mengono vs Bambomo)
  agree <- function(c1, c2) {
    if (!all(c(c1, c2) %in% colnames(alpha_creek))) return(NA)
    suppressWarnings(cor(alpha_creek[, c1], alpha_creek[, c2],
                         method = "spearman", use = "complete.obs"))
  }
  tp_agree <- agree("Iboundji Creek", "Ipassa Creek")
  bp_agree <- agree("Mengono Creek", "Bambomo Creek")
  # between-waveform (cross-morph) pairs
  btw <- mean(c(agree("Iboundji Creek", "Mengono Creek"),
                agree("Iboundji Creek", "Bambomo Creek"),
                agree("Ipassa Creek", "Mengono Creek"),
                agree("Ipassa Creek", "Bambomo Creek")), na.rm = TRUE)
  within_mean <- mean(c(tp_agree, bp_agree), na.rm = TRUE)
  rr_log(sprintf("%s: within-waveform agreement TP=%.3f BP=%.3f (mean %.3f); between-waveform mean=%.3f",
                 ps_name, tp_agree, bp_agree, within_mean, btw))
  elect_rows[[ps_name]] <- data.frame(
    primerset = ps_name, TP_cross_creek = round(tp_agree, 3),
    BP_cross_creek = round(bp_agree, 3), within_mean = round(within_mean, 3),
    between_mean = round(btw, 3),
    exact_p_floor = round(1/3, 3),
    note = "Chesson alpha; 2 creeks/waveform => exact-p cannot fall below ~1/3; descriptive; waveform confounded with creek")
}
if (length(elect_rows)) {
  et <- do.call(rbind, elect_rows); write_table(et, STAGE, "cross_site_electivity.csv")
  tag_finding(STAGE, "10.4-electivity", "verified-by-execution",
              paste("Cross-site electivity (Chesson alpha): within- vs between-waveform",
                    "agreement in cross_site_electivity.csv. Exact-p floor ~1/3 (2",
                    "creeks/waveform); descriptive; waveform remains confounded with creek."))
}

write_session_info(STAGE)
close_log()
cat("\nStage 10 complete.\n")
