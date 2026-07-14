# =============================================================================
# _models.R  --  shared analysis helpers (distances, PERMANOVA, betadisper,
#                exact site-permutation). Sourced by the analysis stages.
#
# Design principle: distances are computed on RELATIVE abundances (Bray-Curtis)
# or presence/absence (Jaccard). This keeps every track comparable even after
# the Track A prevalence floor makes per-sample sums unequal (spec Stage 2).
# =============================================================================

suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(dplyr); library(permute)
})

#' samples x taxa relative-abundance matrix from a phyloseq object.
otu_prop_matrix <- function(ps) {
  m <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) m <- t(m)
  rs <- rowSums(m); rs[rs == 0] <- 1
  m / rs
}

#' samples x taxa presence/absence matrix.
otu_pa_matrix <- function(ps) {
  m <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) m <- t(m)
  (m > 0) * 1
}

#' Diet dissimilarity. metric "bray" (on proportions) or "jaccard" (on p/a,
#' binary). Returns a dist object over samples (rows of the matrix).
diet_dist <- function(ps, metric = c("bray", "jaccard")) {
  metric <- match.arg(metric)
  if (metric == "bray") {
    vegdist(otu_prop_matrix(ps), method = "bray")
  } else {
    vegdist(otu_pa_matrix(ps), method = "jaccard", binary = TRUE)
  }
}

#' Prune a phyloseq object to samples with complete (non-NA) values in `vars`,
#' then drop taxa that become all-zero.
complete_cases_ps <- function(ps, vars) {
  sd <- as(sample_data(ps), "data.frame")
  keep <- rownames(sd)[stats::complete.cases(sd[, vars, drop = FALSE])]
  ps2 <- prune_samples(keep, ps)
  prune_taxa(taxa_sums(ps2) > 0, ps2)
}

#' sample_data as a plain data.frame aligned to a dist/matrix row order.
meta_df <- function(ps) as(sample_data(ps), "data.frame")

#' Marginal (Type III) PERMANOVA. Returns tidy term table (Df, R2, F, p).
marginal_adonis <- function(dist, meta, rhs, nperm = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  form <- stats::as.formula(paste("dist ~", rhs))
  a <- adonis2(form, data = meta, permutations = nperm, by = "margin")
  tidy_adonis(a)
}

#' betadisper + permutest for each factor in `factors`. Returns a data.frame with
#' the dispersion F and p per factor (heterogeneous dispersion => a PERMANOVA
#' result cannot be read as a pure centroid difference; spec 4.3).
betadisper_all <- function(dist, meta, factors, nperm = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  out <- lapply(factors, function(f) {
    g <- meta[[f]]
    ok <- !is.na(g)
    if (length(unique(g[ok])) < 2) {
      return(data.frame(factor = f, disp_F = NA, disp_p = NA,
                        note = "fewer than 2 levels"))
    }
    d <- as.dist(as.matrix(dist)[ok, ok])
    bd <- betadisper(d, factor(g[ok]))
    pt <- permutest(bd, permutations = nperm)
    data.frame(factor = f,
               disp_F = pt$tab[1, "F"],
               disp_p = pt$tab[1, "Pr(>F)"],
               note = "")
  })
  do.call(rbind, out)
}

#' Exact site-permutation test (spec 4.4). Waveform is a creek-level property;
#' permute whole creeks, not fish. Enumerate every assignment of the observed
#' morph-group sizes to creeks, compute the fish-level pseudo-F under each, and
#' rank the true labeling. Reports exact p and the attainable floor (1/n_partitions).
#'
#' dist    : fish-level dist object
#' meta    : data.frame aligned to dist, with `group_col` and `site_col`
exact_site_perm_test <- function(dist, meta, group_col = "Waveform_Type",
                                 site_col = "creek") {
  D <- as.matrix(dist)
  ok <- !is.na(meta[[group_col]]) & !is.na(meta[[site_col]])
  D <- D[ok, ok]; meta <- meta[ok, , drop = FALSE]
  site <- as.character(meta[[site_col]])
  grp  <- as.character(meta[[group_col]])

  # creek -> its (single) true morph; verify monomorphism
  creek_grp <- tapply(grp, site, function(x) unique(x))
  if (any(vapply(creek_grp, length, integer(1)) != 1)) {
    stop("exact_site_perm_test: a creek carries >1 group; not creek-level.")
  }
  creek_grp <- unlist(creek_grp)
  creeks <- names(creek_grp)
  C <- length(creeks)
  groups <- unique(creek_grp)
  if (length(groups) != 2) stop("exact_site_perm_test: need exactly 2 groups.")
  n_g1 <- sum(creek_grp == groups[1])

  # pseudo-F for a given creek->group labeling, computed at the fish level
  pseudoF <- function(lab_by_creek) {
    g <- factor(lab_by_creek[site])
    # one-way PERMANOVA F via adonis2 (by="terms"); fast enough for few perms
    a <- adonis2(as.dist(D) ~ g, permutations = 0, by = NULL)
    a$F[1]
  }
  F_obs <- pseudoF(creek_grp)

  # enumerate all ways to pick which creeks are group1 (size n_g1)
  combos <- utils::combn(creeks, n_g1, simplify = FALSE)
  Fs <- vapply(combos, function(sel) {
    lab <- setNames(rep(groups[2], C), creeks)
    lab[sel] <- groups[1]
    pseudoF(lab)
  }, numeric(1))
  # collapse label-swap symmetry: each partition counted twice in combn when
  # groups are equal size; use the distinct set of F values' ranking honestly.
  n_partitions <- length(Fs)
  p_exact <- mean(Fs >= F_obs)
  floor_p <- 1 / n_partitions
  list(F_obs = F_obs, p_exact = p_exact, n_partitions = n_partitions,
       floor_p = floor_p, creeks = creeks, creek_grp = creek_grp)
}
