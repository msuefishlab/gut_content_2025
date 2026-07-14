# ===== DATA LOADING =====

#' Load primer set data into a phyloseq object
#'
#' MIGRATION (2026-07): repointed from the pre-rarefied upstream `.rarefied.qza`
#' to the non-rarefied `..._NO_HOST.qza`, with rarefaction now done IN R at a
#' fixed seed (analysis_plan_v2 Stage 0/1). The shared object is rarefied but NOT
#' taxon-filtered; the Track A prevalence floor is applied per-analysis. Metadata
#' is the reconciled canonical table (run _reconcile_metadata.R first), carrying
#' compatibility aliases (Locality_Name/Sample_Name/Region/Parasite_status) so
#' legacy 07-12 code keeps working. Object builders live in _models.R.
#'
#' @param primerset_num Integer (1 or 2) indicating which primer set
#' @param use_no_host Retained for call-site compatibility; NO_HOST is always used
#' @return rarefied phyloseq object (flat depth = ANALYSIS_DEPTH)
load_primerset_data <- function(primerset_num, use_no_host = TRUE) {
  ps_name <- paste0("primerset", primerset_num)
  raw <- build_ps_raw(primerset_num)            # non-rarefied NO_HOST + canonical meta
  ps  <- rarefy_to(raw, ANALYSIS_DEPTH)         # in-R rarefy, fixed seed
  cat("Loaded", ps_name, ":", nsamples(ps), "samples,", ntaxa(ps),
      "taxa (rarefied in-R to", ANALYSIS_DEPTH, ")\n")
  return(ps)
}


# ===== ALPHA DIVERSITY ANALYSIS =====

#' Analyze alpha diversity with appropriate statistical test
#'
#' @param ps phyloseq object
#' @param group_var Character, column name for grouping variable
#' @return List with diversity dataframe, test result, and test type
analyze_alpha_diversity <- function(ps, group_var) {
  # Calculate diversity
  div <- estimate_richness(ps, measures = c("Shannon", "Simpson", "Chao1"))

  # Add grouping variable
  meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE)
  div[[group_var]] <- meta[[group_var]]
  div[["Sample_Name"]] <- meta$Sample_Name
  # div$SampleID <- rownames(div)

  # Test normality
  shapiro_p <- shapiro.test(div$Shannon)$p.value

  # Choose appropriate test
  if (shapiro_p < 0.05) {
    # Non-parametric
    test_result <- kruskal.test(as.formula(paste("Shannon ~", group_var)),
      data = div
    )
    test_type <- "Kruskal-Wallis"
  } else {
    # Parametric ANOVA
    test_result <- aov(as.formula(paste("Shannon ~", group_var)), data = div)
    test_type <- "ANOVA"
  }

  return(list(
    diversity = div,
    test = test_result,
    test_type = test_type,
    shapiro_p = shapiro_p
  ))
}



# ===== TAXONOMIC HARMONIZATION =====

#' Clean and standardize family-level taxonomy (VECTORIZED; P9-cleared migration)
#'
#' MIGRATION (2026-07): replaced the OLD scalar version with the vectorized NEW
#' policy. The P9 family-set diff (2026-07-13) confirmed OLD and NEW yield the
#' SAME family set (PS1 270, PS2 193; zero casualties), so the stricter drop of
#' uncultured/metagenome/unclassified changes no membership. Defined identically
#' in _models.R; kept here too so the function is consistent regardless of which
#' file is sourced (prevents the scalar copy from clobbering the vectorized one).
#'
#' @param family_string Character vector of raw family names
#' @return Character vector of cleaned family names (NA if unassigned/blank)
clean_family_name <- function(family_string) {
  x <- as.character(family_string)
  x <- sub("^[a-z]__", "", x)   # drop rank prefix (f__ etc.)
  x <- sub("_[0-9]+$", "", x)   # drop trailing _<ncbi taxid>
  x <- trimws(x)
  bad <- is.na(x) | x == "" |
    grepl("unassigned|unclassified|uncultured|metagenome|^NA$", x, ignore.case = TRUE)
  x[bad] <- NA_character_
  x
}


#' Clean and standardize species names (vectorized)
#'
#' @param species_string Character vector of raw species names
#' @return Character vector of cleaned species names
clean_species_name <- function(species_string) {
  # Convert to character (in case it's a factor)
  result <- as.character(species_string)

  # Handle specific case: P. kingsleyae is Paramormyrops, not Petrocephalus
  result <- gsub("^P\\. kingsleyae", "Paramormyrops kingsleyae", result)

  # Expand other abbreviated genus names
  result <- gsub("^M\\. ", "Marcusenius ", result)
  result <- gsub("^P\\. ", "Paramormyrops ", result)

  # Fix known typos
  result <- gsub("zanchlirostrus", "zanchlirostris", result)

  return(result)
}


#' Extract family-level aggregated counts from phyloseq object
#'
#' @param ps phyloseq object
#' @return Data frame with Sample, Family, Count
extract_family_counts <- function(ps) {
  # Get taxonomy table
  tax_df <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)

  # Get OTU table (features as rows, samples as columns)
  otu_df <- as.data.frame(otu_table(ps), stringsAsFactors = FALSE)

  # Ensure they align
  if (taxa_are_rows(ps)) {
    # Already correct orientation
  } else {
    otu_df <- t(otu_df)
  }

  # Add cleaned family names to OTU table
  otu_df$Family_clean <- sapply(tax_df[rownames(otu_df), "Family"], clean_family_name)

  # Remove ASVs without family assignment
  otu_df <- otu_df %>% filter(!is.na(Family_clean))

  # Reshape to long format
  otu_long <- otu_df %>%
    pivot_longer(cols = -Family_clean, names_to = "SampleID", values_to = "Count") %>%
    filter(Count > 0)

  # Aggregate to family level per sample
  family_counts <- otu_long %>%
    group_by(SampleID, Family_clean) %>%
    summarise(Count = sum(Count), .groups = "drop") %>%
    rename(Family = Family_clean)

  return(family_counts)
}


#' Create global color palette for family-level taxa
#'
#' @param ps1 phyloseq object for primer set 1
#' @param ps2 phyloseq object for primer set 2
#' @param top_n Integer, number of top families to include (default 25)
#' @return Named character vector mapping family names to colors
create_global_family_palette <- function(ps1, ps2, min_families = 50) {
  # Transform to relative abundance
  ps1_rel <- transform_sample_counts(ps1, function(x) x / sum(x))
  ps2_rel <- transform_sample_counts(ps2, function(x) x / sum(x))

  # Get family-level abundance from both datasets
  ps1_fam_agg <- tax_glom(ps1_rel, taxrank = "Family", NArm = FALSE)
  ps2_fam_agg <- tax_glom(ps2_rel, taxrank = "Family", NArm = FALSE)

  # Extract mean abundances
  ps1_abund <- taxa_sums(ps1_fam_agg) / nsamples(ps1_fam_agg)
  ps2_abund <- taxa_sums(ps2_fam_agg) / nsamples(ps2_fam_agg)

  # Get family names
  ps1_tax <- tax_table(ps1_fam_agg)[, "Family"] %>%
    as.vector() %>%
    sapply(clean_family_name)
  ps2_tax <- tax_table(ps2_fam_agg)[, "Family"] %>%
    as.vector() %>%
    sapply(clean_family_name)

  # Combine and aggregate
  all_abund <- data.frame(
    Family = c(ps1_tax, ps2_tax),
    Abundance = c(ps1_abund, ps2_abund),
    stringsAsFactors = FALSE
  ) %>%
    group_by(Family) %>%
    summarise(MeanAbund = mean(Abundance), .groups = "drop") %>%
    filter(!is.na(Family) & Family != "") %>%
    arrange(desc(MeanAbund))

  n_families <- nrow(all_abund)

  # Generate highly distinct colors using multiple strategies
  # 1. Start with hand-picked distinct colors for most common families
  # 2. Supplement with algorithmically spaced colors for remaining families

  # Set of maximally distinct base colors (avoid greys - reserved for "Other")
  # Expanded palette with more distinct hues
  distinct_colors <- c(
    "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7",
    "#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377",
    "#EE3377", "#009988", "#CC3311", "#EE7733", "#0077BB", "#33BBEE",
    "#CC6677", "#882255", "#AA4499", "#117733", "#332288", "#44AA99", "#999933",
    "#DDCC77", "#661100", "#6699CC", "#AA4466", "#771122", "#DD7788",
    "#88CCEE", "#332288", "#117733", "#999933", "#882255", "#CC6677"
  )

  if (n_families <= length(distinct_colors)) {
    # Use distinct colors directly
    family_colors <- setNames(
      distinct_colors[1:n_families],
      all_abund$Family
    )
  } else {
    # For many families, use distinct colors for top families
    # then fill in with algorithmically spaced colors
    n_distinct <- length(distinct_colors)
    n_additional <- n_families - n_distinct

    # Generate additional colors using rainbow with maximum hue separation
    additional_colors <- grDevices::rainbow(n_additional, s = 0.8, v = 0.8)

    # Combine: distinct colors first (for most abundant), then additional
    all_colors <- c(distinct_colors, additional_colors)

    family_colors <- setNames(
      all_colors[1:n_families],
      all_abund$Family
    )
  }

  # Add "Other" category in gray
  family_colors["Other"] <- "#808080"

  return(family_colors)
}


# ===== SELECTIVITY CALCULATIONS =====

#' Calculate Ivlev's Electivity Index
#'
#' @param r Numeric, proportion in diet (use)
#' @param p Numeric, proportion in environment (availability)
#' @return Numeric, Ivlev's E (-1 to +1)
ivlev_index <- function(r, p) {
  if (r + p == 0) {
    return(NA_real_)
  }
  return((r - p) / (r + p))
}


#' Calculate Chesson's Alpha
#'
#' @param r Numeric vector, proportions in diet
#' @param p Numeric vector, proportions in environment
#' @return Numeric vector, Chesson's alpha values
chesson_alpha <- function(r, p) {
  # Avoid division by zero
  ratio <- ifelse(p > 0, r / p, NA_real_)
  sum_ratio <- sum(ratio, na.rm = TRUE)

  if (sum_ratio == 0) {
    return(rep(NA_real_, length(r)))
  }

  alpha <- ratio / sum_ratio
  return(alpha)
}


#' Calculate Jacobs' Index
#'
#' @param r Numeric, proportion in diet
#' @param p Numeric, proportion in environment
#' @return Numeric, Jacobs' D (-1 to +1)
jacobs_index <- function(r, p) {
  denominator <- r + p - 2 * r * p
  if (denominator == 0) {
    return(NA_real_)
  }
  return((r - p) / denominator)
}


#' Calculate all selectivity indices for a fish group
#'
#' @section RETIRE -- no manuscript claim (PIPELINE_DIFF Sec 7B / Sec 3D):
#' `calculate_selectivity()` and its `Selection_Type` classifier are RETIRED.
#' They are built on **Ivlev's E**, an index artifact: E saturates at +/-1, is
#' density-sensitive, and manufactures spurious "preference" from structural
#' zeros (a taxon available at only one creek scores E = +1 wherever it is eaten
#' because availability = 0). The `Selection_Type` cutoffs (E > 0.2 Preference /
#' E < -0.2 Avoidance) inherit every one of those artifacts. **Chesson's alpha
#' (`chesson_alpha`, density-invariant) is the only defensible electivity metric**
#' and is what the manuscript's Stage-10 selectivity inference now uses.
#'
#' The definitions are retained here only so legacy documents parse; they have
#' **no live call site** in the Stage-10 analysis (10_availability.Rmd)
#' and MUST NOT carry a manuscript claim. Do not reintroduce them.
#'
#' @param diet_counts Data frame with Family and Count columns (diet)
#' @param env_counts Data frame with Family and Count columns (environment)
#' @return Data frame with Family, Availability_prop, Use_prop, and selectivity indices
calculate_selectivity <- function(diet_counts, env_counts) {
  # Calculate proportions
  diet_prop <- diet_counts %>%
    mutate(Use_prop = Count / sum(Count)) %>%
    select(Family, Use_prop)

  env_prop <- env_counts %>%
    mutate(Availability_prop = Count / sum(Count)) %>%
    select(Family, Availability_prop)

  # Get all families present in either dataset
  all_families <- unique(c(diet_prop$Family, env_prop$Family))

  # Create complete dataframe
  selectivity_df <- data.frame(Family = all_families) %>%
    left_join(env_prop, by = "Family") %>%
    left_join(diet_prop, by = "Family") %>%
    replace_na(list(Availability_prop = 0, Use_prop = 0))

  # Calculate Chesson's alpha for all families
  chesson_vals <- chesson_alpha(selectivity_df$Use_prop, selectivity_df$Availability_prop)

  # Calculate indices
  selectivity_df <- selectivity_df %>%
    mutate(
      Ivlev_E = mapply(ivlev_index, Use_prop, Availability_prop),
      Jacobs_D = mapply(jacobs_index, Use_prop, Availability_prop),
      Chesson_Alpha = chesson_vals,
      Selection_Type = case_when(
        is.na(Ivlev_E) ~ "Undefined",
        Ivlev_E > 0.2 ~ "Preference",
        Ivlev_E < -0.2 ~ "Avoidance",
        TRUE ~ "Neutral"
      )
    )

  return(selectivity_df)
}


# ===== FUZZY MATCHING FOR PHYLOGENY =====

#' Parse tree tip labels to extract genus and species
#'
#' @param tip_labels Character vector of tree tip labels
#' @return Character vector of "Genus species" format
parse_tree_tips <- function(tip_labels) {
  # Split on underscores and extract first two parts
  parsed <- sapply(tip_labels, function(tip) {
    parts <- strsplit(tip, "_")[[1]]
    if (length(parts) >= 2) {
      paste(parts[1], parts[2])
    } else {
      tip # Return original if can't parse
    }
  }, USE.NAMES = FALSE)

  return(parsed)
}



#' Fuzzy match species names with Levenshtein distance
#'
#' @param query Character, species name to match
#' @param targets Character vector, candidate species names
#' @param max_dist Integer, maximum Levenshtein distance (default 2)
#' @return List with matched_target, distance, match_type
fuzzy_match_species <- function(query, targets, max_dist = 2) {
  # Try exact match first
  exact_match <- which(targets == query)
  if (length(exact_match) > 0) {
    return(list(
      matched_target = targets[exact_match[1]],
      distance = 0,
      match_type = "exact"
    ))
  }

  # Calculate Levenshtein distances
  distances <- stringdist::stringdist(query, targets, method = "lv")

  # Find best match within threshold
  best_idx <- which.min(distances)
  best_dist <- distances[best_idx]

  if (best_dist <= max_dist) {
    return(list(
      matched_target = targets[best_idx],
      distance = best_dist,
      match_type = "fuzzy"
    ))
  }

  # No match found
  return(list(
    matched_target = NA_character_,
    distance = NA_integer_,
    match_type = "no_match"
  ))
}


#' Match Bale Creek species to phylogeny with fuzzy matching
#'
#' @param ps_bale phyloseq object for Bale Creek samples
#' @param phylo_tree phylo object (tree)
#' @return List with matched_species, match_table, n_matched, n_species
match_bale_species_to_phylogeny <- function(ps_bale, phylo_tree) {
  # Define special case dictionary
  # Map full species names (as they appear in metadata) to tree tip PATTERNS
  # Note: tree tips have suffixes, so we use patterns like "^Paramormyrops_SZA"
  special_cases <- list(
    "Paramormyrops spp. 'SZA'" = "^Paramormyrops_SZA",
    "Paramormyrops spp. SZA" = "^Paramormyrops_SZA",
    "Paramormyrops spp. 'MAG'" = "^Paramormyrops_mag",
    "Paramormyrops spp. MAG" = "^Paramormyrops_mag",
    "Paramormyrops spp. 'TEN'" = "^Paramormyrops_TEN",
    "Paramormyrops spp. TEN" = "^Paramormyrops_TEN",
    "Paramormyrops spp. 'TEU'" = "^Paramormyrops_TEU",
    "Paramormyrops spp. TEU" = "^Paramormyrops_TEU",
    "Paramormyrops spp. 'VAD'" = "^Paramormyrops_batesii",
    "Paramormyrops spp. VAD" = "^Paramormyrops_batesii",
    "Marcusenius moori" = "^Marcusenius_moorii",
    "Mormyrops zanchlirostris" = "^Mormyrops_zanclirostris",
    "Petrocephalus simus" = "^Petrocephalus_balayi"
  )

  # Get Bale species from phyloseq metadata
  meta <- data.frame(sample_data(ps_bale), stringsAsFactors = FALSE)

  # Ensure Species and Genus columns are character, not factor
  meta$Species <- as.character(meta$Species)
  meta$Genus <- as.character(meta$Genus)

  # Get unique species
  bale_species_raw <- unique(meta$Species)

  # Create genus lookup for each species
  genus_lookup <- character(length(bale_species_raw))
  names(genus_lookup) <- bale_species_raw
  for (sp in bale_species_raw) {
    genus_lookup[sp] <- meta$Genus[meta$Species == sp][1]
  }

  # Normalize Bale species names (expand abbreviations if needed)
  bale_species_normalized <- character(length(bale_species_raw))
  for (i in seq_along(bale_species_raw)) {
    sp <- bale_species_raw[i]
    genus <- genus_lookup[sp]

    # Check if species is abbreviated (starts with single letter + period)
    if (grepl("^[A-Z]\\. ", sp)) {
      # Replace abbreviated genus with full genus from metadata
      bale_species_normalized[i] <- sub("^[A-Z]\\. ", paste0(genus, " "), sp)
    } else {
      # Already in full format
      bale_species_normalized[i] <- sp
    }
  }

  # Parse tree tips
  tree_tips <- phylo_tree$tip.label
  tree_species <- parse_tree_tips(tree_tips)
  names(tree_species) <- tree_tips

  # Debug output
  cat("\nDEBUG - Bale species to match:\n")
  for (i in seq_along(bale_species_raw)) {
    cat("  ", i, ": ", bale_species_raw[i], " --> ", bale_species_normalized[i], "\n", sep = "")
  }

  # Prepare results table
  match_table <- data.frame(
    bale_species = bale_species_raw,
    normalized_species = bale_species_normalized,
    tree_tip = NA_character_,
    tree_species = NA_character_,
    match_type = NA_character_,
    distance = NA_integer_,
    stringsAsFactors = FALSE
  )

  # Match each Bale species
  for (i in seq_along(bale_species_normalized)) {
    query <- bale_species_normalized[i]

    # Check special cases first (try both with and without quotes)
    query_clean <- gsub("'", "", query) # Remove quotes for matching

    # Try to find matching special case
    special_pattern <- NULL
    if (query %in% names(special_cases)) {
      special_pattern <- special_cases[[query]]
    } else if (query_clean %in% names(special_cases)) {
      special_pattern <- special_cases[[query_clean]]
    }

    if (!is.null(special_pattern)) {
      # Find tree tip matching this pattern
      matched_tips <- grep(special_pattern, tree_tips, value = TRUE)

      if (length(matched_tips) > 0) {
        # Take first match
        match_table$tree_tip[i] <- matched_tips[1]
        match_table$tree_species[i] <- tree_species[matched_tips[1]]
        match_table$match_type[i] <- "special_case"
        match_table$distance[i] <- NA_integer_
        next
      }
    }

    # Try fuzzy matching on parsed species names
    match_result <- fuzzy_match_species(query, tree_species, max_dist = 2)

    if (!is.na(match_result$matched_target)) {
      # Find corresponding tip label
      matched_tip <- names(tree_species)[tree_species == match_result$matched_target][1]

      match_table$tree_tip[i] <- matched_tip
      match_table$tree_species[i] <- match_result$matched_target
      match_table$match_type[i] <- match_result$match_type
      match_table$distance[i] <- match_result$distance
    }
  }

  # Count successful matches
  n_matched <- sum(!is.na(match_table$tree_tip))
  n_species <- nrow(match_table)

  # Extract matched tips for downstream use
  matched_tips <- match_table$tree_tip[!is.na(match_table$tree_tip)]

  return(list(
    matched_species = matched_tips,
    match_table = match_table,
    n_matched = n_matched,
    n_species = n_species
  ))
}


# ===== ADDITIONAL ANALYSIS FUNCTIONS =====

#' Aggregate phyloseq object to family level
#'
#' @param ps phyloseq object
#' @return phyloseq object aggregated to family level
aggregate_to_family <- function(ps) {
  ps_family <- tax_glom(ps, taxrank = "Family", NArm = FALSE)
  return(ps_family)
}



# ===== TURNOVER vs ABUNDANCE ANALYSIS =====

#' Calculate ASV overlap between two groups using Jaccard similarity
#'
#' @param ps phyloseq object
#' @param group_var Character, metadata column name (e.g., "Sex")
#' @param group1 Character, first group name (e.g., "Male")
#' @param group2 Character, second group name (e.g., "Female")
#' @return List with overlap metrics and ASV vectors
calculate_asv_overlap_jaccard <- function(ps, group_var, group1, group2) {
  # Get metadata
  meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE)

  # Get OTU table (taxa as rows)
  otu_mat <- as.matrix(otu_table(ps))
  if (!taxa_are_rows(ps)) {
    otu_mat <- t(otu_mat)
  }

  # Get samples for each group
  samples_g1 <- rownames(meta)[meta[[group_var]] == group1]
  samples_g2 <- rownames(meta)[meta[[group_var]] == group2]

  # Get ASVs present in each group (>0 reads in at least one sample)
  asvs_g1 <- rownames(otu_mat)[rowSums(otu_mat[, samples_g1, drop = FALSE]) > 0]
  asvs_g2 <- rownames(otu_mat)[rowSums(otu_mat[, samples_g2, drop = FALSE]) > 0]

  # Set operations
  shared_asvs <- intersect(asvs_g1, asvs_g2)
  unique_g1 <- setdiff(asvs_g1, asvs_g2)
  unique_g2 <- setdiff(asvs_g2, asvs_g1)

  # Jaccard similarity
  union_asvs <- union(asvs_g1, asvs_g2)
  jaccard <- length(shared_asvs) / length(union_asvs)

  return(list(
    n_shared = length(shared_asvs),
    n_unique_g1 = length(unique_g1),
    n_unique_g2 = length(unique_g2),
    n_total = length(union_asvs),
    jaccard = jaccard,
    shared_asvs = shared_asvs,
    unique_g1 = unique_g1,
    unique_g2 = unique_g2
  ))
}


#' Test abundance differences for shared ASVs between two groups
#'
#' @param ps phyloseq object
#' @param shared_asvs Character vector of ASV IDs to test
#' @param group_var Character, grouping variable (e.g., "Sex")
#' @param group1 Character, first group name
#' @param group2 Character, second group name
#' @return Data frame with test results for each ASV
test_shared_asv_abundances <- function(ps, shared_asvs, group_var, group1, group2) {
  # Get metadata
  meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE)

  # Get OTU table (taxa as rows)
  otu_mat <- as.matrix(otu_table(ps))
  if (!taxa_are_rows(ps)) {
    otu_mat <- t(otu_mat)
  }

  # Get taxonomy
  tax_df <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)

  # Get samples for each group (ensure they match OTU matrix column names)
  samples_g1 <- rownames(meta)[meta[[group_var]] == group1]
  samples_g2 <- rownames(meta)[meta[[group_var]] == group2]

  # Ensure samples exist in OTU matrix
  samples_g1 <- intersect(samples_g1, colnames(otu_mat))
  samples_g2 <- intersect(samples_g2, colnames(otu_mat))

  # Initialize results dataframe
  results <- data.frame(
    ASV = shared_asvs,
    Mean_G1 = NA_real_,
    Mean_G2 = NA_real_,
    Median_G1 = NA_real_,
    Median_G2 = NA_real_,
    Wilcox_W = NA_real_,
    Wilcox_p = NA_real_,
    Family = NA_character_,
    stringsAsFactors = FALSE
  )

  # Test each ASV
  for (i in seq_along(shared_asvs)) {
    asv <- shared_asvs[i]

    # Extract abundances (ensure ASV exists in matrix)
    if (asv %in% rownames(otu_mat)) {
      # Extract as numeric vectors (not otu_table objects)
      g1_abundances <- as.numeric(otu_mat[asv, samples_g1])
      g2_abundances <- as.numeric(otu_mat[asv, samples_g2])

      # Calculate summary stats
      results$Mean_G1[i] <- mean(g1_abundances)
      results$Mean_G2[i] <- mean(g2_abundances)
      results$Median_G1[i] <- median(g1_abundances)
      results$Median_G2[i] <- median(g2_abundances)

      # Wilcoxon test
      wt <- wilcox.test(g1_abundances, g2_abundances, exact = FALSE)
      results$Wilcox_W[i] <- wt$statistic
      results$Wilcox_p[i] <- wt$p.value
    }

    # Get family annotation
    if (asv %in% rownames(tax_df)) {
      results$Family[i] <- tax_df[asv, "Family"]
    }
  }

  # FDR correction
  results$Wilcox_p_adj <- p.adjust(results$Wilcox_p, method = "fdr")
  results$Significant <- results$Wilcox_p_adj < 0.05

  # Sort by p-value
  results <- results[order(results$Wilcox_p), ]

  return(results)
}


#' Partition Bray-Curtis dissimilarity into turnover and abundance components
#'
#' @param ps phyloseq object
#' @param group_var Character, grouping variable
#' @param group1 Character, first group name
#' @param group2 Character, second group name
#' @return List with partitioning metrics
partition_bray_curtis_turnover_abundance <- function(ps, group_var, group1, group2) {
  # Get metadata
  meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE)

  # Get OTU table (samples as rows for vegdist)
  otu_mat <- as.matrix(otu_table(ps))
  if (taxa_are_rows(ps)) {
    otu_mat <- t(otu_mat)
  }

  # Get samples for each group
  samples_g1 <- rownames(meta)[meta[[group_var]] == group1]
  samples_g2 <- rownames(meta)[meta[[group_var]] == group2]

  # Calculate BC on full abundance data
  dist_total <- vegdist(otu_mat, method = "bray")

  # Calculate turnover component using Jaccard (designed for presence/absence)
  # Jaccard is more appropriate than BC on binary data
  otu_binary <- (otu_mat > 0) * 1
  dist_turnover <- vegdist(otu_binary, method = "jaccard")

  # Extract between-group distances
  dist_mat_total <- as.matrix(dist_total)
  dist_mat_turnover <- as.matrix(dist_turnover)

  # Get all pairwise distances between groups
  between_total <- dist_mat_total[samples_g1, samples_g2]
  between_turnover <- dist_mat_turnover[samples_g1, samples_g2]

  # Calculate mean dissimilarities
  mean_bc_total <- mean(between_total)
  mean_jaccard_turnover <- mean(between_turnover)

  # For BC partitioning, scale Jaccard to be comparable to BC
  # Use the min of Jaccard and BC_total to ensure turnover <= total
  mean_bc_turnover <- min(mean_jaccard_turnover, mean_bc_total)
  mean_bc_abundance <- mean_bc_total - mean_bc_turnover

  # Calculate proportions
  prop_turnover <- mean_bc_turnover / mean_bc_total
  prop_abundance <- mean_bc_abundance / mean_bc_total

  return(list(
    bc_total = mean_bc_total,
    bc_turnover = mean_bc_turnover,
    bc_abundance = mean_bc_abundance,
    prop_turnover = prop_turnover,
    prop_abundance = prop_abundance,
    n_comparisons = length(between_total)
  ))
}



# ===== SIMPER DRILL-DOWN ANALYSIS =====

#' Subset phyloseq object to a specific family
#'
#' @param ps phyloseq object
#' @param family_name Character, family name to subset to (e.g., "Chironomidae")
#' @param min_asvs Integer, minimum ASVs required (default 2)
#' @param min_samples Integer, minimum samples with family reads (default 5)
#' @return List with ps (subset phyloseq), metadata, n_asvs, or NULL if insufficient data
subset_to_family <- function(ps, family_name, min_asvs = 2, min_samples = 5) {
  # Get taxonomy table
  tax_df <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)

  # Clean family names in taxonomy
  tax_df$Family_clean <- sapply(tax_df$Family, clean_family_name)

  # Find ASVs in the target family (handle QIIME2 suffixes)
  family_asvs <- rownames(tax_df)[
    !is.na(tax_df$Family_clean) &
      grepl(paste0("^", family_name), tax_df$Family_clean)
  ]

  if (length(family_asvs) < min_asvs) {
    cat(
      "  WARNING: Only", length(family_asvs), "ASVs in", family_name,
      "- need at least", min_asvs, "\n"
    )
    return(NULL)
  }

  # Subset to family ASVs
  ps_family <- prune_taxa(family_asvs, ps)

  # Remove samples with zero reads
  ps_family <- prune_samples(sample_sums(ps_family) > 0, ps_family)

  if (nsamples(ps_family) < min_samples) {
    cat(
      "  WARNING: Only", nsamples(ps_family), "samples with", family_name,
      "- need at least", min_samples, "\n"
    )
    return(NULL)
  }

  # Get metadata
  meta <- data.frame(sample_data(ps_family), stringsAsFactors = FALSE)

  return(list(
    ps = ps_family,
    metadata = meta,
    n_asvs = ntaxa(ps_family)
  ))
}


#' Run complete drill-down analysis for a single family
#'
#' @param ps phyloseq object
#' @param family_name Character, family name to analyze
#' @param group_var Character, grouping variable (e.g., "Sex")
#' @param group1 Character, first group name (e.g., "Male")
#' @param group2 Character, second group name (e.g., "Female")
#' @param primerset_name Character, primer set label for output
#' @return List with all drill-down results, or NULL if insufficient data
run_family_drilldown <- function(ps, family_name, group_var, group1, group2,
                                 primerset_name) {
  cat("\n--- Family:", family_name, "---\n")

  # Subset to family
  family_subset <- subset_to_family(ps, family_name)

  if (is.null(family_subset)) {
    cat("  Skipping", family_name, "- insufficient data\n")
    return(NULL)
  }

  ps_fam <- family_subset$ps

  cat("  ASVs:", family_subset$n_asvs, "\n")
  cat("  Samples:", nsamples(ps_fam), "\n")

  # Check group sizes
  meta <- data.frame(sample_data(ps_fam), stringsAsFactors = FALSE)
  n_g1 <- sum(meta[[group_var]] == group1, na.rm = TRUE)
  n_g2 <- sum(meta[[group_var]] == group2, na.rm = TRUE)

  cat("  ", group1, ":", n_g1, "\n", sep = "")
  cat("  ", group2, ":", n_g2, "\n", sep = "")

  if (n_g1 < 3 || n_g2 < 3) {
    cat("  WARNING: Insufficient samples per group (need >= 3)\n")
    return(NULL)
  }

  # 1. ASV overlap
  overlap_result <- calculate_asv_overlap_jaccard(ps_fam, group_var, group1, group2)

  cat("  Shared ASVs:", overlap_result$n_shared, "\n")
  cat("  ", group1, "-only:", overlap_result$n_unique_g1, "\n", sep = "")
  cat("  ", group2, "-only:", overlap_result$n_unique_g2, "\n", sep = "")
  cat("  Jaccard similarity:", round(overlap_result$jaccard, 3), "\n")

  # 2. Abundance testing for shared ASVs
  abundance_tests <- NULL
  n_sig <- 0
  pct_sig <- 0

  if (overlap_result$n_shared > 0) {
    abundance_tests <- test_shared_asv_abundances(
      ps_fam, overlap_result$shared_asvs, group_var, group1, group2
    )
    n_sig <- sum(abundance_tests$Significant, na.rm = TRUE)
    pct_sig <- 100 * n_sig / nrow(abundance_tests)
    cat("  Significant abundance differences:", n_sig, "/",
      nrow(abundance_tests), "(", round(pct_sig, 1), "%)\n",
      sep = ""
    )
  }

  # 3. Bray-Curtis partitioning
  partition_result <- partition_bray_curtis_turnover_abundance(
    ps_fam, group_var, group1, group2
  )

  cat("  BC total:", round(partition_result$bc_total, 3), "\n")
  cat("  Turnover:", round(100 * partition_result$prop_turnover, 1), "%\n", sep = "")
  cat("  Abundance:", round(100 * partition_result$prop_abundance, 1), "%\n", sep = "")

  # Determine dominant mechanism
  dominant <- if (partition_result$prop_turnover > 0.6) {
    "Turnover"
  } else if (partition_result$prop_abundance > 0.6) {
    "Abundance"
  } else {
    "Mixed"
  }

  cat("  Dominant mechanism:", dominant, "\n")

  return(list(
    family = family_name,
    n_asvs = family_subset$n_asvs,
    n_samples = nsamples(ps_fam),
    n_g1 = n_g1,
    n_g2 = n_g2,
    overlap = overlap_result,
    abundance_tests = abundance_tests,
    n_sig_abundance = n_sig,
    pct_sig_abundance = pct_sig,
    partition = partition_result,
    dominant_mechanism = dominant
  ))
}


#' Run drill-down analysis for multiple families from SIMPER results
#'
#' @param ps phyloseq object
#' @param simper_table Data frame with Family and contr_pct columns
#' @param group_var Character, grouping variable
#' @param group1 Character, first group name
#' @param group2 Character, second group name
#' @param primerset_name Character, primer set label
#' @param contr_threshold Numeric, minimum % contribution (default 5)
#' @param max_families Integer, maximum families to analyze (default 10)
#' @return Named list of drill-down results by family
run_multi_family_drilldown <- function(ps, simper_table, group_var, group1, group2,
                                       primerset_name, contr_threshold = 5,
                                       max_families = 10) {
  cat("\n=== ", primerset_name, ": MULTI-FAMILY DRILL-DOWN ===\n", sep = "")
  cat("Threshold: >", contr_threshold, "% contribution\n", sep = "")

  # Filter to qualifying families
  qualifying_families <- simper_table %>%
    filter(contr_pct >= contr_threshold) %>%
    arrange(desc(contr_pct)) %>%
    slice_head(n = max_families)

  if (nrow(qualifying_families) == 0) {
    cat("No families meet the contribution threshold\n")
    return(list())
  }

  cat("Analyzing", nrow(qualifying_families), "families\n")

  # Run drill-down for each family
  results <- list()

  for (i in 1:nrow(qualifying_families)) {
    family_name <- as.character(qualifying_families$Family[i])
    contr <- as.numeric(qualifying_families$contr_pct[i])

    cat("\n[", i, "/", nrow(qualifying_families), "] ", family_name,
      " (", round(contr, 1), "% contribution)\n",
      sep = ""
    )

    family_result <- run_family_drilldown(
      ps, family_name, group_var, group1, group2, primerset_name
    )

    if (!is.null(family_result)) {
      family_result$simper_contribution <- contr
      results[[family_name]] <- family_result
    }
  }

  cat("\n=== SUMMARY ===\n")
  cat(
    "Successfully analyzed", length(results), "/",
    nrow(qualifying_families), "families\n"
  )

  return(results)
}


#' Summarize drill-down results into publication-ready table
#'
#' @param drilldown_results List of drill-down results from run_multi_family_drilldown
#' @return Data frame with summary statistics by family
summarize_drilldown_results <- function(drilldown_results) {
  if (length(drilldown_results) == 0) {
    cat("No results to summarize\n")
    return(data.frame())
  }

  summary_list <- list()

  for (family_name in names(drilldown_results)) {
    res <- drilldown_results[[family_name]]

    summary_list[[family_name]] <- data.frame(
      Family = as.character(family_name),
      SIMPER_Contr_Pct = as.numeric(res$simper_contribution),
      N_ASVs = as.integer(res$n_asvs),
      N_Shared = as.integer(res$overlap$n_shared),
      N_Unique_G1 = as.integer(res$overlap$n_unique_g1),
      N_Unique_G2 = as.integer(res$overlap$n_unique_g2),
      Jaccard = as.numeric(res$overlap$jaccard),
      BC_Total = as.numeric(res$partition$bc_total),
      BC_Turnover_Pct = as.numeric(100 * res$partition$prop_turnover),
      BC_Abundance_Pct = as.numeric(100 * res$partition$prop_abundance),
      Dominant_Mechanism = as.character(res$dominant_mechanism),
      Pct_Sig_Abundance = as.numeric(res$pct_sig_abundance),
      stringsAsFactors = FALSE
    )
  }

  # Check if we have any results
  if (length(summary_list) == 0) {
    cat("No families had sufficient data for analysis\n")
    return(data.frame())
  }

  summary_df <- do.call(rbind, summary_list)
  rownames(summary_df) <- NULL

  # Sort by SIMPER contribution
  summary_df <- summary_df[order(-summary_df$SIMPER_Contr_Pct), ]

  return(summary_df)
}


#' Create faceted visualization of turnover vs abundance by family
#'
#' @param summary_table Data frame from summarize_drilldown_results
#' @param title Character, plot title
#' @return ggplot object
plot_drilldown_summary <- function(summary_table, title = "") {
  if (nrow(summary_table) == 0) {
    cat("No data to plot\n")
    return(NULL)
  }

  # Reshape for stacked bars
  plot_data <- summary_table %>%
    select(Family, BC_Turnover_Pct, BC_Abundance_Pct, Dominant_Mechanism) %>%
    pivot_longer(
      cols = c(BC_Turnover_Pct, BC_Abundance_Pct),
      names_to = "Component", values_to = "Percentage"
    ) %>%
    mutate(
      Component = ifelse(Component == "BC_Turnover_Pct", "Turnover", "Abundance"),
      Family = factor(Family, levels = rev(summary_table$Family)) # Order by contribution
    )

  # Create plot
  p <- ggplot(plot_data, aes(x = Percentage, y = Family, fill = Component)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(values = c("Turnover" = "#0072B2", "Abundance" = "#D55E00")) +
    theme_minimal() +
    labs(
      title = title,
      subtitle = "Partitioning of Bray-Curtis dissimilarity",
      x = "Percentage of BC Dissimilarity",
      y = "Prey Family",
      fill = "Component"
    ) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    ) +
    geom_vline(xintercept = 50, linetype = "dashed", color = "gray50", alpha = 0.5)

  return(p)
}

# ==============================================================================
# ASV-LEVEL TWO-PANEL VISUALIZATION FUNCTIONS
# ==============================================================================

#' Calculate ASV Category Proportions
#'
#' Calculate total reads from Shared, G1-only, and G2-only ASVs for each group
#'
#' @param ps phyloseq object
#' @param overlap_result Result from calculate_asv_overlap_jaccard()
#' @param group_var Grouping variable name in sample_data
#' @param group1 First group level
#' @param group2 Second group level
#' @return Data frame with columns Group, Category, Reads, Proportion
calculate_asv_category_proportions <- function(ps, overlap_result, group_var, group1, group2) {
  # Extract OTU matrix (ensure taxa as rows)
  otu_mat <- as.matrix(otu_table(ps))
  if (!taxa_are_rows(ps)) {
    otu_mat <- t(otu_mat)
  }

  # Get sample IDs for each group
  meta <- as.data.frame(sample_data(ps))
  samples_g1 <- rownames(meta)[meta[[group_var]] == group1]
  samples_g2 <- rownames(meta)[meta[[group_var]] == group2]

  # Initialize results
  results <- data.frame()

  # Process Group 1
  if (length(samples_g1) > 0) {
    # Sum reads for each category
    shared_reads <- sum(otu_mat[overlap_result$shared_asvs, samples_g1, drop = FALSE])
    g1_only_reads <- sum(otu_mat[overlap_result$unique_g1, samples_g1, drop = FALSE])
    g2_only_reads <- sum(otu_mat[overlap_result$unique_g2, samples_g1, drop = FALSE])

    total_g1 <- shared_reads + g1_only_reads + g2_only_reads

    results <- rbind(results, data.frame(
      Group = rep(group1, 3),
      Category = c("Shared", paste0(group1, "-only"), paste0(group2, "-only")),
      Reads = c(shared_reads, g1_only_reads, g2_only_reads),
      Proportion = c(shared_reads, g1_only_reads, g2_only_reads) / total_g1 * 100
    ))
  }

  # Process Group 2
  if (length(samples_g2) > 0) {
    shared_reads <- sum(otu_mat[overlap_result$shared_asvs, samples_g2, drop = FALSE])
    g1_only_reads <- sum(otu_mat[overlap_result$unique_g1, samples_g2, drop = FALSE])
    g2_only_reads <- sum(otu_mat[overlap_result$unique_g2, samples_g2, drop = FALSE])

    total_g2 <- shared_reads + g1_only_reads + g2_only_reads

    results <- rbind(results, data.frame(
      Group = rep(group2, 3),
      Category = c("Shared", paste0(group1, "-only"), paste0(group2, "-only")),
      Reads = c(shared_reads, g1_only_reads, g2_only_reads),
      Proportion = c(shared_reads, g1_only_reads, g2_only_reads) / total_g2 * 100
    ))
  }

  # Set factor levels for Category (for stacking order: G2-only, Shared, G1-only)
  results$Category <- factor(results$Category,
    levels = c(paste0(group2, "-only"), "Shared", paste0(group1, "-only"))
  )
  results$Group <- factor(results$Group, levels = c(group1, group2))

  return(results)
}

#' Extract Top SIMPER ASVs with Taxonomy and Category
#'
#' Extract top N ASVs from SIMPER with taxonomy labels and category assignment
#'
#' @param simper_result SIMPER result object from vegan::simper()
#' @param comparison_name Name of comparison in SIMPER result (e.g., "Male_Female")
#' @param ps phyloseq object for taxonomy lookup
#' @param overlap_result Result from calculate_asv_overlap_jaccard()
#' @param group1 First group name
#' @param group2 Second group name
#' @param top_n Number of top ASVs to extract (default 20)
#' @return Data frame with ASV, Genus, Family, Contribution_Pct, Category, Display_Label
extract_top_simper_asvs <- function(simper_result, comparison_name, ps, overlap_result,
                                    group1, group2, top_n = 20) {
  # Extract SIMPER data for the comparison
  simper_comp <- simper_result[[comparison_name]]

  # Get ASV names, contributions, and group averages
  asv_names <- simper_comp$species
  avg_contrib <- simper_comp$average
  overall_contrib <- simper_comp$overall
  ava <- simper_comp$ava # average abundance in group A
  avb <- simper_comp$avb # average abundance in group B

  # Calculate contribution percentage
  contrib_pct <- (avg_contrib / overall_contrib) * 100

  # Create initial data frame
  simper_df <- data.frame(
    ASV = asv_names,
    Contribution = avg_contrib,
    Contribution_Pct = contrib_pct,
    Avg_G1 = ava,
    Avg_G2 = avb,
    stringsAsFactors = FALSE
  )

  # Sort by contribution and take top N
  simper_df <- simper_df[order(-simper_df$Contribution_Pct), ]
  simper_df <- head(simper_df, top_n)

  # Get taxonomy for these ASVs
  tax <- as.data.frame(tax_table(ps))
  simper_df$Genus <- tax[simper_df$ASV, "Genus"]
  simper_df$Family <- tax[simper_df$ASV, "Family"]

  # Clean QIIME2 prefixes
  simper_df$Genus <- sub("^g__", "", simper_df$Genus)
  simper_df$Family <- sub("^f__", "", simper_df$Family)

  # Replace empty/NA genus with truncated ASV ID
  simper_df$Genus <- ifelse(
    is.na(simper_df$Genus) | simper_df$Genus == "" | simper_df$Genus == "uncultured",
    paste0(substr(simper_df$ASV, 1, 12), "..."),
    simper_df$Genus
  )

  # Categorize each ASV
  simper_df$Category <- sapply(simper_df$ASV, function(asv) {
    if (asv %in% overlap_result$shared_asvs) {
      return("Shared")
    } else if (asv %in% overlap_result$unique_g1) {
      return(paste0(group1, "-only"))
    } else if (asv %in% overlap_result$unique_g2) {
      return(paste0(group2, "-only"))
    } else {
      return("Unknown")
    }
  })

  # Create display labels: "Genus (Family)"
  simper_df$Display_Label <- paste0(simper_df$Genus, " (", simper_df$Family, ")")

  # Make labels unique by appending ASV suffix when duplicates exist
  label_counts <- table(simper_df$Display_Label)
  duplicated_labels <- names(label_counts)[label_counts > 1]

  if (length(duplicated_labels) > 0) {
    for (dup_label in duplicated_labels) {
      dup_indices <- which(simper_df$Display_Label == dup_label)
      # Append short ASV identifier for duplicates
      for (i in seq_along(dup_indices)) {
        idx <- dup_indices[i]
        asv_suffix <- substr(simper_df$ASV[idx], nchar(simper_df$ASV[idx]) - 5, nchar(simper_df$ASV[idx]))
        simper_df$Display_Label[idx] <- paste0(simper_df$Display_Label[idx], " [", asv_suffix, "]")
      }
    }
  }

  # Set factor levels for Category (same as proportion function)
  simper_df$Category <- factor(simper_df$Category,
    levels = c(paste0(group2, "-only"), "Shared", paste0(group1, "-only"))
  )

  return(simper_df)
}

#' Plot ASV Category Stacked Bars
#'
#' Create Panel A: stacked bar chart of read proportions by ASV category
#'
#' @param proportion_data Data frame from calculate_asv_category_proportions()
#' @param group1 First group name
#' @param group2 Second group name
#' @param title Plot title (default "")
#' @return ggplot object
plot_asv_category_bars <- function(proportion_data, group1, group2, title = "") {
  # Define color palette
  color_palette <- c(
    "Shared" = "gray60",
    setNames("#0072B2", paste0(group1, "-only")), # Blue for group1
    setNames("#D55E00", paste0(group2, "-only")) # Red/orange for group2
  )

  p <- ggplot(proportion_data, aes(x = Group, y = Proportion, fill = Category)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    geom_text(aes(label = sprintf("%.1f%%", Proportion)),
      position = position_stack(vjust = 0.5),
      size = 3.5, color = "white", fontface = "bold"
    ) +
    scale_fill_manual(values = color_palette, name = "ASV Category") +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 105)) +
    labs(
      title = ifelse(title != "", title, "ASV Category Composition"),
      subtitle = "Proportion of reads from shared and unique ASVs",
      x = NULL,
      y = "Proportion of Reads (%)"
    ) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text = element_text(size = 10),
      plot.title = element_text(size = 11, face = "bold"),
      plot.subtitle = element_text(size = 9)
    )

  return(p)
}

#' Plot Top ASV Drivers
#'
#' Create Panel B: horizontal bar plot of top ASVs driving dissimilarity
#'
#' @param top_asv_data Data frame from extract_top_simper_asvs()
#' @param group1 First group name
#' @param group2 Second group name
#' @param title Plot title (default "")
#' @return ggplot object
plot_top_asv_drivers <- function(top_asv_data, group1, group2, title = "") {
  # Define same color palette as Panel A
  color_palette <- c(
    "Shared" = "gray60",
    setNames("#0072B2", paste0(group1, "-only")),
    setNames("#D55E00", paste0(group2, "-only"))
  )

  # Reverse order for plotting (top contributor at top)
  top_asv_data$Display_Label <- factor(top_asv_data$Display_Label,
    levels = rev(top_asv_data$Display_Label)
  )

  p <- ggplot(top_asv_data, aes(x = Contribution_Pct, y = Display_Label, fill = Category)) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = color_palette, name = "ASV Category") +
    scale_x_continuous(expand = c(0, 0)) +
    labs(
      title = ifelse(title != "", title, "Top ASVs Driving Dissimilarity"),
      subtitle = "From SIMPER analysis (Bray-Curtis)",
      x = "Contribution to Dissimilarity (%)",
      y = NULL
    ) +
    theme_minimal() +
    theme(
      legend.position = "none", # Legend inherited from Panel A
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(size = 10),
      plot.title = element_text(size = 11, face = "bold"),
      plot.subtitle = element_text(size = 9)
    )

  return(p)
}

#' Create ASV Two-Panel Figure
#'
#' Wrapper function orchestrating complete two-panel ASV visualization
#'
#' @param ps phyloseq object
#' @param simper_result SIMPER result object
#' @param comparison_name Name of comparison in SIMPER result
#' @param group_var Grouping variable name
#' @param group1 First group level
#' @param group2 Second group level
#' @param main_title Overall figure title (default "")
#' @param top_n Number of top ASVs to show (default 15)
#' @return patchwork combined figure
create_asv_twopanel_figure <- function(ps, simper_result, comparison_name,
                                       group_var, group1, group2,
                                       main_title = "", top_n = 15) {
  # Calculate ASV overlap
  cat("Calculating ASV overlap between", group1, "and", group2, "...\n")
  overlap_result <- calculate_asv_overlap_jaccard(ps, group_var, group1, group2)

  # Print summary
  cat("\nASV Overlap Summary:\n")
  cat("  Shared:", length(overlap_result$shared_asvs), "\n")
  cat(" ", group1, "-only:", length(overlap_result$unique_g1), "\n")
  cat(" ", group2, "-only:", length(overlap_result$unique_g2), "\n")
  cat("  Jaccard similarity:", round(overlap_result$jaccard, 3), "\n\n")

  # Calculate category proportions
  proportion_data <- calculate_asv_category_proportions(
    ps, overlap_result,
    group_var, group1, group2
  )

  # Extract top SIMPER ASVs
  top_asv_data <- extract_top_simper_asvs(
    simper_result, comparison_name, ps,
    overlap_result, group1, group2, top_n
  )

  cat("Extracted top", nrow(top_asv_data), "ASVs from SIMPER\n")

  # Create panels
  panel_a <- plot_asv_category_bars(proportion_data, group1, group2,
    title = "A. ASV Category Composition"
  )

  panel_b <- plot_top_asv_drivers(top_asv_data, group1, group2,
    title = paste0(
      "B. Top ", nrow(top_asv_data),
      " ASVs Driving Dissimilarity"
    )
  )

  # Combine with patchwork
  combined <- panel_a + panel_b +
    plot_layout(ncol = 2, widths = c(1, 2), guides = "collect") +
    plot_annotation(
      title = main_title,
      theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
    ) &
    theme(legend.position = "bottom")

  return(combined)
}


# ===== CANONICAL SITE / REGION / FAMILY UTILITIES =====
# Small utilities that were previously re-defined inline (and inconsistently)
# across the step-07 analysis Rmds. Defined once here so every document shares
# one implementation.

#' Assign North/South region from a locality vector
#'
#' North = Mengono / Iboundji creeks; South = everything else. Robust to the
#' "Mengono" vs "Mengono Creek" naming variants.
#'
#' @param locality Character vector of locality names
#' @return factor with levels c("North", "South")
assign_region <- function(locality) {
  north <- c("Mengono Creek", "Iboundji Creek", "Mengono", "Iboundji")
  factor(ifelse(locality %in% north, "North", "South"),
    levels = c("North", "South")
  )
}


#' Add a Region factor column to a phyloseq object's sample_data
#'
#' @param ps phyloseq object (must have a Locality_Name sample variable)
#' @return phyloseq object with sample_data()$Region set (see assign_region)
add_region_variable <- function(ps) {
  meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE)
  meta$Region <- assign_region(meta$Locality_Name)
  sample_data(ps) <- sample_data(meta)
  ps
}


#' Normalise locality/site strings so fish map to environmental data reliably
#'
#' Strips a trailing " Creek", folds the "Apassa" spelling variant to "Ipassa",
#' and returns title case.
#'
#' @param x Character vector of locality/site names
#' @return Character vector of normalised site keys
normalize_locality <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("\\s*Creek$", "", x, ignore.case = TRUE)
  x <- gsub("^Apassa$", "Ipassa", x, ignore.case = TRUE)
  tools::toTitleCase(tolower(x))
}


#' Collapse a phyloseq object to a samples x Family count matrix
#'
#' tax_glom to Family (dropping ASVs with no Family assignment), clean the
#' family names, drop unassigned/empty columns, and merge any duplicate family
#' columns created by name cleaning. Uses NArm = TRUE to match the family-level
#' beta-diversity convention (note aggregate_to_family() uses NArm = FALSE for
#' composition plots, so this does its own tax_glom rather than reuse it).
#'
#' @param ps phyloseq object (tax_table must have a "Family" rank)
#' @return numeric matrix, samples in rows, cleaned family names in columns
family_count_matrix <- function(ps) {
  psf <- tryCatch(tax_glom(ps, taxrank = "Family", NArm = TRUE),
    error = function(e) NULL
  )
  if (is.null(psf)) {
    stop("tax_glom to Family failed; check tax_table has a 'Family' rank.")
  }
  m <- as.matrix(otu_table(psf))
  if (taxa_are_rows(psf)) m <- t(m) # samples as rows
  tax <- as.data.frame(tax_table(psf))
  fam_names <- vapply(tax[colnames(m), "Family"], clean_family_name,
    character(1), USE.NAMES = FALSE
  )
  colnames(m) <- fam_names
  m <- m[, !is.na(colnames(m)) & colnames(m) != "", drop = FALSE]
  t(rowsum(t(m), group = colnames(m))) # merge cleaned-name duplicates
}
