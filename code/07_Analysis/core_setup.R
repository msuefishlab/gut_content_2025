# ============================================================================
# CORE SETUP FOR MORMYRID GUT CONTENT ANALYSIS
# ============================================================================
#
# This file contains shared infrastructure for all level-specific analysis
# documents. It loads data, creates subsets, and defines global settings.
#
# USAGE: Source this file at the beginning of each level-specific Rmd:
#   source(file.path(root, "code/07_Analysis/core_setup.R"))
#
# ============================================================================

# Load required libraries
library(tidyverse)      # Data manipulation and visualization
library(qiime2R)        # QIIME2 data import
library(phyloseq)       # Microbiome analysis framework
library(microbiome)     # Microbiome utilities
library(vegan)          # Ecological statistics
library(pairwiseAdonis) # Pairwise PERMANOVA tests
library(spaa)           # Diet overlap indices
library(patchwork)      # Multi-panel figures
library(knitr)          # Table formatting
library(kableExtra)     # Enhanced tables
library(ape)            # Phylogenetic analysis
library(effsize)        # Effect size calculations
library(stringdist)     # String distance calculations for fuzzy matching
library(pheatmap)

# Set seed for reproducibility
set.seed(123)

# Set root path
root <- rprojroot::find_root(".git/index")

# Source helper functions
source(file.path(root, "code/07_Analysis/gut_analysis_2026_helpers.R"))

# Ported audit-rerun infrastructure: constants, logging/audit harness, deduped
# vectorized math, fresh object builders (in-R rarefaction), proportion/PA
# distances, marginal PERMANOVA, betadisper, and the creek-level exact test.
# Sourced AFTER helpers so its deduped definitions (clean_family_name etc.) win.
source(file.path(root, "code/07_Analysis/_models.R"))

# ============================================================================
# COLOR PALETTES (colorblind-friendly)
# ============================================================================

# Waveform colors
bp_color <- "#0072B2"      # Blue for BP
tp_color <- "#D55E00"      # Orange for TP

# Region colors
north_color <- "#009E73"   # Green for North
south_color <- "#CC79A7"   # Purple for South

# Primer set colors
ps1_color <- "#E69F00"     # Orange
ps2_color <- "#56B4E9"     # Sky blue

# Selectivity colors
preference_color <- "#D55E00"   # Orange
neutral_color <- "#F0E442"      # Yellow
avoidance_color <- "#0072B2"    # Blue

# ============================================================================
# GLOBAL GGPLOT2 THEME
# ============================================================================

# Set global ggplot2 theme with sans-serif font and publication-quality sizes
theme_set(theme_minimal(base_size = 12, base_family = "sans"))
theme_update(
  axis.title = element_text(size = 14, face = "bold"),
  axis.text = element_text(size = 12),
  legend.title = element_text(size = 12, face = "bold"),
  legend.text = element_text(size = 11),
  strip.text = element_text(size = 12, face = "bold"),
  plot.title = element_text(size = 14, face = "bold")
)

# ============================================================================
# DATA LOADING
# ============================================================================

cat("=== LOADING PRIMER SET DATA ===\n\n")

# Load both primer sets with host filtering
ps1 <- load_primerset_data(1, use_no_host = TRUE)
ps2 <- load_primerset_data(2, use_no_host = TRUE)

cat("\n=== INITIAL DATASET SUMMARY ===\n")
cat("Primer Set 1:", nsamples(ps1), "samples,", ntaxa(ps1), "ASVs\n")
cat("Primer Set 2:", nsamples(ps2), "samples,", ntaxa(ps2), "ASVs\n")

# Filter out samples with NA waveform type
cat("\n=== FILTERING NA WAVEFORMS ===\n")
n_na_ps1 <- sum(is.na(sample_data(ps1)$Waveform_Type))
n_na_ps2 <- sum(is.na(sample_data(ps2)$Waveform_Type))
cat("Removing samples with NA Waveform_Type:\n")
cat("  PS1:", n_na_ps1, "samples\n")
cat("  PS2:", n_na_ps2, "samples\n")

ps1 <- subset_samples(ps1, !is.na(Waveform_Type))
ps2 <- subset_samples(ps2, !is.na(Waveform_Type))

cat("\nAfter filtering:\n")
cat("Primer Set 1:", nsamples(ps1), "samples,", ntaxa(ps1), "ASVs\n")
cat("Primer Set 2:", nsamples(ps2), "samples,", ntaxa(ps2), "ASVs\n")

# Check rarefaction depths
cat("\nRarefaction depths:\n")
cat("  PS1:", unique(sample_sums(ps1)), "\n")
cat("  PS2:", unique(sample_sums(ps2)), "\n")

# ---- HARD GATE 0.4 (analysis_plan_v2 Stage 0.4) ----------------------------
# The shared object must be perfectly flat: table(sample_sums()) is a single
# value. This is safe here because the shared object is rarefied in-R and NOT
# taxon-filtered (the Track A floor is a per-analysis choice, never a mutation
# of the shared object). Any method assuming equal library sizes (e.g. DESeq2
# with sizeFactors = 1) is silently invalid otherwise.
.gate_ok <- function(ps) length(unique(sample_sums(ps))) == 1L &&
  unique(sample_sums(ps))[1] == ANALYSIS_DEPTH
if (!(.gate_ok(ps1) && .gate_ok(ps2))) {
  stop(sprintf("GATE 0.4 FAILED: objects not flat at depth %d (PS1 sums: %s; PS2 sums: %s)",
               ANALYSIS_DEPTH,
               paste(unique(sample_sums(ps1)), collapse = ","),
               paste(unique(sample_sums(ps2)), collapse = ",")))
}
cat("  GATE 0.4 PASSED: both objects flat at", ANALYSIS_DEPTH, "\n")

# Initialize global color palette for consistent family colors across all plots
cat("\n=== CREATING GLOBAL COLOR PALETTE ===\n")
GLOBAL_FAMILY_COLORS <- create_global_family_palette(ps1, ps2, min_families = 50)
cat("Created color palette for", length(GLOBAL_FAMILY_COLORS) - 1, "families + Other\n")

# ============================================================================
# SAMPLE MATCHING AND METADATA PREPARATION
# ============================================================================

cat("\n=== SAMPLE OVERLAP ===\n")

# Get sample names for both primer sets
ps1_samples <- sample_data(ps1)$Sample_Name
ps2_samples <- sample_data(ps2)$Sample_Name

# Find shared samples
shared_samples <- intersect(ps1_samples, ps2_samples)

cat("PS1 total samples:", length(ps1_samples), "\n")
cat("PS2 total samples:", length(ps2_samples), "\n")
cat("Shared samples:", length(shared_samples), "\n")
cat("Overlap proportion:",
    round(length(shared_samples) / length(union(ps1_samples, ps2_samples)), 3), "\n")

# Extract metadata (will be same for both after matching)
meta_all <- data.frame(sample_data(ps1), stringsAsFactors = FALSE)

# Create species-level scientific names
meta_all$Species <- clean_species_name(meta_all$Species)

# ============================================================================
# CREATE ANALYTICAL SUBSETS
# ============================================================================

cat("\n=== CREATING ANALYTICAL SUBSETS ===\n\n")

# LEVEL 1: Balé Creek only (9 species)
# MIGRATION: subsets are NO LONGER taxon-filtered here. The Track A ASV floor
# (>=2 samples & >=10 reads) is now a per-analysis modeling choice via
# track_A_filter(); the shared object stays unfiltered and flat (Stage 2/0.4).
ps1_bale <- subset_samples(ps1, Locality_Name == "Bale Creek")
ps2_bale <- subset_samples(ps2, Locality_Name == "Bale Creek")

cat("LEVEL 1 - Balé Creek:\n")
cat("  PS1:", nsamples(ps1_bale), "samples,", ntaxa(ps1_bale), "ASVs\n")
cat("  PS2:", nsamples(ps2_bale), "samples,", ntaxa(ps2_bale), "ASVs\n")

# LEVEL 2: All mormyrids (BP vs TP globally)
ps1_all_mormyrids <- ps1
ps2_all_mormyrids <- ps2

cat("\nLEVEL 2 - All Mormyrids (BP vs TP):\n")
cat("  PS1:", nsamples(ps1_all_mormyrids), "samples\n")
cat("  PS2:", nsamples(ps2_all_mormyrids), "samples\n")

waveform_counts <- table(sample_data(ps1)$Waveform_Type)
cat("  BP samples:", waveform_counts["BP"], "\n")
cat("  TP samples:", waveform_counts["TP"], "\n")

# LEVEL 3 & 4: P. kingsleyae only (unfiltered; apply track_A_filter() per analysis)
ps1_pk <- subset_samples(ps1, Species == "Paramormyrops kingsleyae")
ps2_pk <- subset_samples(ps2, Species == "Paramormyrops kingsleyae")

cat("\nLEVEL 3/4 - P. kingsleyae:\n")
cat("  PS1:", nsamples(ps1_pk), "samples,", ntaxa(ps1_pk), "ASVs\n")
cat("  PS2:", nsamples(ps2_pk), "samples,", ntaxa(ps2_pk), "ASVs\n")

# Check P. kingsleyae sampling design
pk_meta <- data.frame(sample_data(ps1_pk))
pk_design <- pk_meta %>%
  group_by(Locality_Name, Waveform_Type) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = Waveform_Type, values_from = n, values_fill = list(n = 0))

cat("\nP. kingsleyae sampling design:\n")
print(pk_design)

# ============================================================================
# LOAD PHYLOGENETIC DATA
# ============================================================================

cat("\n=== LOADING PHYLOGENETIC DATA ===\n\n")

# Load phylogenetic tree
tree_file <- file.path(root, "input_data/ssAll_iqtree_timtree.tree")

if (file.exists(tree_file)) {
  # Read tree - NEXUS format may create multiple trees, extract the real one
  phylo_tree_raw <- read.tree(tree_file)

  # If multiPhylo object, extract the second tree (the actual phylogeny)
  if (inherits(phylo_tree_raw, "multiPhylo")) {
    phylo_tree <- phylo_tree_raw[[2]]
    cat("Note: NEXUS file contained", length(phylo_tree_raw),
        "trees, extracted tree 2\n\n")
  } else {
    phylo_tree <- phylo_tree_raw
  }

  cat("Phylogenetic tree loaded:\n")
  cat("  Tips:", length(phylo_tree$tip.label), "\n")
  cat("  Tree type:", ifelse(is.ultrametric(phylo_tree), "Ultrametric",
                              "Non-ultrametric"), "\n")

  # Create cophenetic distance matrix
  phylo_dist <- cophenetic(phylo_tree)

  cat("\nPhylogenetic distances computed\n")
  cat("  Dimensions:", dim(phylo_dist)[1], "x", dim(phylo_dist)[2], "\n")

  # Fuzzy match Balé species to phylogeny
  match_results <- match_bale_species_to_phylogeny(ps1_bale, phylo_tree)

  cat("\nBalé Creek species matching:\n")
  cat("  Successfully matched:", match_results$n_matched, "/", match_results$n_species, "\n\n")

  # Extract matched tips for downstream use
  matched_tips <- match_results$matched_species
  if (length(matched_tips) > 0) {
    phylo_dist_bale <- phylo_dist[matched_tips, matched_tips]
  }

} else {
  cat("WARNING: Phylogenetic tree file not found at:\n")
  cat("  ", tree_file, "\n")
  phylo_tree <- NULL
  phylo_dist <- NULL
}

cat("\n=== CORE SETUP COMPLETE ===\n\n")
