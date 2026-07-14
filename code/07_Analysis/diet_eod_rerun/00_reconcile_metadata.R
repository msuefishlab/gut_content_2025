#!/usr/bin/env Rscript
# =============================================================================
# Stage 0.5 -- Canonical metadata reconciliation (analysis_plan_v2.md 0.5)
#
# Emits a single canonical, internally-consistent metadata table that every
# downstream stage consumes. Raw input files are LEFT UNTOUCHED; every
# correction is logged. Also inventories assigned prey taxa for plausibility
# review and reports the reference-database contamination check status.
#
# Key reconciliation decisions (all logged, all auditable):
#  * The analysis "region" is North/South, derived from creek identity via GPS
#    coordinates -- NOT the internally-contradictory BON/COB/MAK Region codes.
#  * Creek assignment: for the five CORE collection codes the site-coordinates
#    file is authoritative (it firmly ties 2019-001->Iboundji, 2019-002->Mengono,
#    2019-014/022->Bambomo, 2019-021->Ipassa, 2019-026->Bale). Rows whose recorded
#    Locality_Name disagrees with the coordinate authority are corrected + logged.
#    For all other codes the recorded creek name is trusted; residual code/name
#    ambiguities are flagged (ambiguous_creek = TRUE) for downstream sensitivity.
# =============================================================================

## ---- bootstrap ----
args <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
source(file.path(.here, "_helpers.R"))
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(readr)
                                library(qiime2R)})

STAGE <- "00_reconcile_metadata"
open_log(STAGE)
set.seed(RERUN_SEED)
rr_log(sprintf("seed = %d", RERUN_SEED))

## ---- read raw metadata (leave source untouched) ----
raw_path <- file.path(RERUN_ROOT, "input_data", "metadata",
                      "fish_id_metadata.eods.added.tsv")
rr_log(sprintf("reading raw metadata: %s", raw_path))
raw <- read_tsv(raw_path, show_col_types = FALSE) %>%
  filter(sampleid != "#q2:types")
rr_log(sprintf("raw fish rows: %d", nrow(raw)))

coord_path <- file.path(RERUN_ROOT, "input_data", "metadata",
                        "site_coordinates.csv")
coords <- read_csv(coord_path, show_col_types = FALSE)
rr_log("site coordinates:")
rr_print(coords[, c("Locality_Name", "Latitude", "Longitude",
                    "Source_Locality_Code")])

## ---- authoritative core code -> creek map (from coordinates file) ----
# 2019-022 shares Bambomo coordinates per the coordinates-file note.
coord_core_map <- c(
  "2019-002" = "Mengono Creek",
  "2019-001" = "Iboundji Creek",
  "2019-014" = "Bambomo Creek",
  "2019-022" = "Bambomo Creek",
  "2019-021" = "Ipassa Creek",
  "2019-026" = "Bale Creek"
)

## ---- derive canonical creek ----
name_creek <- canonical_creek(raw$Locality_Name)          # trusted field name
coord_creek <- unname(coord_core_map[raw$locality])        # NA if not a core code
canon_creek <- ifelse(!is.na(coord_creek), coord_creek, name_creek)

corrected <- !is.na(coord_creek) & (coord_creek != name_creek)
rr_log(sprintf("\nrows corrected by coordinate authority: %d", sum(corrected)))
if (any(corrected)) {
  corr_tbl <- data.frame(
    sampleid = raw$sampleid[corrected],
    locality = raw$locality[corrected],
    recorded_name = raw$Locality_Name[corrected],
    corrected_to = canon_creek[corrected],
    stringsAsFactors = FALSE)
  rr_print(corr_tbl)
  write_table(corr_tbl, STAGE, "creek_corrections.csv")
}

## ---- flag residual code/name ambiguity (same code, >1 creek name) ----
code_creek <- data.frame(locality = raw$locality, creek = canon_creek) %>%
  distinct() %>% count(locality, name = "n_creeks") %>% filter(n_creeks > 1)
ambiguous_codes <- code_creek$locality
ambiguous_creek <- raw$locality %in% ambiguous_codes
rr_log(sprintf("locality codes still mapping to >1 creek name: %d (%s)",
               length(ambiguous_codes),
               paste(ambiguous_codes, collapse = ", ")))
rr_log(sprintf("fish flagged ambiguous_creek = TRUE: %d", sum(ambiguous_creek)))

## ---- BON/COB/MAK region-code contradictions (report only) ----
region_code_conflicts <- raw %>%
  mutate(creek = canon_creek) %>%
  distinct(creek, Region) %>%
  count(creek, name = "n_region_codes") %>%
  filter(n_region_codes > 1)
rr_log("\ncreeks carrying >1 raw BON/COB/MAK Region code (why we use North/South):")
rr_print(region_code_conflicts)
write_table(as.data.frame(region_code_conflicts), STAGE,
            "raw_region_code_conflicts.csv")

## ---- assemble canonical table ----
canon <- tibble(
  sampleid      = raw$sampleid,
  Genus         = raw$Genus,
  Species       = raw$Species,
  locality      = raw$locality,
  creek         = canon_creek,
  Sex           = ifelse(trimws(raw$Sex) == "" | is.na(raw$Sex), NA,
                         trimws(raw$Sex)),
  body_size     = suppressWarnings(as.numeric(raw$SL)),
  Parasite      = suppressWarnings(as.integer(raw$Parasite)),
  Waveform_Type = raw$Waveform_Type,
  EOD_FILE      = raw$EOD_FILE,
  ambiguous_creek = ambiguous_creek,
  creek_corrected = corrected
) %>%
  left_join(CREEK_DESIGN, by = "creek") %>%
  mutate(
    region2 = ifelse(is.na(region2), NA_character_, region2),
    role    = ifelse(is.na(role), "other", role),
    is_pk   = Species == "Paramormyrops kingsleyae",
    pk_core = is_pk & creek %in% CORE_CREEKS
  )

## ---- verify P. kingsleyae per-creek monomorphism (spec 4.2 / I.2) ----
pk <- canon %>% filter(is_pk)
mono <- pk %>% count(creek, Waveform_Type) %>%
  group_by(creek) %>% summarize(n_morphs = n(), .groups = "drop")
rr_log("\nP. kingsleyae morphs per creek (must be 1 per creek => monomorphic):")
rr_print(pk %>% count(creek, Waveform_Type) %>%
           pivot_wider(names_from = Waveform_Type, values_from = n,
                       values_fill = 0))
all_mono <- all(mono$n_morphs == 1)
tag_finding(STAGE, "0.5-monomorphism",
            "verified-by-execution",
            sprintf("Every P. kingsleyae creek is monomorphic for waveform: %s",
                    all_mono))

## ---- the design cross-tabulation (governs everything; spec 4.2 / Part VI.4) ----
design_tab <- canon %>%
  filter(is_pk, role %in% c("core", "outlier")) %>%
  count(region2, creek, Waveform_Type, name = "n_fish") %>%
  arrange(region2, Waveform_Type)
rr_log("\n=== DESIGN CROSS-TABULATION (P. kingsleyae, creek x region x waveform) ===")
rr_print(design_tab)
write_table(as.data.frame(design_tab), STAGE, "design_crosstab.csv")

## ---- non-core / stray P. kingsleyae (documented, excluded from core contrast) ----
stray <- canon %>% filter(is_pk, !pk_core, role != "outlier")
rr_log(sprintf("\nnon-core / stray P. kingsleyae (excluded from core contrast): %d",
               nrow(stray)))
if (nrow(stray)) rr_print(stray %>% count(creek, Waveform_Type))

## ---- Stage 0.5 taxonomic-plausibility inventory (flag, do not patch) ----
rr_log("\n--- assigned-taxa inventory for biogeographic plausibility review ---")
tax_inv <- lapply(1:2, function(ps_n) {
  tx <- read_qza(.tax_path <- file.path(
    RERUN_ROOT, "output_data", "06_Generate_Output",
    sprintf("primerset%d_all_p985_taxa_filtd_ALL.qza", ps_n)))$data %>%
    parse_taxonomy()
  data.frame(primerset = ps_n,
             Order  = as.character(tx$Order),
             Family = clean_family_name(as.character(tx$Family)),
             stringsAsFactors = FALSE)
}) %>% bind_rows() %>%
  filter(!is.na(Family)) %>%
  count(primerset, Order, Family, name = "n_asvs") %>%
  arrange(primerset, desc(n_asvs))
write_table(tax_inv, STAGE, "assigned_taxa_for_review.csv")
rr_log(sprintf("assigned families inventoried: %d rows (see table for expert review)",
               nrow(tax_inv)))
tag_finding(STAGE, "0.5-taxa-plausibility", "inferred",
            paste("Assigned prey families inventoried to",
                  "assigned_taxa_for_review.csv; biogeographic plausibility",
                  "for Central African freshwaters needs expert sign-off."))

## ---- Stage 0.5 reference-database contamination check status ----
# The locally generated barcode reference library is built in step 04. The raw
# barcode FASTA is not among the 06-output artifacts this rerun consumes, so the
# near-identical-across-distant-orders scan cannot be executed from this branch's
# analysis inputs alone. Reported as a static-reading finding with a pointer.
refdb_dir <- file.path(RERUN_ROOT, "output_data", "04_Reference_Database")
tag_finding(STAGE, "0.5-refdb-contamination", "verified-by-static-reading",
            sprintf(paste("Reference-DB contamination scan not run here:",
                          "local-barcode FASTA lives in step 04 (%s), not in the",
                          "06 analysis inputs. Flagged for a dedicated step-04 audit."),
                    ifelse(dir.exists(refdb_dir), "present", "absent")))

## ---- write canonical metadata ----
write_tsv(canon, CANON_META_PATH)
rr_log(sprintf("\n[written] canonical metadata: %s (%d fish, %d cols)",
               CANON_META_PATH, nrow(canon), ncol(canon)))
tag_finding(STAGE, "0.5-canonical-meta", "verified-by-execution",
            sprintf("Canonical metadata written: %d fish; %d creek corrections; %d ambiguous.",
                    nrow(canon), sum(corrected), sum(ambiguous_creek)))

write_session_info(STAGE)
close_log()
