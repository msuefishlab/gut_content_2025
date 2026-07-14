# Mormyrid Gut Content Analysis Pipeline

Metabarcoding pipeline for analyzing COI (Cytochrome Oxidase I) sequences from fish gut contents using QIIME2 and a custom COInr reference database merged with Schmidt lab barcodes.

## Table of Contents

- [Pipeline Overview](#pipeline-overview)
- [Container Management](#container-management)
- [Pipeline Steps](#pipeline-steps)
- [Technical Specifications](#technical-specifications)
- [Data Organization](#data-organization)
- [Troubleshooting](#troubleshooting)

## Pipeline Overview

The analysis follows a sequential structure with numbered directories under `code/`:

1. **Filter and Denoise** - Load data, trim primers, run DADA2
2. **Merge Data** - Filter low-read samples, merge runs/primers
3. **Cluster Reads** - Cluster ASVs at 98.5% identity, collapse to fish-level
4. **Reference Database** - Build custom COInr + Schmidt database, train classifier
5. **Taxonomic Assignment** - Assign taxonomy with vsearch and naive Bayes
6. **Generate Output** - Filter, combine, host-filter, rarefy, export tables
7. **Analysis** - Diagnostics, ecological analyses, and manuscript figures

## Container Management

**IMPORTANT:** Singularity build commands must be run on HPCC, not locally.

### QIIME2 Container

```bash
cd images/
singularity build --remote qiime2.sif qiime2_mod.def
```

### R Container

```bash
docker build --platform linux/amd64 -t r4guts .
docker tag r4guts jasongallant/r4guts
docker push jasongallant/r4guts
singularity build r4guts.sif docker://jasongallant/r4guts:latest
```

### mkCOInr Container

```bash
docker build --platform linux/amd64 -t mkcoinr -f mkcoinr.Dockerfile .
docker tag mkcoinr jasongallant/mkcoinr
docker push jasongallant/mkcoinr
singularity build mkcoinr.sif docker://jasongallant/mkcoinr:latest
```

## Pipeline Steps

### 00_Phenotyping

Measures EOD (electric organ discharge) waveform shape from raw recordings — the
electric phenotype that the step-07 waveform–diet analyses relate to gut content.
This is a MATLAB pipeline run **locally** (not on the HPCC).

**What it does:**
- `EOD_Analysis.m` reads `input_data/metadata/fish_id_metadata.eods.added.tsv`,
  loads each fish's recording from `input_data/2019_EODs/`, and normalizes/averages
  its waveforms
- `PlotEODs.m` measures landmark features, writes a per-fish diagnostic PDF and the
  combined `measurement_data.csv` to `output_data/EOD_Plots/`

**How to run** (in MATLAB, from the repo root):
```matlab
EOD_Analysis   % build normalized_eods / averaged_eods
PlotEODs       % write PDFs + output_data/EOD_Plots/measurement_data.csv
```

### 01_Filter_And_Denoise

Processes raw Illumina paired-end sequencing data through quality filtering and denoising.

**What it does:**
- Loads raw FASTQ files into QIIME2 artifacts
- Trims primer sequences from paired-end reads
- Runs DADA2 denoising algorithm to identify ASVs
- Processes both `main_run` and `repeat_run` with `primerset1` and `primerset2`

**How to run:**
```bash
bash code/01_Filter_And_Denoise/01_load_data.sh
bash code/01_Filter_And_Denoise/02_trim_primers.sh
bash code/01_Filter_And_Denoise/03_inspect_trim.sh
bash code/01_Filter_And_Denoise/04_denoise.sh
bash code/01_Filter_And_Denoise/05_inspect_denoise.sh
```

All scripts submit SLURM jobs via `.sb` files. Check logs in `output_data/slurm_logs/`.

### 02_MergeData

Filters and merges denoised data across sequencing runs and primer sets.

**What it does:**
- Filters out samples below read count thresholds (`ps1_lo_thresh=1`, `ps2_lo_thresh=10` defined in `gut_contents.env`)
- Merges feature tables and representative sequences across `main_run` and `repeat_run`
- Produces a single merged table per primer set

**How to run:**
```bash
bash code/02_MergeData/01_remove_low_reads.sh
bash code/02_MergeData/02_merge_data.sh
```

### 03_Cluster_Reads

Clusters similar ASVs to reduce dataset complexity and collapses multiple PCR replicates to the fish level.

**What it does:**
- Clusters ASVs at 98.5% identity using QIIME2 vsearch de-novo clustering
- Collapses per-sample tables into per-fish tables by summing reads across replicates (grouped by `fish_id` from sample metadata)

**How to run:**
```bash
bash code/03_Cluster_Reads/01_run_cluster.sh
bash code/03_Cluster_Reads/02_collapse_to_fish.sh
```

### 04_Reference_Database

Creates a custom reference database for taxonomic assignment and trains a naive Bayes classifier.

**Key workflow:**
1. Download COInr database from Zenodo (2022-05-06 version)
2. Filter COInr to Metazoa at family level minimum using `select_taxa.pl`
3. Process Schmidt lab's 429 vouchered invertebrate barcodes from Gabon
4. Convert Schmidt barcodes to mkCOInr TSV format and add taxonomy IDs
5. Merge and dereplicate COInr + Schmidt sequences using `pool_and_dereplicate.pl`
6. Restrict to Leray primer amplicon region (280–345 bp) using `select_region.pl`
7. Format as QIIME2 artifact using `format_db.pl`
8. Train QIIME2 naive Bayes classifier

**How to run:**
```bash
# See code/04_Reference_Database/README.md for full step-by-step database build
bash code/04_Reference_Database/01_run_classifier_training.sh
```

See `code/04_Reference_Database/README.md` for the complete database construction workflow.

Uses mkCOInr Perl scripts extensively via Singularity container.

### 05_Taxanomic_Assignment

Assigns taxonomy to clustered ASVs using two complementary approaches.

**What it does:**
- **vsearch:** Exact/near-exact sequence matching for high-confidence assignments (80% identity, 94% coverage)
- **Naive Bayes classifier:** Probabilistic assignment for sequences that vsearch cannot confidently assign

**How to run:**
```bash
bash code/05_Taxanomic_Assignment/01_run_vsearch.sh
bash code/05_Taxanomic_Assignment/02_run_bayes_classifier.sh
```

### 06_Generate_Output

Selects the best taxonomy assignment per ASV, filters features, groups by fish, removes host reads, rarefies, and exports final tables.

**What it does:**
1. Exports vsearch and naive Bayes taxonomy results to TSV
2. Runs `filterVsearch_nbClassifier.R` to select the best assignment for each ASV (vsearch preferred where confident, naive Bayes otherwise)
3. Filters QIIME2 taxonomy and sequence artifacts to the selected feature IDs
4. Merges the vsearch and naive Bayes filtered taxonomy into a single combined artifact
5. Filters the clustered feature table to retained features
6. Groups samples by `fish_id` (summing reads across PCR replicates)
7. Removes host sequences (Chordata/Vertebrata/Actinopterygii/Craniata)
8. Generates rarefaction curves (500–8000 reads) to guide depth selection
9. Rarefies the host-filtered table (default 3000 reads — adjust based on `_NO_HOST.qzv`)
10. Generates QIIME2 taxa barplots (unrarefied and rarefied)

**How to run:**
```bash
bash code/06_Generate_Output/01_run_filter_and_combine.sh
bash code/06_Generate_Output/02_generate_output_host_filtered.sh
```

**Key outputs in `output_data/06_Generate_Output/`:**
- `{primer}_all_p985_taxa_filtd_ALL.qza` — combined taxonomy artifact
- `{primer}_all_p985_table_filtd_NO_HOST.qza` — host-filtered, fish-grouped feature table
- `{primer}_all_p985_table_filtd_NO_HOST.rarefied.qza` — rarefied prey-only table
- `{primer}_taxa_bar_plots_NO_HOST_no_rarefy.qzv` / `.rarefied.qzv` — QIIME2 visualizations

### 07_Analysis

Diagnostics and ecological analyses in a single flat directory. Files are numbered by run order: diagnostics (`01`–`05`) followed by ecological analyses (`06`–`11`).

#### Diagnostics (01–05)

Quality-check analyses run after step 06. Each is a **self-contained R Markdown
report** — knit it (RStudio "Knit" button, or `rmarkdown::render()`) and the HTML
lands in `output_data/07_Analysis/`, with CSV tables and PDF figures written to a
per-analysis subdirectory (`output_data/07_Analysis/<name>/{tables,figures}/`).
Unlike the ecological analyses, these do **not** source `core_setup.R`; they load
their own packages and read pipeline outputs directly. All run locally.

**01 — `01_sample_counts.Rmd`** — Sample counts (and per-sample read totals) at
each filtering stage, read straight from the QIIME2 feature tables via
`qiime2R::read_qza()` (no `h5py`/Python). For richer per-sample stats, upload the
`.qzv` files to https://view.qiime2.org.

**02 — `02_assignment_diagnostics.Rmd`** — Compares taxonomy assignment rates
between PS1 and PS2 primer sets, with diagnostic plots and tables.
Output: `output_data/07_Analysis/assignment_diagnostics/`

**03 — `03_filtering_loss_analysis.Rmd`** — Tracks read and feature loss at each
pipeline stage to identify where samples drop out. Also writes
`filtering_loss_analysis/tables/removed_asvs_full_list.csv`, which the BLAST
prep (05) consumes.

**04 — `04_local_barcode_contribution.Rmd`** — Quantifies the contribution of
Schmidt lab's local barcodes to taxonomy assignments.

**05 — BLAST unassigned** — BLASTs high-abundance unassigned ASVs against NCBI nt
to characterize what was not assigned (database gaps, non-target amplification,
novel diversity). The sequence prep and BLAST search **run on the HPCC**; only
the final analysis is a local, knittable report. See
`code/07_Analysis/05_BLAST_Unassigned_README.md` for full details.
```bash
# On HPCC — prep sequences and submit BLAST jobs (parallel submission recommended)
bash code/07_Analysis/05_blast_unassigned_asvs.sh 100 75
bash code/07_Analysis/05_blast_unassigned_parallel_submit.sh ps1
bash code/07_Analysis/05_blast_unassigned_parallel_submit.sh ps2
```
Then, once the cluster has produced `ps{1,2}_blast_summary.tsv`, knit
`code/07_Analysis/05_analyze_blast_results.Rmd` locally.

> **Note (2026 audit migration):** the QC reports above now live in
> `code/07_Analysis/diagnostics/` (the `05_*` BLAST block stays in root as a
> self-contained HPCC unit). Rarefaction moved into R (fixed seed, depth 3000);
> **run `Rscript code/07_Analysis/_reconcile_metadata.R` once before knitting.**

#### Ecological analyses (00–10, argument order)

Ecological analyses and manuscript figures using phyloseq, vegan, and ggplot2.
The numbered Rmds now follow **argument order** (the order `analysis_plan_v2.md`
runs), not write order. Each sources `core_setup.R`, which loads
`gut_analysis_2026_helpers.R` then `_models.R` (`00_metadata_summary.Rmd` is
self-contained). Render manually; outputs go to `output_data/07_Analysis/`.

| Script | Description |
|--------|-------------|
| `00_metadata_summary.Rmd` | Sample metadata summary tables (Word output; self-contained) |
| `01_rarefaction_sweep.Rmd` | Depth sweep (1500/3000/6000), dropout-by-axis (PS1 depth confounded with region), Good's/iNEXT coverage |
| `02_tracks.Rmd` | Two-track (ASV-floored / family) headline table, both primer sets |
| `03_community_baseline.Rmd` | Balé multi-species site: alpha/beta diversity, PERMANOVA (waveform nested in species) |
| `04_population_contrast.Rmd` | *P. kingsleyae* BP-vs-TP marginal PERMANOVA + betadisper + creek-level exact-permutation ceiling |
| `05_noise_floor.Rmd` | Same-fish self-comparison sequencing-noise floor (powers the Stage-6 null) |
| `06_eod_within_creek.Rmd` | **Direct test 1** — within-creek EOD→diet dbRDA (restricted permutations), variance guard, Mantel |
| `07_spatial.Rmd` | Geography rival: `adespatial::dbmem`-conditioned dbRDA + nearest-neighbor morph geometry |
| `08_enrichment.Rmd` | **Direct test 2** — cross-region enrichment reproducibility (two pre-specified floors; DESeq2 poscounts; SIMPER direction) |
| `09_genetics.Rmd` | Population-history rival (genetic distances absent → report & stop, no proxy) |
| `10_availability.Rmd` | Menu-precision gate, two-sided passive-sampling null + Chironomidae-excluded rerun, cross-site Chesson α, SIMPER + site-random `lmer` |
| `core_setup.R` | Loads QIIME2 data, builds rarefied+flat phyloseq subsets, enforces GATE 0.4; sourced by every analysis Rmd |
| `gut_analysis_2026_helpers.R` | Helpers: alpha diversity, SIMPER drill-downs, phylogeny/Balé matching, electivity math |
| `_models.R` | Ported audit infra: constants, output harness, in-R object builders, proportion/PA distances, marginal PERMANOVA, exact site-permutation test |
| `_reconcile_metadata.R` / `_availability_null.R` | Metadata preflight (Stage 0.5) / two-sided passive-null module |
| `diagnostics/` · `exploratory/` · `diet_eod_rerun/` | QC reports · RETIRE items (no manuscript claim) · frozen audit-rerun reference (READ-ONLY) |

## Technical Specifications

### Primer Sets

**Primerset 1 (ps1) - Mliniprobe primers:**
- Forward: `GGWACWGGWTGAACWGTWTAYCCYCC`
- Reverse: `TCDGGRTGNCCRAARAAYCA`
- Truncation: F=224, R=230

**Primerset 2 (ps2) - Leray primers:**
- Forward: `GCHCCHGAYATRGCHTTYCC`
- Reverse: `ARYATDGTRATDGCHCCDGC`
- Truncation: F=230, R=221

### Reference Database Composition

- **COInr (2022-05-06):** Filtered to Metazoa, minimum family-level taxonomy
- **Schmidt barcodes:** 429 vouchered invertebrate sequences from Gabon
- **Region:** Restricted to Leray primer amplicon (280–345 bp)
- **Format:** QIIME2 artifacts for classifier training

### SLURM Job Submission

Standard pattern for submitting jobs to HPCC:

```bash
sbatch --job-name <name> \
       --output ${root}/output_data/slurm_logs/<logfile> \
       --export=root=${root},var1=val1 \
       script.sb
```

- Shell scripts (`.sh`) iterate over runs/primers and submit batch jobs
- SLURM batch scripts (`.sb`) contain resource requirements and singularity commands
- Logs written to `output_data/slurm_logs/`

### Singularity Execution Patterns

**QIIME2 commands:**
```bash
singularity exec --bind $TMPDIR:/home/qiime2/q2cli $qiime_image \
  qiime <plugin> <action> [options]
```

**mkCOInr Perl scripts:**
```bash
singularity exec ${mkcoinr_image} \
  perl ${mkcoinr_path}/<script.pl> [options]
```

**R scripts (local or HPCC):**
```bash
singularity exec ${rimage} Rscript <script.R> [args]
# or locally:
Rscript <script.R> [args]
```

### Resource Requirements

- **DADA2 denoising:** 256GB RAM
- **Classifier training:** 500GB RAM
- **Standard jobs:** 64–128GB RAM
- **Clustering/collapse:** 12GB RAM
- **Analysis scripts (07):** Run locally, no HPCC required

## Data Organization

```
gut_content_2025/
├── gut_contents.env                 # Environment variables (sourced by all scripts)
├── input_data/
│   ├── 01_Filter_And_Denoise/       # Raw FASTQ files
│   ├── 04_Reference_Database/       # COInr, Schmidt barcodes, taxa whitelist
│   └── metadata/                    # Sample metadata
│       ├── wholestudy_metadata.xlsx
│       ├── fish_id_metadata.tsv     # Fish-level metadata
│       ├── primerset1_metadata_final.tsv
│       ├── primerset2_metadata_final.tsv
│       ├── primerset1_sample_to_fish.tsv  # Maps PCR samples to fish IDs
│       └── primerset2_sample_to_fish.tsv
├── output_data/
│   ├── 01_Filter_And_Denoise/       # QIIME2 artifacts from denoising
│   ├── 02_Merge_Data/               # Merged feature tables
│   ├── 03_Clustered_Data/           # Clustered and fish-collapsed ASVs
│   ├── 04_Reference_Database/       # Trained classifiers
│   ├── 05_Taxanomic_Assignment/     # Taxonomy tables (vsearch + naive Bayes)
│   ├── 06_Generate_Output/          # Final filtered, rarefied tables for R
│   ├── 07_Analysis/                 # Diagnostic reports and analysis outputs
│   └── slurm_logs/                  # SLURM job logs
├── code/                            # Pipeline scripts (01–07)
└── images/                          # Container definitions (Dockerfiles, .def files)
```

## Troubleshooting

### Job Failures

Check SLURM logs in `output_data/slurm_logs/` for error messages.

### Container Issues

- Verify container paths in `gut_contents.env` are correct
- Ensure containers built successfully (check `.sif` file exists)
- Remember: Singularity builds must run on HPCC, not locally

### Memory Errors

- DADA2 requires 256GB RAM
- Classifier training requires 500GB RAM
- Adjust SLURM memory requests in `.sb` files if needed

### Rarefaction Depth

- Check `{primer}_all_p985_table_filtd_NO_HOST.qzv` at https://view.qiime2.org after step 06
- Adjust `--p-sampling-depth` in `code/06_Generate_Output/02_generate_output_host_filtered.sh` to a depth that retains most samples with adequate coverage

### mkCOInr Errors

- Scripts expect specific TSV formats
- Check intermediate outputs for formatting issues
- Verify taxonomy strings follow expected hierarchy

### Missing Samples

- Check read count filtering thresholds (`ps1_lo_thresh`, `ps2_lo_thresh`) in `gut_contents.env`
- Review filtering logs in step 02_MergeData
- Verify sample metadata matches SampleIDs in QIIME2 artifacts
- Run the `07_Analysis` diagnostic scripts (`01`–`05`) to trace where samples are lost

### BLAST Issues

- Verify HPCC BLAST database path: `ls /mnt/research/common-data/Bio/blastdb/v5/nt*`
- See `code/07_Analysis/05_BLAST_Unassigned_README.md` for full troubleshooting

## Environment Setup

All scripts source `gut_contents.env` which defines critical variables:

```bash
source ${root}/gut_contents.env
```

This file contains:
- Container paths
- Primer sequences and truncation lengths
- Read count thresholds
- Run and primer set definitions
