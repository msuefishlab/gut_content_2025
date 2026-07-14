# CLAUDE.md

## Project Overview

Metabarcoding gut content analysis pipeline for mormyrid fish, using QIIME2 for
COI amplicon processing against a custom COInr + Schmidt-lab reference database.
Downstream ecological analysis (step 07) is done in R, and includes the "electric
color" / waveform–diet framework. A separate parasite-identification track
(step 09) assembles and annotates the multipartite mitochondrial genome and rRNA
locus of an endoparasitic nematode (identified as *Eustrongylides* sp.,
Dioctophymatidae) from Oxford Nanopore reads, using *Dioctophyme renale* as a
reference.

## Critical Constraints

- **Singularity builds MUST run on HPCC, not locally**
- All HPCC scripts source `gut_contents.env` at start: `source ${root}/gut_contents.env`
- Pipeline follows numbered directories under `code/` (01–07, 09)
- Don't render Rmd files — let me do it manually.

## Environment Variables (gut_contents.env)

- `root`: Repository root (`git rev-parse --show-toplevel`)
- `qiime_image`: ${root}/images/qiime2.sif
- `rimage`: ${root}/images/r4guts.sif
- `mkcoinr_image`: ${root}/images/mkcoinr.sif
- `mkcoinr_path`: /opt/mkCOInr/scripts/
- `runs`: sequencing runs (`main_run`, `repeat_run`)
- `primers`: primer sets (`primerset1`, `primerset2`); per-set sequences and DADA2
  truncation lengths (`ps1_trunc`, `ps2_trunc`) and low-read thresholds are also defined here

## Execution Patterns

**QIIME2:**

```bash
singularity exec --bind $TMPDIR:/home/qiime2/q2cli $qiime_image qiime <plugin> <action> [options]
```

**mkCOInr:**

```bash
singularity exec ${mkcoinr_image} perl ${mkcoinr_path}/<script.pl> [options]
```

**SLURM submission:**

```bash
sbatch --job-name <name> --output ${root}/output_data/slurm_logs/<logfile> --export=root=${root},var1=val1 script.sb
```

## Directory Structure

- `input_data/`: Raw data, metadata, reference sequences
- `output_data/`: Pipeline outputs (01–06 subdirectories, `EOD_Plots/`, `slurm_logs/`)
- `code/`: Analysis scripts by pipeline step (numbered `NN_Name/`)
- `images/`: Container definitions (`qiime2_mod.def`, `Dockerfile`, `mkcoinr.Dockerfile`, `runr4guts.sh`)
- Logs: `output_data/slurm_logs/`

Within each step, driver shell scripts are numbered (`01_*.sh`, `02_*.sh`) and
call SLURM batch files (`*.sb`) for HPCC execution.

## Pipeline Steps

| Step | Directory | Purpose |
|------|-----------|---------|
| 00 | `00_Phenotyping/` | EOD waveform measurement from raw recordings (MATLAB) |
| 01 | `01_Filter_And_Denoise/` | Load data, trim primers, DADA2 denoise (per run × primer set) |
| 02 | `02_MergeData/` | Remove low-read samples, merge runs/primer sets |
| 03 | `03_Cluster_Reads/` | Cluster ASVs (98.5% identity), collapse to fish-level |
| 04 | `04_Reference_Database/` | Build custom COInr + Schmidt DB, train naive Bayes classifier |
| 05 | `05_Taxanomic_Assignment/` | Assign taxonomy via vsearch and naive Bayes classifier |
| 06 | `06_Generate_Output/` | Filter/combine, host-filter, export feature tables |
| 07 | `07_Analysis/` | R/Rmd diagnostics, ecological analyses, and manuscript figures |
| 09 | `09_Parasite_ID/` | Nematode parasite ID + mitochondrial/rRNA assembly (ONT) |

There is no step 08 directory; the EOD "electric color" analysis is now part of
step 07 (see the P. kingsleyae waveform–diet Rmds). `EOD_Plots/` outputs live
under `output_data/`.

## Step 00: Phenotyping

MATLAB pipeline that measures EOD waveform shape from raw recordings, producing
the per-fish PDFs and the `measurement_data.csv` that the step-07 waveform–diet
Rmds consume. Run locally (MATLAB), not on the HPCC.

- **`EOD_Analysis.m`** — driver 1: reads `input_data/metadata/fish_id_metadata.eods.added.tsv`,
  loads each fish's recording from `input_data/2019_EODs/`, normalizes/averages waveforms
- **`PlotEODs.m`** — driver 2: measures landmarks, writes per-fish PDFs and
  `measurement_data.csv` to `output_data/EOD_Plots/`
- Supporting functions: `ReadEODFileWithConversionto2019.m` → `decodewavetex_updated.m`;
  `standard_eod_measurement.m` → `ddteod.m`, `eod_start_end.m`; plus `areashade.m`,
  `power_spectrum_eod.m`

## Step 06: Generate Output

- **`01_run_filter_and_combine.sh`** — filter and combine vsearch + naive Bayes assignments
- **`02_generate_output_host_filtered.sh`** — produce host-filtered (NO_HOST) tables
- **`filterVsearch_nbClassifier.R`** — R logic merging the two classifiers
- `deprecated/` — retired summary/barplot scripts

## Step 07: Analysis

**2026 audit migration:** the audit rerun of `analysis_plan_v2.md` (formerly
`diet_eod_rerun/`, kept READ-ONLY as reference) was lifted into the manuscript
pipeline. Rarefaction now happens **in R** at a fixed seed (`RERUN_SEED=20260711`,
depth 3000) from the non-rarefied `..._NO_HOST.qza` — the upstream `.rarefied.qza`
is no longer consumed. The ecological Rmds are **renumbered to argument order**
(the order `analysis_plan_v2` runs, not the order they were written), diagnostics
moved to `diagnostics/`, and analyses the audit invalidated moved to `exploratory/`
(code survives, **no manuscript claim**). **Run the metadata preflight once before
knitting anything:** `Rscript code/07_Analysis/_reconcile_metadata.R` (writes
`output_data/07_Analysis/canonical_metadata.tsv`).

**Shared infrastructure** (sourced via `core_setup.R`, which sources the other two):
- `core_setup.R` — loads QIIME2 data, builds rarefied+flat phyloseq subsets,
  enforces **HARD GATE 0.4** (objects must be flat at 3000), sets global options.
- `gut_analysis_2026_helpers.R` — data-loading + analysis helpers (SIMPER drill-downs,
  alpha tests, phylogeny/Balé matching, electivity math).
- `_models.R` — ported audit infra: constants, logging/audit harness (`stage_dir`/
  `write_table`/`tag_finding`), in-R object builders (`build_ps_raw`/`rarefy_to`/
  `family_glom`/`track_A_filter`), proportion/PA distances (`diet_dist`), marginal
  PERMANOVA, betadisper, and the creek-level `exact_site_perm_test`.
- `_reconcile_metadata.R` — Stage 0.5 preflight (canonical metadata + region2).
- `_availability_null.R` — the two-sided passive-sampling null (§5B fix).

**Ecological analyses, in argument order** (source only `core_setup.R`; knit
`output: html_document`; adopt the `write_table`/`tag_finding` harness under
`output_data/07_Analysis/<name>/`):
- `00_metadata_summary.Rmd` — sample metadata summary (self-contained; Word)
- `01_rarefaction_sweep.Rmd` — depth sweep (1500/3000/6000), **dropout-by-axis** (PS1 depth confounded with region), Good's/iNEXT coverage
- `02_tracks.Rmd` — two-track (ASV-floored / family) headline table, both primer sets
- `03_community_baseline.Rmd` — Balé multi-species site (waveform nested in species)
- `04_population_contrast.Rmd` — PK BP-vs-TP marginal PERMANOVA + **creek-level exact ceiling**
- `05_noise_floor.Rmd` — same-fish self-comparison sequencing-noise floor
- `06_eod_within_creek.Rmd` — **DIRECT TEST 1**: within-creek EOD→diet dbRDA (restricted perms)
- `07_spatial.Rmd` — geography rival: `adespatial::dbmem`-conditioned dbRDA + nearest-neighbor geometry
- `08_enrichment.Rmd` — **DIRECT TEST 2**: cross-region enrichment reproducibility (two pre-specified floors; DESeq2 poscounts)
- `09_genetics.Rmd` — population-history rival (genetic distances absent → report & stop)
- `10_availability.Rmd` — menu-precision gate, **two-sided passive-sampling null (§5B) + Chironomidae-excluded rerun**, cross-site Chesson α; SIMPER + site-random `lmer` (on Chesson α)

**`diagnostics/`** — self-contained knittable HTML QC reports (write to
`output_data/07_Analysis/<name>/{tables,figures}/`): `01_sample_counts.Rmd` (depth
3000), `02_assignment_diagnostics.Rmd`, `03_filtering_loss_analysis.Rmd` (writes
`removed_asvs_full_list.csv`), `04_local_barcode_contribution.Rmd`.

**BLAST block** (kept in root as a self-contained HPCC unit — not renamed):
`05_analyze_blast_results.Rmd` + `05_blast_unassigned_asvs.sh` /
`..._parallel_submit.sh` / `..._run_all.sh` / `..._submit.sb` / `..._array.sb`
(SLURM + NCBI nt), producing the `ps{1,2}_blast_summary.tsv` the Rmd reads. See
`05_BLAST_Unassigned_README.md`.

**`exploratory/`** — RETIRE items (code kept, **no manuscript claim**, banner + not
knitted): `varpart_bale.R`, `varpart_pk.R` (balanced-design orthogonality, not
deconfounding), `09_within_region_creek_contrast.R` (aliased with creek by
construction), `fair_baseline_reconciliation.R` (post-hoc forking path).

**`diet_eod_rerun/`** — the frozen audit rerun, kept READ-ONLY as the reference
implementation (carries its own documented defects; the §5B fixes live in
`10_availability.Rmd`, not here).

## Step 09: Parasite Identification

Assembles the parasite's mitochondrial minichromosomes and rRNA locus from ONT
reads and prepares NCBI submissions. Note: *D. renale*-type mitochondria are
multipartite — 11 single-gene circular minichromosomes (ATP6, COX1–3, CYTB,
NAD1–6) with massively expanded non-coding regions (assemblies 4–22 kb vs
published ~3.8–4.6 kb). Specimen identified as *Eustrongylides* sp.

Scripts in `code/09_Parasite_ID/`:

- **`recall_bases.sh`** — convert fast5→pod5 and basecall with Dorado
- **`identify_worm_sequences.sh`** — screen ONT reads for informative sequences: Barrnap (rRNA), minimap2 vs BOLD Nematoda (COI), BLASTn vs NCBI (local or remote)
- **`parasite_assembly_pipeline.sh`** — unified recruitment → per-gene assembly → annotation pipeline (supersedes the split scripts below)
- **`dioctophyme_mt_pipeline.sh`** — recruit mitochondrial reads (DIAMOND blastx, gencode 5), assemble per-minichromosome (Flye), validate integrity (copy number, window self-alignment, NCR internal-repeat) with minimap2
- **`mitos2_annotate.sh`** — annotate minichromosomes with MITOS2 (invertebrate genetic code 5, RefSeq89 Metazoa)
- **`parasite_rrna_annotation.sh`** — annotate the assembled rRNA repeat unit (18S–ITS1–5.8S–ITS2–28S)
- **`align_cox1_locus.sh`** — align reads + *Eustrongylides* references to the COX1 locus to diagnose the 13 bp inter-exon gap
- **`mask_cox1_artifact.py`** — mask a COX1 assembly artifact
- **`prepare_genbank_submission.sh`** — build GenBank submission (FASTA, source modifiers, feature table)
- **`prepare_bankit_submission.sh`** — build NCBI BankIt submission files (mtDNA_01–10)
- **`updated_methods.txt`** — current manuscript methods/results text for the parasite work

Outputs (under `output_data/09_Parasite_ID/` when generated):
- `mt_assemblies/` — Flye assemblies per gene (mtDNA_01–11)
- `mt_annotations/` — MITOS2 GFF/BED/FASTA (mtDNA_01–10; mtDNA_11/NAD6 failed to assemble)
- `mt_reads_by_gene/` — per-gene recruited ONT reads
- `validation/` — gene copy-number and concatemerization checks

## Quick Reference

- Pipeline entry: `bash code/01_Filter_And_Denoise/01_load_data.sh`
- Detailed documentation: See README.md
