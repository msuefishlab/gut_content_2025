# Diet & EOD-waveform audit rerun

A self-contained, audit-oriented reimplementation of the *Paramormyrops
kingsleyae* diet-vs-EOD analysis, executed strictly from `analysis_plan_v2.md`
(repository root). It **does not** inherit any threshold, depth, or filtering
choice from `core_setup.R`; it builds its objects fresh from the pre-rarefaction,
host-filtered per-fish tables and re-derives every decision under the plan's
Part V rules.

## How to run

```bash
Rscript code/07_Analysis/diet_eod_rerun/run_all.R
```

Runs the whole pipeline in order as independent Rscript processes. The build stage
enforces a **hard gate (0.4)**: if the rarefied objects are not flat, the plan
halts. Individual stages are also runnable on their own, e.g.

```bash
Rscript code/07_Analysis/diet_eod_rerun/04_population_contrast.R
```

Then knit the report manually (do **not** auto-render):
`99_synthesis.Rmd` → `output_data/07_Analysis/diet_eod_rerun/`.

### Requirements
Local R (not Singularity) with: qiime2R, phyloseq, vegan, iNEXT, adespatial,
DESeq2, microbiome, ape, permute, tidyverse. `iNEXT` and `adespatial` were
installed for this rerun; the rest are already present.

## Files

| File | Role |
|------|------|
| `_helpers.R` | results-dir + logging infra, threshold-free math (Chesson α, Ivlev, Good's), design constants |
| `_setup.R` | fresh object builder (non-rarefied NO_HOST → rarefy → tracks), PK-core model builder |
| `_models.R` | distances, marginal PERMANOVA, betadisper, **exact site-permutation** |
| `00_reconcile_metadata.R` | Stage 0.5 canonical metadata cleaning (logged; raw files untouched) |
| `00_build_and_audit.R` | Stage 0 order-of-ops + **GATE 0.4** flat-depth check |
| `01_rarefaction_sweep.R` | Stage 1 three-depth sweep, dropout composition, iNEXT/Good's coverage |
| `02_tracks.R` | Stage 2 Track A (ASV, floor) + Track B (family) headline table |
| `03_community_baseline.R` | Stage 3 Bale multi-species (confound-free species contrast) |
| `04_population_contrast.R` | Stage 4 marginal PERMANOVA + betadisper + **creek-level exact test** |
| `05_noise_floor.R` | Stage 5 same-fish self-comparison floor (the hinge) |
| `06_eod_within_creek.R` | Stage 6 **DIRECT TEST 1** — within-creek EOD→diet dbRDA (restricted perms) |
| `07_spatial.R` | Stage 7 dbMEM conditioned dbRDA + nearest-neighbor morph geometry |
| `08_enrichment.R` | Stage 8 **DIRECT TEST 2** — cross-region enrichment reproducibility |
| `09_genetics.R` | Stage 9 reports genetic distances ABSENT and stops (no proxy) |
| `10_availability.R` | Stage 10 menu-precision gate, passive-sampling null, cross-site electivity |
| `11_independent.R` | Stage 11 parasite prevalence vs canonical metadata; refdb pointer |
| `12_synthesis.R` | fills Part V outcomes, aggregates findings, applies compound-reading rule, lists divergences |
| `99_synthesis.Rmd` | human-readable report (knit manually) |
| `run_all.R` | ordered runner honoring the 0.4 gate |

## Outputs

Everything is written under `output_data/07_Analysis/diet_eod_rerun/`:
`canonical_metadata.tsv` at the root, then one subdirectory per stage with
`tables/` (CSV, incl. per-stage `findings.csv`), `figures/` (PDF), `logs/`, and
`session_info.txt`. The synthesis writes `part_v_outcomes.csv`,
`master_findings.csv`, and `divergences_from_existing_code.csv`.

## Determinism
Seed `RERUN_SEED = 20260711` is fixed and logged. `Date.now`-style calls are
avoided; system timestamps appear only in logs, not in results.
