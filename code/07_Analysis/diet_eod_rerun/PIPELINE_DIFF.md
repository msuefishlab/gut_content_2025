# Pipeline diff — OLD (`07_Analysis/`) ↔ NEW (`07_Analysis/diet_eod_rerun/`)

A comprehensive, methods/structure-level comparison of the two diet–EOD analysis
pipelines, written so the NEW audit rerun can be **lifted onto** the OLD
manuscript pipeline without losing the OLD-only descriptive analyses.

- **OLD** = `code/07_Analysis/` — `core_setup.R`, `gut_analysis_2026_helpers.R`,
  diagnostics `01_`–`05_`, analyses `06_`–`12_`. Manuscript-facing; knits HTML/Word.
- **NEW** = `code/07_Analysis/diet_eod_rerun/` — the audit rerun of
  `analysis_plan_v2.md`. Rigorous causal-inference machinery; self-contained; writes
  a tables/figures/logs/`findings.csv` audit trail.

This is a **documentation artifact only** — it changes no code in either pipeline.
Line references are to the files as of this writing; re-verify before editing (see
[§8 Verification](#8-verification)).

---

## 1. Executive summary & the REPLACE / AUGMENT / PRESERVE / RETIRE taxonomy

The two pipelines are asymmetric and **complementary**:

- **NEW is stronger on inference** — reconciled metadata, in-R depth **sweep** +
  coverage, same-fish **noise floor**, **creek-level exact-permutation ceiling**,
  **passive-sampling availability null**, two-floor enrichment, `adespatial::dbmem`,
  the EOD between/within-creek variance guard, and a flat-depth **hard gate**.
- **OLD is richer descriptively** — SIMPER + mechanistic drill-downs, DESeq2
  precision-weighted cross-region agreement, `calculate_selectivity`/Selection_Type,
  site-random `lmer`/Kenward–Roger/FDR selectivity inference, `varpart`,
  alpha-diversity hypothesis tests, the "fair-baseline" reconciliation table,
  ordination/stacked-bar figures, filtering-loss accounting, phylogeny/Balé
  matching, and narrative reports.

The lift therefore is **not** "replace OLD with NEW." It is four moves. The fourth
tag — **RETIRE** — is the one a naive migration would miss: it separates *"the code
survives the lift"* from *"the analysis may appear in the manuscript."* Several OLD
analyses are index artifacts or the positivity violation in disguise; the audit
destroyed them on purpose. Their code can stay in the tree, but they **cannot carry
a manuscript claim** — and a document whose strongest tag is "PRESERVE / must
survive" would silently reinstate them.

| Tag | Meaning | Items |
|---|---|---|
| **REPLACE** | NEW supersedes OLD; adopt NEW, drop the OLD version | object construction & in-R rarefaction; post-rarefaction→per-analysis filtering; metadata reconciliation & GPS region; distance basis (raw counts → relative-abundance/PA) |
| **AUGMENT** | NEW adds a capability alongside OLD; keep both | creek-level exact-permutation ceiling; same-fish noise floor; depth sweep + Good's/iNEXT coverage; passive-sampling availability null; `dbmem` + nearest-neighbor geometry; EOD variance guard + ASV grain + Mantel decay; two-floor enrichment; the flat-depth hard gate; findings/logging harness |
| **PRESERVE** | OLD-only, no NEW equivalent; code survives **and** may be manuscript-facing | SIMPER (all) + drill-downs *(descriptive/exploratory only)*; DESeq2 precision-weighted agreement *(with the `sizeFactors` fix, §3A)*; site-random `lmer`/KR/FDR *(on Chesson α, not Ivlev)*; alpha-diversity hypothesis tests; `12_` full-PC EOD-by-locality PERMANOVA + Jaccard + capscale + Bale-excluded refits; `11_` adonis2 cross-check + dispersion control + coordinate `stopifnot` gate + rank fallback; filtering-loss accounting (`03_`); phylogeny/Balé matching; narrative HTML/Word reports |
| **RETIRE** | code may live in the tree; **no manuscript claim** — invalid by the audit | `calculate_selectivity` + Selection_Type classifier (Ivlev artifact); the fair-baseline "fourfold-amplification" reconciliation table (§4.5/4.6 — post-hoc metric/resolution/transform selection); `varpart` Venn ("pure waveform 5.4%, shared <0.5%" is balanced-design orthogonality, **not** deconfounding); `09_` per-region `adonis2(d~Waveform)` and the nested `Region:Region:Waveform` model (**aliased with creek by construction** — see §3B) |

**One-line lift thesis:** make OLD the destination; REPLACE its object/metadata
core with NEW's, AUGMENT each analysis with NEW's inferential tests, PRESERVE the
OLD-only descriptive analyses that remain valid, and **RETIRE** (keep the code,
forbid the claim) the analyses the audit invalidated.

> **Two categories, kept distinct throughout this document:** *"code survives the
> lift"* ≠ *"analysis appears in the paper."* PRESERVE means both; RETIRE means the
> first only. Anywhere this document says "keep," read which of the two is meant.

---

## 2. File-correspondence map

| OLD file / section | NEW stage | Relationship |
|---|---|---|
| `core_setup.R`, `gut_analysis_2026_helpers.R::load_primerset_data` | `_setup.R`, `_helpers.R`, `_models.R` | REPLACE core; AUGMENT helpers |
| `01_sample_counts.Rmd`, `03_filtering_loss_analysis.Rmd` | `00_build_and_audit.R`, `01_rarefaction_sweep.R` | AUGMENT (coverage/gate new); `03_` PRESERVE (loss accounting) |
| `06_metadata_summary.Rmd` | `00_reconcile_metadata.R` | REPLACE region logic; PRESERVE narrative report |
| `07_bale_creek_comprehensive_analysis.Rmd` | `03_community_baseline.R` | REPLACE model core; PRESERVE alpha/figs; **RETIRE varpart** |
| `08_pk_dietary_variation_complete.Rmd` + `09_`(Part A) | `04_population_contrast.R` | REPLACE model; AUGMENT exact test; **RETIRE varpart + `09_` per-region/nested** |
| *(no OLD equivalent)* | `05_noise_floor.R` | AUGMENT (new construct) |
| `12_eod_waveform_pca.Rmd` | `06_eod_within_creek.R` | AUGMENT (variance guard, ASV, Mantel); PRESERVE Jaccard/capscale/refits |
| `11_pk_spatial_dbmem_control.Rmd` | `07_spatial.R` | AUGMENT (dbmem, geometry); PRESERVE pcnm/crosschecks/gate |
| `09_pk_full_permanova_model.Rmd`(Part B) | `08_enrichment.R` | AUGMENT (two floors); PRESERVE DESeq2/SIMPER-direction; **RETIRE nested `Region:Waveform`** |
| `10_pk_simper_selectivity.Rmd` | `10_availability.R` | AUGMENT (passive null, gate); PRESERVE SIMPER/lmer; **RETIRE `calculate_selectivity`/fair-baseline** |
| *(no OLD equivalent)* | `09_genetics.R` | AUGMENT (rival-not-testable doc) |
| *(no NEW equivalent)* | — | phylogeny/Balé matching (`core_setup.R`, helpers) — PRESERVE |

---

## 3. Per-domain comparison tables

### 3A. Objects, metadata, rarefaction/filtering, coverage

| Item | OLD | NEW | Lift note |
|---|---|---|---|
| Table input | `..._NO_HOST.rarefied.qza` (pre-rarefied upstream), `load_primerset_data` (`helpers:8-50`) | non-rarefied `..._NO_HOST.qza` (`_setup.R::.tab_path`) | REPLACE input path |
| Rarefaction | QIIME2 driver `06_Generate_Output/02_generate_output_host_filtered.sh:88-90` (`--p-sampling-depth 3000`); R only verifies flat (`core_setup.R:104-106`); seed unknown | `rarefy_to()` in R: `rarefy_even_depth(sample.size=3000, rngseed=20260711, replace=FALSE, trimOTUs=TRUE)` (`_setup.R:84-89`); sweeps 1500/3000/6000 | REPLACE with in-R rarefaction; depth 3000 matches |
| Taxon filter | `filter_taxa(sum(x>0)>=2 & sum(x)>=10)` on subsets **after** rarefaction, 4 call sites (`core_setup.R:149-150,173-174`) | identical predicate as `track_A_filter` (`_setup.R:106-109`), applied **per-analysis** at ASV grain only; shared object unfiltered | REPLACE where/when it runs |
| Distances | `vegdist(otu_mat,"bray")` on **raw rarefied counts** (`07:139`,`08:134`) | on **relative abundance** (`otu_prop_matrix`) / **presence-absence** (`otu_pa_matrix`) (`_models.R:15-38`) | REPLACE — required once filtering follows rarefaction |
| Metadata source | raw `fish_id_metadata.tsv` per doc | reconciled `canonical_metadata.tsv` from `00_reconcile_metadata.R` | REPLACE source |
| Region | `assign_region` string match, North=Mengono/Iboundji (`helpers:1421-1426`); **also inline in `09_:88-96`** | GPS-derived `region2` (North/South/Outlier) from `CREEK_DESIGN` + coordinate-authority creek fixes | REPLACE; drop inline `09_` copy |
| New columns | — | `creek, region2, role, pk_core, is_pk, pk_morph, ambiguous_creek, creek_corrected, body_size` | AUGMENT (no OLD home) |
| Coverage | sample counts + read min/med/max (`01_`); filtering-loss accounting (`03_`); `Chao1` via `analyze_alpha_diversity` | Good's (`goods_coverage`), iNEXT SC/qD (`estimateD`), dropout-by-axis, depth-vs-axis Kruskal, headline-R²×depth (`01_rarefaction_sweep.R`) | AUGMENT (all NEW-only); `03_` loss accounting PRESERVE |
| Gate | none | HARD GATE 0.4: `stop()` unless `table(sample_sums())` single value = 3000 (`00_build_and_audit.R`) | AUGMENT |
| DESeq2 library-size assumption | OLD DESeq2 (`09_`§1.3c) sets `sizeFactors=1`, valid **only** because its input is the externally-rarefied flat object | `track_A_filter` runs **per analysis** and removes ASVs+reads ⇒ the analysis matrix is **no longer flat** | **HAZARD:** `sizeFactors=1` is silently invalid on a Track-A-filtered object → wrong LFCs. Any lifted DESeq2 (enrichment §3C) must run on the **unfiltered flat** object, or estimate size factors. Distances escape this via proportions/PA (§5.3); DESeq2 does not. |
| Output | knit HTML/Word; ad-hoc CSV/PDF in `03_` | uniform `stage_dir`/`write_table`/`open_log`/`write_session_info`/`tag_finding`/per-stage `set.seed` | AUGMENT harness |

### 3B. Community baseline, PK contrast, dispersion, individuality

| Item | OLD | NEW | Lift note |
|---|---|---|---|
| Bale model | `adonis2(dist ~ Species+Waveform_Type+Sex+body_size, by="margin", 999)` at **ASV** (`07:441-455`) | same terms at **family** (`03:55-56,41`) | REPLACE grain-conscious; report both |
| Bale species cutoff | warns but **keeps** n<3 (`07:120-128`) | **drops** <3, skips PS if n<12 (`03:28,44-52`) | decide; changes sample set |
| Variance partition | `varpart` 2-way & 3-way (`07:499-547`, `08:983-1057`) | **dropped** | **RETIRE** — "pure waveform 5.4%, shared <0.5%" is balanced-design orthogonality (the design is crossed), **not** deconfounding. This is how the original misreading took hold; the figure plan retires the Venn. Keep the code; no manuscript claim. |
| Alpha diversity | Shannon+Simpson+Chao1 + Shapiro→Kruskal/ANOVA test (`helpers:60-92`) | median Shannon only, **no test** (`03:71-85`) | PRESERVE tests from OLD |
| PK contrast | `adonis2(dist ~ Region+Waveform_Type+Sex+body_size+Parasite_status, by="margin", 999)` at **ASV** (`08:903-948`) | same 5 terms at **ASV+family**, both PS (`04:38-51`) | REPLACE; AUGMENT grain |
| betadisper | per-factor `test_dispersion` (`08:1231-1234`) | `betadisper_all` every factor × grain; NA/1-level safe (`_models.R:63-81`) | AUGMENT robustness |
| Creek-level test | **none** in `07/08/09` (fish-level p only) | `exact_site_perm_test` enumerate creek relabelings → attainable floor (`_models.R:90-133`, `04:69`) | AUGMENT (central); nearest OLD analog is `10_`§4.7 lmer floor |
| Noise floor | **none** (split-half); turnover/abundance BC partition + ASV-overlap Jaccard (`helpers:593-772`, used in `10_`) | same-fish split-half `rrarefy` twice → self-comparison floor + powered-null decision (`05_`) | AUGMENT — different construct, keep both |
| `09_`(Part A) | per-region `adonis2(d~Waveform_Type)` + betadisper, BC recomputed per region; nested `adonis2(dist~Region+Region:Waveform_Type)` (`09:99-171,599-600`) | **not "failed to reproduce" — deliberately excluded: aliased with creek** | **RETIRE** — see note below |

> **Why `09_`'s per-region and nested models are the confound in disguise (RETIRE, do not present as within-region confirmation).**
> Each region contains **exactly one BP creek and one TP creek**. So "waveform
> within North" *is* Mengono-vs-Iboundji and "waveform within South" *is*
> Bambomo-vs-Ipassa — each is a single creek contrast. The `Region:Waveform_Type`
> interaction has **one creek per cell**, so it carries **no residual
> degrees of freedom at the creek level** and estimates exactly what a `~ creek`
> model estimates. NEW did not fail to run these; it excluded them because they are
> the **positivity violation wearing a different variable name**. They *will* return
> significant p-values and *will look like* within-region confirmation of a waveform
> effect — and if they enter the manuscript as evidence they undo the entire reframe.
> Keep the code; tag RETIRE; if reported at all, report explicitly as *"a creek
> contrast, shown for completeness,"* never as within-region replication.

### 3C. EOD, spatial, cross-region enrichment

| Item | OLD | NEW | Lift note |
|---|---|---|---|
| EOD PCA | PK-only `prcomp`, drop `^i`+zero-var, PC1–4 (`12:68-83,278`) | PK-only `prcomp`, same cols, PC1–4 (`06:42-52`) | matched |
| EOD variance guard | none (prose only) | per-axis `lm(PC~creek)` between/within-creek R² (`06:64-78`) | AUGMENT |
| EOD dbRDA | `dbrda(diet~PC1-4 + Condition(creek+size+Sex))`, `how(blocks=creek)`, **9999** perms, **Family** grain, **Bray+Jaccard** (`12:374-398`) | same model, **999** perms, **ASV+Family**, **Bray only** (`06:108-124`) | AUGMENT ASV grain; PRESERVE Jaccard |
| EOD extras | full-PC EOD-by-locality `adonis2`+betadisper (`12:197-240`); capscale(sqrt.dist); Bale-excluded refits; creek-level dispersion-by-waveform Wilcoxon | per-creek **Mantel** decay (`06:131-140`); single PC1–2 PDF | PRESERVE OLD extras; AUGMENT Mantel |
| Spatial basis | `vegan::pcnm` positive axes (`11:199-201`) | `adespatial::dbmem(MEM.autocor="positive")` primary; pcnm named cross-check (`07:68-72`) | AUGMENT dbmem; PRESERVE pcnm |
| Spatial test | `dbrda(d~Waveform+Condition(PCNM))`, `by="margin"`, **9999**; **adonis2 cross-check**; pre-conditioning sanity `adonis2(d~Waveform)`; **betadisper control**; coordinate `stopifnot` gate (`11:113-124`); rank-saturation fallback (`11:213-223`) | `dbrda(...Condition(MEM...))`, `by="margin"`, **999**; NULL row if no positive MEM | PRESERVE all OLD guardrails |
| Nearest-neighbor geometry | prose design table (`11:55-73`) | computed `nearest_neighbor_morph.csv` (same/opposite morph) (`07:35-58`) | AUGMENT artifact |
| Enrichment core | `log2((meanRel_TP+1e-6)/(...BP+1e-6))`, Spearman N vs S (`09:243-252`) | identical (`08:46-53`) | matched |
| Enrichment floors | one **25%-of-fish per region** floor (`09:330`) | **two cell-presence floors** strict(all 4 cells)/permissive(per region); sign-flip = result (`08:56-66,117-125`) | AUGMENT; reconcile floor definitions |
| Enrichment bootstrap | **B=2000** within-cell stratified (`09:418-436`) | **B=999** within-cell stratified (`08:86-98`) | reconcile B |
| DESeq2 agreement | NB-GLM LFC±SE per region, precision-weighted correlation + sign-concordance + B=5000 perm null (`09:493-579`) | **none** | PRESERVE from OLD — **but must run on the unfiltered flat object** (`sizeFactors=1` is invalid after `track_A_filter`; see §3A) |
| SIMPER direction | `simper` per region, enriched-in tag (`09:191-227`) | **none** | PRESERVE from OLD (descriptive/exploratory) |
| Nested model | `adonis2(dist~Region+Region:Waveform_Type, by="terms")` Family+ASV (`09:590+`) | **none** | **RETIRE** — aliased with creek (one creek per Region×Waveform cell; see §3B note) |

### 3D. Selectivity / availability / genetics (largest divergence)

| Item | OLD (`10_`) | NEW (`10_availability.R`) | Lift note |
|---|---|---|---|
| Electivity math | `ivlev_index`/`chesson_alpha`/`jacobs_index` (`helpers:283-321`) + `calculate_selectivity` + Selection_Type classifier (`helpers:329-366`) | `chesson_alpha`/`ivlev_index`/`jacobs_index` (`_helpers.R:155-177`); **no** `calculate_selectivity`/Selection_Type; Ivlev kept "to demonstrate the artifact" only | index math matched (dedupe to one vectorized copy). **RETIRE** `calculate_selectivity`+Selection_Type: built on **Ivlev's E** (saturates at ±1, density-sensitive, manufactures preference from structural zeros) — an index artifact. Chesson α is the only defensible electivity metric. |
| Menu source | `gabon_inverts_compiled_cleaned_2026_final.csv` + `dnet_normalized.csv`, `normalize_locality`, shared-11-family set | `dnet_normalized.csv` only, `NormTaxon` grain, `site_to_creek` map (`10:44-66`) | reconcile inputs |
| SIMPER | waveform + region SIMPER at ASV→family, >5% summary (`10:107-470`) | **none anywhere in rerun** | PRESERVE |
| SIMPER drill-downs | `run_multi_family_drilldown`→`run_family_drilldown`→`extract_top_simper_asvs` (ASV overlap Jaccard, turnover-vs-abundance) (`helpers:840-1355`) | **none** | PRESERVE |
| Menu-precision gate | informal Ipassa-haul BC yardstick (~0.67), §4.5c | **advisory gate 10.1** with `GATE_10_1_HARD_HALT` switch (`10:73-102`) | AUGMENT (formalizes OLD) |
| Passive-sampling null | **none** | **10.3 Monte-Carlo**: each fish draws prey from its creek menu, no preference; menu error via vial resampling; induced marginal waveform R² via partial `dbrda`; observed vs null (`10:167-239`) | AUGMENT (biggest NEW addition) |
| Site-random inference | `lmer(mean_absE ~ Waveform + (1|Site))` KR; per-family lmer+BH-FDR+exact site-perm floor; whole-site omnibus; varpart (§4.7) | **none** (descriptive Chesson correlation only) | PRESERVE (OLD's primary selectivity inference) — **but recompute on Chesson α, not Ivlev `mean_absE`** (inherits the electivity-metric caveat); the embedded `varpart` piece is RETIRE |
| Cross-site electivity | matched-microhabitat, Ivlev+Chesson, within vs between waveform, exact-p floor 1/3 (§4.9) | pooled per-creek Chesson α, structural-zero→NA, within vs between, floor 1/3 (`10:241-290`) | overlap; AUGMENT structural-zero handling |
| Fair-baseline table | resolution/metric vs availability-transform reconciliation, sqrt.dist (§4.5/4.6) | **none** | **RETIRE** — the "fourfold-amplification" machinery: varies taxonomic resolution + distance metric + availability transform simultaneously and reads an effect size off the chosen cell. This is precisely the post-hoc/forking-path selection the pre-registration rule (Part II) bans. |
| Genetics | never attempted (`11_`§4 names ancestry as residual confound) | `09_genetics.R`: search → absent → report & stop, no proxy | AUGMENT doc; nothing in OLD to keep |

---

## 4. Parameter reconciliation (decide once at lift)

| Parameter | OLD | NEW | Recommendation |
|---|---|---|---|
| PERMANOVA/dbRDA permutations | 9999 | 999 | keep 9999 for final manuscript runs; 999 for dev |
| Bootstrap B (enrichment) | 2000 / 5000 (DESeq null) | 999 | keep OLD's higher B for final |
| Distance object | raw rarefied counts | relative-abundance / PA | **must** adopt NEW's proportions once filtering follows rarefaction |
| Grain reporting | Bale/PK ASV-only | both ASV + family | report both; state which each figure uses |
| EOD dbRDA metric | Bray + Jaccard | Bray only | keep both |
| Enrichment prevalence floor | 25%-of-fish per region | strict/permissive cell-presence (two **pre-specified**) | **Do NOT add a third headline floor.** The pre-specified **strict** floor stays primary, permissive is the pre-specified second, sign-flip = result. OLD's 25%-of-fish floor may enter **only as a reported sensitivity check alongside**, never as a candidate for the headline — adding it as a third candidate *after* seeing the two pre-specified floors return null is exactly the forking path the pre-registration rule forbids. |
| pseudocount `eps` | 1e-6 | 1e-6 | matched |
| Chesson/Ivlev/Jacobs math | scalar (`if`) | vectorized (`ifelse`) | dedupe to one vectorized copy |
| `clean_family_name` NA policy | drops `Unknown/Unassigned` | also drops `uncultured/metagenome/unclassified` | **BLOCKING (not optional):** the stricter drop silently changes family membership across **every** analysis. Diff the family set old-vs-new and sign off before adopting; do not swap in passing. |

---

## 5. Discrepancies to fix during lift

Both pipelines carry defects. OLD's are documentation/logic drift; NEW's are
interpretive and one is potentially the lead scientific finding.

### 5A. In OLD

1. **Stale rarefaction depth** — `01_sample_counts.Rmd` states the depth is **5,000**
   (narrative L32; `RAREFY_DEPTH <- 5000` L36; "After rarefaction to 5000" L45;
   "Samples < 5000" L58/71/90). The actual upstream depth is **3,000**
   (`06_Generate_Output/02_generate_output_host_filtered.sh:88-90`; NEW's GATE 0.4
   confirms flat at 3000). The narrative and the dropout column are wrong.
2. **Inline Region redefinition** — `09_pk_full_permanova_model.Rmd:88,96` defines
   `north_sites_3b <- c("Mengono Creek","Iboundji Creek")` and recomputes
   `meta$Region` inline instead of using `assign_region`, so region logic is
   duplicated and can drift from the shared helper.
3. **Raw-count Bray is only conditionally valid** — OLD's `vegdist(...,"bray")` on
   raw `otu_table` counts is correct **only** because the input `.rarefied.qza` is
   pre-equalized. Any move to in-R post-filter rarefaction (Phase 1) silently
   breaks this unless distances switch to proportions/PA at the same time.

### 5B. In NEW

1. **Passive-sampling null (10.3) is one-sided and was misread — possibly the lead
   finding.** The p-value is `mean(sim_R2 >= obs_R2)` — a one-sided **upper** test.
   A **low** observed R² relative to the null (fish eat *more alike* than passive
   sampling from their creek menus predicts) yields p≈1, which was read as
   "availability plausibly explains the difference / observed inside the null."
   That reading is wrong: under the original menu data the observed R² (PS1 0.013,
   PS2 0.017) sits **below** the null's lower bound (~0.031) — outside the null on
   the **low side**. `p=1.00` means "the null essentially always exceeds the
   observed," not "inside the null." A low-side departure is itself a result —
   **convergent / conserved selection** (fish select similarly *despite* different
   menus) — and may be the paper's lead finding. **Fix:** rerun the null
   **two-sided**, report the lower-tail p explicitly, and verify the simulation's
   per-gut richness/evenness assumptions. **Caveat:** it is menu-data-sensitive —
   under the new EB-confirmed menu, PS1 observed (0.046) moved *inside* the null, so
   the sign of the departure is not robust and must be handled explicitly, not
   asserted.
2. **The 10.3 convergence signal needs a Chironomidae-excluded rerun.** Chironomidae
   dominates every creek menu (e.g. Bambomo ~0.93, Apassa ~0.66). If the cross-fish
   similarity is just "everyone eats chironomids everywhere," the conserved-selection
   claim collapses to a sentence. Rerun 10.3 with Chironomidae removed and report
   whether the low-side departure survives.
3. **10.1 gate override is under-documented.** `10_availability.R` sets
   `GATE_10_1_HARD_HALT <- FALSE`; the gate **failed** (within-creek haul BC >
   between-creek menu min) and was **overridden** so 10.3/10.4 proceed. The
   migration record must state (a) the override *happened*, (b) the gate rests on a
   **single** within-creek haul pair (Ipassa `2019-018` vs `2019-021`), so a failed
   gate is itself uninformative, and (c) every 10.3/10.4 result inherits the "menu
   measurement error not well quantified" caveat.

---

## 6. Detailed migration steps (file-by-file lift roadmap)

Direction: **OLD is the destination.** Sequenced so later phases consume earlier
objects. Each step tagged REPLACE / AUGMENT / PRESERVE.

### Phase 1 — objects & metadata (REPLACE)
- **`00_reconcile_metadata.R` [run first / preflight]** — produce
  `canonical_metadata.tsv`, `design_crosstab.csv`, `creek_corrections.csv`,
  `raw_region_code_conflicts.csv`. Add `input_data/metadata/site_coordinates.csv`
  as a required input.
- **`gut_analysis_2026_helpers.R::load_primerset_data` (8-50)** — repoint from
  `..._NO_HOST.rarefied.qza` → non-rarefied `..._NO_HOST.qza`; import `rarefy_to()`
  and rarefy in-R (`sample.size=3000, rngseed=20260711, replace=FALSE,
  trimOTUs=TRUE`); read `canonical_metadata.tsv`; drop the stray `"NA"` sample column.
- **`core_setup.R`** — remove the four `filter_taxa` calls (149-150, 173-174); keep
  `ps1`/`ps2` unfiltered; expose `track_A_filter()` + `family_glom()`; replace
  `assign_region`/`add_region_variable` with canonical `creek`/`region2`/`pk_core`/
  `role`; add `otu_prop_matrix`/`otu_pa_matrix`/`diet_dist` and switch downstream
  Bray/Jaccard onto proportions/PA.
- **`01_sample_counts.Rmd`** — fix depth 5000→3000 (L32,36,45,58,71,90); optionally
  graft coverage (Good's/iNEXT/dropout-by-axis/headline-R²×depth) from
  `01_rarefaction_sweep.R`. **PRESERVE** `03_filtering_loss_analysis.Rmd` as-is.
- **`09_pk_full_permanova_model.Rmd:88-96`** — delete the inline Region block; use
  canonical `region2`.

### Phase 2 — core contrast + creek ceiling
- **`08_`/`09_`(Part A)** — REPLACE the hand-written PS1/PS2 chunks with a marginal
  `adonis2` at **both** grains × both PS (via a ported `pk_core_model_ps`);
  **AUGMENT** with `exact_site_perm_test` (`_models.R:90-133`) as the headline
  creek-level ceiling; reconcile `Region`→`region2`, `Parasite_status`(No/Yes)→
  `Parasite` factor. **RETIRE** `varpart` and the `09_` per-region + nested
  `Region:Waveform` model — keep the code, no manuscript claim (both are the
  crossed-design / positivity artifact, §3B).
- **`07_bale_creek_comprehensive_analysis.Rmd`** — report **both** grains. The
  **species≥3 cutoff is a pre-registration decision that changes the sample set** —
  decide (drop vs warn-keep) **before** seeing the R² and record the date decided.
  **PRESERVE** ordinations + Shannon/Simpson/Chao1 tests; **RETIRE** `varpart`.
- **Add `05_noise_floor.R`** as a new analysis. Reconcile "individuality" wording
  with OLD `10_`/`12_` turnover/dispersion — they answer a different question; keep
  both, don't conflate.

### Phase 3 — direct tests + spatial
- **`12_eod_waveform_pca.Rmd`** — AUGMENT with the between/within-creek variance
  guard, ASV grain, and per-creek Mantel. **PRESERVE** Jaccard, capscale(sqrt.dist),
  Bale-excluded refits, and the full-PC EOD-by-locality PERMANOVA+betadisper.
- **`11_pk_spatial_dbmem_control.Rmd`** — AUGMENT with `adespatial::dbmem` primary +
  the nearest-neighbor morph-geometry table. **PRESERVE** `vegan::pcnm`, the adonis2
  cross-check, pre-conditioning sanity row, betadisper dispersion control, the
  coordinate `stopifnot` gate, and the rank-saturation fallback.
- **`09_`(Part B)** — AUGMENT with the two **pre-specified** cell-presence floors
  (strict primary) + stratified bootstrap + sign-flip rule; OLD's 25%-of-fish floor
  enters **only** as a labeled sensitivity check, never a third headline candidate
  (§4). **PRESERVE** SIMPER-direction and DESeq2 precision-weighted agreement —
  **run DESeq2 on the unfiltered flat object** (`sizeFactors=1`, §3A). **RETIRE** the
  nested `Region:Waveform` model (§3B).

### Phase 4 — selectivity / availability
- **`10_pk_simper_selectivity.Rmd`** — AUGMENT with the passive-sampling Monte-Carlo
  null (10.3 — **rerun two-sided + Chironomidae-excluded**, §5B), the advisory
  menu-precision gate (10.1 — record the override + single-haul caveat, §5B), and
  structural-zero Chesson (10.4). **PRESERVE** SIMPER + drill-downs (descriptive) and
  the site-random `lmer`/KR/FDR inference **recomputed on Chesson α** (not Ivlev).
  **RETIRE** `calculate_selectivity`/Selection_Type and the fair-baseline
  reconciliation table (§3D).
- **Add `09_genetics.R`** as the rival-not-testable documentation artifact.

### Phase 5 — cross-cutting (decide once)
- Apply the §4 parameter decisions globally; dedupe the matched helper math
  (`chesson_alpha`/`ivlev_index`/`jacobs_index`) to one vectorized copy; optionally
  adopt NEW's output harness (`stage_dir`/`write_table`/`open_log`/
  `write_session_info`/`tag_finding` + per-stage `set.seed(RERUN_SEED)`).
- **PRESERVE** the phylogeny loader + Balé species↔tree fuzzy matching
  (`match_bale_species_to_phylogeny` et al.) and the narrative `06_metadata_summary`
  report — neither has a NEW home.

---

## 7. Preserve-list and Retire-list

The distinction is load-bearing: **PRESERVE** = code survives *and* may be
manuscript-facing; **RETIRE** = code may stay in the tree but **carries no
manuscript claim**. A migration that treats §7 as one undifferentiated "keep" list
reinstates the analyses the audit invalidated.

### 7A. PRESERVE (code survives; may be manuscript-facing)

| PRESERVE item | OLD location | condition |
|---|---|---|
| SIMPER (waveform + region) + >5% summary | `10_`§4.3b/c; `09_`§1.2 | descriptive/exploratory only |
| SIMPER mechanistic drill-downs (ASV overlap, turnover-vs-abundance) | `helpers:840-1355` (`10_`§4.3d-g) | descriptive |
| DESeq2 precision-weighted cross-region agreement (+sign-concordance, B=5000) | `09_`§1.3c (`493-579`) | **run on the unfiltered flat object** (§3A) |
| Site-random `lmer`/Kenward-Roger/FDR + whole-site omnibus | `10_`§4.7 | **on Chesson α, not Ivlev** (§3D) |
| Alpha-diversity hypothesis tests (Shannon/Simpson/Chao1, Shapiro→Kruskal/ANOVA) | `helpers:60-92` | — |
| Full-PC EOD-by-locality PERMANOVA + betadisper; Jaccard; capscale; Bale refits; dispersion-by-waveform Wilcoxon | `12_` | — |
| Spatial adonis2 cross-check + dispersion control + coordinate `stopifnot` gate + rank fallback | `11_` | — |
| Filtering-loss accounting | `03_filtering_loss_analysis.Rmd` | — |
| Phylogeny loader + Balé species↔tree fuzzy matching | `core_setup.R`, `helpers:375-568` | — |
| Narrative metadata report (Word/HTML) | `06_metadata_summary.Rmd` | — |
| Ordination/stacked-bar/Shannon-boxplot figures | `07_`, `08_`, `12_` | — |

### 7B. RETIRE (code may live; NO manuscript claim)

| RETIRE item | OLD location | why |
|---|---|---|
| `varpart` 2-way & 3-way (the Venn) | `07:499-547`; `08:983-1057`; embedded in `10_`§4.7 | balanced-design orthogonality, **not** deconfounding; the figure plan retires the Venn (§3B) |
| `09_` per-region `adonis2(d~Waveform)` + nested `Region:Region:Waveform` | `09:99-171,590+` | **aliased with creek by construction** — the positivity violation renamed (§3B) |
| `calculate_selectivity` + Selection_Type classifier | `helpers:329-366` | built on **Ivlev's E** — an index artifact (saturation, density-sensitivity, structural-zero preference) (§3D) |
| Fair-baseline "fourfold-amplification" reconciliation table | `10_`§4.5/4.6 | **post-hoc** selection over resolution × metric × transform — the forking path the pre-registration rule bans (§3D) |

---

## 8. Verification

This diff is a documentation artifact; verification is cross-reference integrity:

1. **Reference check** — every OLD line/function cited above resolves in the current
   tree (spot-grep function names + open cited lines before editing).
2. **Preserve-list completeness** — `grep -rl 'simper|DESeq|varpart|lmer|
   calculate_selectivity|capscale|pcnm'` over `07_Analysis/` confirms each PRESERVE
   item exists in OLD and has no NEW counterpart.
3. **New-capability check** — `grep` for `exact_site_perm_test`, `passive`, `dbmem`,
   `goods_coverage`, `rarefy_to`, `canonical_metadata` confirms each AUGMENT/REPLACE
   item exists in NEW (`diet_eod_rerun/`).
4. **Discrepancy confirmation** — `01_sample_counts.Rmd:32,36` (5000) and
   `09_...Rmd:88,96` (inline Region) confirm the flagged bugs (both verified real).
5. **Optional smoke (deferred)** — build the canonical object once and confirm OLD
   and NEW agree on sample/taxon counts at depth 3000. Not part of this deliverable.
