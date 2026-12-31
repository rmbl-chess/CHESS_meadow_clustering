# Spectral unmixing product — plan

A shared 1 m fraction map from the AOP spectrometer. Classes: green
vegetation (GV), soil/rock, non-photosynthetic vegetation (NPV), water,
snow and dark (photometric shade). It ships with a mixture-residual layer
and is intended as a general environmental-science resource. It sits
alongside the `pca` / `indices` / `uncertainty` / `qa` products
(`docs/derived_products_plan.md`).

## Approach

- **Endmembers come from the image itself, at near-pure 1 m pixels.**
  Reference spectra are used to label and vet candidates, not as endmembers.
  They carry no residual errors from NEON's atmospheric correction and no 1 m
  canopy structure, so as endmembers they would bias the fractions.
  - The main reference is the 2025 CHESS in-situ ASD set (local materials; see
    "In-situ spectra" below).
  - USGS splib07 and ECOSTRESS are the fallback.
- **Each class is a bundle, not a mean.** Each class gets 5–15 spectra,
  pruned from 50–200 candidates using the VIPER Tools metrics:
  - EAR: endmember average RMSE
  - MASA: minimum average spectral angle
  - CoB: count-based selection

  GV keeps life-form sub-bundles: conifer, deciduous tree, shrub, herb.
- **Dark is a zero-reflectance shade endmember.** The product reports raw
  shade plus shade-normalized fractions. Shaded pixels are only a diagnostic
  for whether zero shade is adequate.
- **Unmixing** is bundle non-negative least squares (NNLS) on the 348
  classifier bands: fractions are summed per class. Compared to MESMA on test
  tiles. The output has per-pixel RMSE and residual summaries.
- **Libraries are per domain-year.** The 2018↔2025 radiometric and phenology
  differences are real (year-effect work). Check that shared classes agree
  before pooling.

## Stages

| Stage | Script | Where | Output |
|---|---|---|---|
| 1. Candidate pool | `code/python/select_endmember_candidates.py` | local or Hub (public data) | `data/derived/endmembers/endmember_candidates_<D>_<Y>.gpkg` + counts CSV |
| 2. Review | QGIS: delete bad points; draw polygons (fields `class`, `subclass`) for NPV, snow and water types; rerun stage 1 with `--polygons` | team | reviewed GeoPackage |
| 3. Spectra | `code/python/extract_endmember_spectra.py`: pixel + 3×3 mean, 3×3 spectral-angle purity; reads each 500×500 store block once | Hub | `data/derived/endmembers/endmember_spectra_<D>_<Y>.parquet` |
| 3b. In-situ | `code/python/ingest_insitu_spectra.py`: download, QC, average replicates, map targets to classes, resample to NEON 2025 bands | local | `data/derived/endmembers/insitu_*` |
| 3c. Bridge | `code/python/fit_insitu_bridge.py`: AOP plot-footprint mean vs proximal plot spectrum at the 25 sites → per-band gain (no offset); hybrid litter set | local | `insitu_bridge_<Y>.csv`, `insitu_litter_hybrid_<Y>.csv` |
| 4. Library | label each candidate by nearest in-situ material (spectral angle, 400–2300 nm); flag cross-class matches; prune per class within in-situ material strata (EAR / MASA / CoB) | local | endmember library CSV, versioned |
| 4c. Bundles | `code/python/build_endmember_library.py`: VIPER EAR / MASA / CoB per domain × subclass, greedy coverage selection | local | `endmember_library_<Y>.csv` |
| 4d. Linked year | `code/python/link_endmember_library.py`: 2025 kept candidates re-read in another year (2018 CRBU); consistent pairs → that year's pool; pooling test | Hub for `extract`, local otherwise | `endmember_review_2018.parquet`, `endmember_library_2018.csv`, `endmember_pooling_2018.csv` |
| 5. Unmix | add an `unmix` product to `generate_aop_products.py` (cube read per tile) | Hub | `fractions_v1`, `unmix_rmse` |
| 5b. SMR | standardized SVD model (published and local EMs) + residual PCA, from the same tile reads as 5 | Hub | `svd_fractions_v1` (S, V, D, RMS), `svd_residual_pca_v1`, EMs + projection matrix |
| 6. Validate | (a) unmix the 25 proximal plot spectra vs their field cover (no geolocation or atmosphere error); (b) unmix AOP at the same sites; (c) 2025 meadow plot cover (`Non-vegetated dirt` / `rock` / `NPV`), 2018 Bare / Litter, year-effect bare points; synthetic mixtures | local | validation report |

## Objectives and re-plan (2026-12-30)

This section is the current plan; the "Next" notes in the dated sections below are history.

**Science objectives (user):**
1. Grass/forb (herbaceous) green fraction, all three domains, 2025.
2. Dryland-shrub fraction, all domains, 2025.
3. Dead-canopy fraction, all domains, 2025.
4. 2018 → 2025 change in 1–3, CRBU.
5. Spectral Mixture Residual (SMR) inputs: a standardized substrate / vegetation / dark (SVD) model and its residual, for downstream analyses (Sousa et al. 2022; Small & Sousa 2024, *Remote Sens.* 16, 3768; Rogers et al. 2024, *JGR Biogeosciences* e2024JG008217). Added 2026-12-30.

**Where each stands (2026-12-30):**

| Objective | Needs | Status | Evidence | Main gap |
|---|---|---|---|---|
| 1 Grass/forb | GV split by structure: GV in pixels with CHM < ~0.5 m, outside the dryland stratum | Library ready; split not defined (herb / shrub / tree GV sub-bundles are not separable spectrally) | Held-out plot cells: GV bias −0.02, r 0.83 | Define the split; validate vs the 349 meadow plots' grass + forb cover |
| 2 Dryland shrub | Forced dryland EM inside a dryland stratum | 17-crown median; stratum from the classifier maps (on hold) | Throwaway MESMA: leaf share ~0.72; stratum catches 19/25 heavy-sage plots, includes 60/273 with none | Drone-derived EM; stratum independent of the classifier; 10 `dryland_chm` cells unlabelled |
| 3 Dead canopy | NPV share within the canopy stratum (CHM ≥ 2 m) | Snag members are `stratum = canopy` (2026-12-30) | None: all NPV tests so far are ground | Validate vs the 392 mapped standing-dead crowns (18 sites); shade / crown geometry |
| 4 Change, CRBU | Same scale (2018 ÷ gain), same strata both years; stable ground shows no change | Linked 2018 library, gain, 2018 dryland row | Gain fixes the tilt on minerals | No 2018 maps; stability test not run; no 2018 CHM (2025 canopy mask used for both years misses trees that fell before 2025); year conditions confound herbaceous change |
| 5 SMR | Fixed SVD EMs for all domains and both years; unit-sum least squares (signed, linear) | Not started | Test on Task C with library-median S/V/D: misfit median 0.023, 9% of pixels outside [0, 1]; adding NPV (S–N ρ 0.97) → 40% outside. NPV reads as S + D and its signal stays in the residual | Everything; see "SMR track" |

**Re-plan, in order:**
0. **Scorecard and benchmarks** (see "Metrics, thresholds and benchmarks"): label the locked drone cells, split the dead crowns, build `unmix_scorecard.py`, baseline run, freeze thresholds. Every later step reports against it.
1. **Output definitions** (Claude, with user sign-off): herbaceous GV; dryland-shrub GV (in stratum); tree / shrub GV; dead canopy (in canopy stratum); ground NPV and soil (secondary, flagged); shade and RMSE. Plus the SMR outputs (below).
2. **Local prototype** on the drone footprints and a few CRBU tiles, 2025 and 2018 (÷ gain): bundle unmixing and the SVD model from the same reads. Look at the maps before the Hub run.
3. **Validation per objective:** grass/forb vs the 349 meadow plots; dead canopy vs the 392 mapped crowns (per-pixel dead share vs predicted); dryland vs the 20 labelled dryland cells (label the 10 `dryland_chm` cells too). Label the 25 `random` drone cells for unbiased map-wide accuracy.
4. **2018 ↔ 2025 stability** on stable ground (rock, conifer interiors, roads) for both the bundle fractions and the SMR residual, before reading change. SVD V-fraction change is the standardized cross-check on herbaceous change.
5. **Dryland stratum:** classifier maps (lift the hold for this) or a structure / drone-based stratum.
6. **Hub run** (stage 5 `unmix` + SMR products), then stage 6 validation and the change analysis.

**SMR track (objective 5; user decisions 2026-12-30):**
- **Endmembers: both sets**, each fixed across all domains and both years:
  - *Published:* Sousa et al. (2022) NEON-derived S, V, D, resampled to the exact 2025 band centres (`neon_aop_2025_wavelengths.csv`). Comparability with the literature.
  - *Local:* apexes of a PC projection of the three 2025 mosaics (multi-pixel means at the S, V, D apexes); our curated pools and drone pure pixels check where the apexes sit.
  - Sensitivity as in Small & Sousa (2024): permutations of peripheral EMs; report fraction correlations. No NPV EM (collinear with S).
- **Inversion:** unit-sum constrained least squares, fractions not clipped (a linear projection, so residuals aggregate linearly; not NNLS). Same band mask as the library (water and fill bands out); 2018 divided by `endmember_gain_CRBU_2018.csv` first.
- **Outputs, 1 m only:** S, V, D fractions; RMS misfit; residual PCA (a fixed basis fitted once on a stratified sample across domains and both years, so scores compare); the projection matrix and EMs published so the full residual can be computed from reflectance on demand. No full residual cube.
- **Masks:** snow (outside the SVD model; use the stage-1 snow rule), water, deep shade (high D, where 1 m residuals are mostly noise; threshold from the prototype), fill / no-data.
- **Optional utility test:** residual PCs vs the 20 classifier PCs in the meadow classifier CV (separation; does it shrink the 2018 ↔ 2025 year effect?). CV only; re-inference stays on hold.

**Metrics, thresholds and benchmarks (proposed 2026-12-30; freeze before any locked test set is used).**

*Principles*
- **A scorecard, not a single number.** Every method or library change runs the whole scorecard. Accept a change only if (a) its target objective's primary metric improves beyond noise (site-bootstrap 90% CI excludes 0), (b) no other objective's primary metric degrades by more than 0.02 absolute bias or 10% relative MAE, and (c) no guardrail falls below its minimum. Each run appends a row (git commit, library, mode) to a scorecard log.
- **Dev vs locked test.** Tuning happens only on dev sets. Locked sets are scored at milestones, not used to choose between variants. Splits are by site. Task C is already dev: we tuned the lichen / snag change on it.
- **Bias and precision separately.** Report bias, MAE, calibration slope (Theil–Sen) and r. A bias fix is not a precision fix (the 2026-12-30 change cut NPV bias but not NPV r).
- **Worst case, not just the mean.** Every metric by domain (and elevation band / stratum where relevant); the worst domain must meet the minimum.
- **Thresholds relative to noise floors**, below; targets are aspirations, minimums are ship / no-ship.

*Noise floors*
- Plot-footprint mismatch (1 m² plots vs 2–28 AOP pixels): median absolute error ≈ 0.11 (dryland MESMA test).
- Drone point-intercept sampling: binomial SE up to 0.10 (25 points, Task A) and 0.125 (16 points, Task C).
- Drone label repeatability (Task A QA, 20 repeated cells, 2026-12-30): mean |Δ| sunlit fraction GV 0.09, mineral 0.07, NPV 0.06, dryland 0.02; main − QA bias GV −0.055, mineral +0.05. Point agreement 71% (soil ↔ GV / NPV at mixed points). All 120 Task A cells are labelled (incl. the 25 `random` and 10 `dryland_chm` locked cells).
- 2018 ↔ 2025 registration: ~1 m between flights.
- **AOP vs ground coordinates: ~1.3–2.3 m** (a known GNSS shift; user, 2026-12-30). The 2018, 2023, 2025 and 2026 plots and the live tree / shrub crowns are already in the AOP frame. The drone mosaics are handled by the per-site offsets in `drone_review/sites.csv`. Only the drone-delineated dead crowns needed shifting (done in `dead_crowns_2025.csv`). Residual misregistration is ~0.5 m (1σ), so pixel-level scoring of 1 m² targets uses coverage-weighted pixels or homogeneous 3 × 3 neighbourhoods.

*Benchmarks.* One site split for every site-based locked set: `data/small_reference/benchmark_site_split.csv`. Test sites, chosen to balance dead-crown species within each domain: AlmontNorth, OneMileUpper (ALMO); CarbonCreek, GothicTownsiteDryMeadow, NorthPoleBasin, Snodgrass (CRBU); RockyBrook (UPTA). Task A `random` cells stay a separate locked set at every site.


| ID | Dataset | n | Measures | Role | Caveats |
|---|---|---|---|---|---|
| B1 | 2025 meadow plots (field cover by species: grass + forb, dryland shrubs, NPV, dirt, rock) | 349 | obj 1, 2 at plot footprint | dev for definitions; test with leave-one-site-out | classifier training data; 1 m² vs footprint |
| B2 | 2023 vegmap plots, AOP-pixel-snapped 1 m² | 233 | obj 1 at 1 m | **locked test** | CRBU only; 2023 vs 2025 imagery |
| B2b | 2026 supplemental plots, GNSS polygons ~1 m² | 117 | obj 1 at 1 m, ALMO and UPTA | **locked test** (with B2 gives all three domains) | 2026 vs 2025 imagery; classifier training data, never used by unmixing |
| B1t | 2025 meadow plots at the 7 test sites (`benchmark_site_split.csv`) | 140 of 349 | obj 1, 2, same year as the imagery | **locked test** (user: hold back ~1/3) | the 209 at the 11 dev sites stay dev |
| B3a | Drone Task A targeted cells (3 m, 25 points) | 67 labelled | GV, dryland, NPV, soil fractions | dev | targeted strata |
| B3b | Drone Task A `random` cells | 25 (unlabelled) | unbiased map-wide accuracy | **locked test** | label them |
| B3c | Drone Task A `dryland_chm` cells | 10 (unlabelled) | obj 2 | **locked test** | label them |
| B4 | Drone Task C substrate pixels (1 m, 16 points) | 317 | ground NPV / soil, pure-material recall | dev only | tuned on |
| B5 | Drone Task B labelled pixels | 360 | pure-material recall | dev | single labels |
| B6 | Mapped standing-dead crowns, 18 sites, shifted to the AOP frame, **usable subset**: ≥ 1 pixel ≥ 75% inside the crown under 0.5 m jitter (`dead_crowns_2025.csv`) | 160 of 392 (~880 px) | obj 3 | test sites (user-approved 2026-12-30) → 81 test / 79 dev crowns | positives only; PSME 66 of 160, 64 of them in ALMO; aspen scored separately (see "Dead crowns") |
| B6n | Live-canopy negatives: the 331 2025 live tree crowns (ESS-DIVE site extraction, per-pixel spectra, AOP frame), split by site | 331 crowns | obj 3 false dead | dev / test by site | some crowns may hold dead branches |
| B7 | Proximal plots: ASD spectrum + field cover | 25 | library / model error without geolocation or atmosphere | test | small n |
| B8 | 2018 ↔ 2025 stable ground: v2 bare pairs (845), linked mineral pairs, conifer interiors, roads | ~1,000+ | obj 4 false change; SMR residual stability | test | homogeneous 3×3 only |
| B9 | Synthetic mixtures of held-out pure spectra (drone pure pixels, crowns) | any | identifiability with known fractions | dev | linear mixing assumed |
| B10 | 2018 CRBU plots (Bare / Litter / fractional cover) | — | 2018 accuracy parity | test | site crosswalk pending |

*Per objective* (target / minimum)

| Objective | Primary metrics | Target / minimum | Guardrails |
|---|---|---|---|
| 1 Grass/forb GV | Bias, MAE, slope vs B2 + B2b (1 m, all domains) and B1t (footprint, same year); r vs B3 | \|bias\| ≤ 0.03 / 0.05 overall, ≤ 0.08 worst domain; MAE ≤ 0.12 / 0.14 on B1; slope 0.9–1.1 / 0.8–1.2; r ≥ 0.85 / 0.75 (now 0.83, bias −0.02 on held-out cells) | total GV bias; must not absorb dryland shrub (GV error in B1 plots with > 20% dryland) |
| 2 Dryland shrub | Detection and false presence vs B1 + B3c; bias in heavy-sage plots | plots > 20% dryland with predicted > 0.10: ≥ 90% / 80% (stratum now 76%); plots with none: mean predicted ≤ 0.02 / 0.03, ≤ 5% / 10% above 0.10; bias in > 20% plots within ± 0.05 / 0.10 | herbaceous GV bias in non-dryland plots moves ≤ 0.02 |
| 3 Dead canopy | B6 test crowns, conifers (aspen exploratory): crown-level recall (coverage-weighted mean dead share over the crown's pixels ≥ 0.3), each crown weighted equally and reported by species; B6n false dead; site dead-canopy area vs mapped | recall ≥ 0.85 / 0.75; live canopy mean dead ≤ 0.03 / 0.05 and ≤ 5% of pixels > 0.3; area within ± 15% / 25% where mapping is complete | canopy GV in live crowns; ground NPV / soil unchanged |
| 4 Change, CRBU | B8 stable-ground Δ per fraction → minimum detectable change (MDC = p95 \|Δ\|); 2018 vs 2025 accuracy parity (B10 vs B1) | median Δ within ± 0.01 / 0.02; MDC ≤ 0.07 / 0.10; parity: bias difference ≤ 0.03; ≥ 60% of 2025-dead crowns with Δdead > MDC (the "no decrease" rule was dropped, see below) | SVD V-change vs herbaceous-GV change r ≥ 0.7 on non-canopy pixels |
| 5 SMR | Misfit; fraction plausibility; EM sensitivity; residual stability; (optional) utility | misfit median ≤ 0.03 and ≥ 90% of unmasked pixels < 0.03 (paper benchmark); any fraction outside [−0.05, 1.05] ≤ 5% / 10% (9% now on Task C); fraction r across EM permutations ≥ 0.98; residual-PCA basis principal angles < 10° between independent samples / years; stable-ground cross-year residual difference ≤ within-year neighbour difference | residual-PC CV balanced accuracy ≥ PC baseline (if run) |

*Cross-cutting guardrails (every run)*
- Pure-material recall on B4 / B5: NPV, soil, rock → own class ≥ 0.70.
- Ground NPV / soil (secondary): Task C NPV bias must not regress by > 0.03 from +0.12.
- Fit quality: share of pixels with bundle RMSE > 0.02; shade-fraction distribution by stratum.
- Spatial artifacts: median fraction difference across flight-line overlaps ≤ 0.03; tile-seam visual check on the prototype maps.

*To make it operational*
1. Label B3b (25 random cells), B3c (10 dryland_chm cells) and ~10 QA cells (user).
2. Plot benchmarks need no extraction: `data/raw/ESS-DIVE-Spectra/site_extraction_spectra_{2023,2025 (1),2026_06_29}.csv` hold per-pixel 2025 AOP spectra (x, y, shade) for every 2023 / 2025 / 2026 plot and the 2025 live tree / shrub crowns. Still to extract: every pixel ≥ 50% inside a shifted dead crown (B6; the refresh only pulled NDVI ≤ 0.4 candidates). ~~Re-select `wood_crown` candidates with the crowns shifted to the AOP frame~~ done 2026-12-30 (`refresh_crown_candidates.py`, below). Extract AOP spectra at B2 / B2b / B1t plots and B6 crowns (local reads work, ~10 s per 500 m block).
3. Define B8 for CRBU (bare pairs, conifer interiors, road centrelines).
4. `code/python/unmix_scorecard.py`: runs every available benchmark for a library / mode and appends to a committed scorecard log.
5. Baseline run with the current library; then freeze thresholds (adjust once, against noise floors, before any locked set is scored).

**Dead crowns (checked 2026-12-30).** 392 polygons, 18 sites (`tree_mortality/Json_Files/*_Crowns.shp`, digitized on the drone mosaics); species from the RTK stem points (`CHESS.gdb` `Tree_Mortality_Final`, 434 points, median RMS 0.25 m): PICO 112, ABLA 76, PSME 72, POTR 69, PIEN 63. Every stem point falls inside its crown.
- **Frame:** the crowns are in ground (drone / RTK) coordinates, not AOP. Shifting them over the 1 m AOP CHM to maximize height inside the crowns gives about (−1.25, +0.5) m at 12 of 18 sites, within ~1 m of the drone → AOP offset; the other 6 are low-CHM or few-crown sites where the CHM fit is unreliable. Applying the drone → AOP offset lowers crown-pixel NDVI for every conifer (PICO 0.57 → 0.43, PSME 0.54 → 0.38, ABLA 0.70 → 0.54).
- **Consequence for the library:** stage 1 selected `wood_crown` pixels in the raw frame. After the shift, 170 of 261 candidates are ≥ 50% inside a crown; 4 of the 13 library `wood_crown` members fall mostly off-crown (coverage 0, 0, 0, 0.28). Re-select with shifted crowns.
- **Size:** median crown 3.1 m²; 58% < 4 m², 82% < 9 m² (PSME median 13 m², others 2–4 m²). With 0.5 m residual misregistration, 160 crowns (41%) keep a pixel ≥ 75% inside: PSME 66, PICO 35, ABLA 24, PIEN 24, POTR 11. Two ALMO sites hold 70 of them.
- **Aspen:** dead POTR crown pixels stay green after the shift (median NDVI 0.73 vs 0.38–0.54 for conifers): open dead canopy over a green understory. At 1 m they read as GV-dominated, so the canopy-NPV definition of dead canopy can't see them. User (2026-12-30): open to another signal, but it's hard. Aspen is out of the locked obj-3 metrics; exploratory candidates: canopy GV deficit where CHM is tall (GV fraction vs the expected for live aspen at that height); NIR / canopy-structure shape in the SVD residual; 2018 → 2025 GV loss in aspen stands for the change objective. Only 11 usable aspen crowns, so any of these needs more aspen labels.
- **Refresh (2026-12-30):** `code/python/refresh_crown_candidates.py` redoes the `wood_crown` candidates with the shifted crowns, without re-running stages 1–4b for anything else: stage-1 crown branch on the 21 tiles the crowns touch → 360 pixels (new point_ids from 900001) → local spectra (exact NDVI match to stage 1) → 4a tests → `review_keep` = auto_keep & ≥ 75% of the pixel inside one crown & not at a locked test site. 162 kept (ALMO 104, CRBU 40, UPTA 18; was 128 in the old frame), 134 held out as test-site pixels; the 261 old rows stay as `superseded_crown_frame`. One snag-rule `wood` candidate touching a test crown is dropped too. Backups in `crown_refresh/backup/`. Library chain rebuilt (2025: 272 rows; wood_crown k = 4 per domain).
- **Canopy green purity (2026-12-30, user request).** Stage 1's NDVI ≤ 0.4 let live foliage through. On a scale 0 = median in-situ wood target, 1 = median conifer candidate (max of the ~680 nm chlorophyll and ~1200 nm leaf-water depths), the kept crown pixels had median 0.20 (p90 0.33), the snag-rule wood pool 0.13; 4 of the 12 wood_crown members were 0.27–0.36. ABLA and PIEN crowns sit near 0.23 even when dead (fine twigs, arboreal lichen, understory at 1 m), so a strict cut leaves PSME / PICO only: ≤ 0.15 keeps 41 crown pixels (CRBU 2), ≤ 0.20 keeps 80 (ALMO 56, CRBU 14, UPTA 10). `build_endmember_library.py --canopy-green-max 0.20` (default; in `load_pool`, so every pool script and 2018 use it) for wood and wood_crown. Rebuilt: wood_crown pools 40 / 18 / 10 → k = 3 / 3 / 2; wood pools lose 572 / 108 / 65 of their 2025 samples and 36 of 95 in 2018. Revisit the limit against the obj-3 scorecard (live-canopy false dead vs crown recall).
- **2018 follow-up:** the 3 linked 2018 `wood_crown` candidates were in the old frame and are retired; 2018 has no wood_crown bundle until the new candidates are linked (`link_endmember_library.py points` → `extract` → `link` for point_id ≥ 900001; local reads work). Needed for dead-canopy change.
- **Files:** `data/small_reference/dead_crowns_2025.csv` (all 392: site, shapefile FID, species from the stem points, area, shift into the AOP frame, usable pixels with and without 0.5 m jitter, split). The polygons stay on the lab Drive; translate each by its `shift_e`, `shift_n`.

**Scorecard baseline (dev sets only, 2026-12-30).** `code/python/unmix_scorecard.py` (prototype stage-5 unmixing: domain bundle NNLS, implicit shade, canopy members where CHM ≥ 2 m, dryland row in the class-map dryland stratum, fill bands dropped); log `data/small_reference/unmix_scorecard_log.csv`, proposed thresholds `scorecard_thresholds.csv` (not frozen). Benchmarks built by `build_benchmarks.py` (`crowns`: 2,045 dead-crown pixels; `stable`: 845 bare + 1,248 conifer CRBU pairs) and `link_endmember_library.py sync` (new crown candidates linked to 2018).

| Objective | Metric (dev) | Value | Proposed min | |
|---|---|---|---|---|
| 1 grass/forb | plot bias / MAE / r / slope (127 plots ≤ 10% woody) | +0.085 / 0.142 / 0.83 / 0.82 | 0.05 / 0.14 / – / 0.8 | bias FAIL (CRBU +0.10, ALMO +0.04, UPTA +0.06) |
| | drone cells GV bias / r (64) | +0.053 / 0.79 | 0.05 / 0.75 | bias FAIL (just) |
| 2 dryland | plots > 20% detected (pred > 0.10) | 0.41 (7 / 17) | 0.80 | FAIL |
| | bias in > 20% plots; none-plots mean | −0.29; 0.031 | 0.10; 0.03 | FAIL; FAIL (just) |
| | drone dryland cells bias / r (20) | −0.15 / 0.03 | – | no skill |
| 3 dead canopy | crown recall at 0.3 (71 conifer crowns) | 0.92 (every species ≥ 0.90, UPTA 0.83) | 0.75 | pass |
| | live crowns mean dead (198); live pixels > 0.3 | 0.091; 0.081 | 0.05; 0.10 | FAIL; pass |
| 4 change | conifer p95 \|Δ\| GV / NPV; mean Δ | 0.073 / 0.065; −0.005 | 0.10 | pass |
| | bare p95 \|Δ\| GV / NPV / soil; mean Δ | 0.30 / 0.22 / 0.42; +0.02 / +0.03 / −0.04 | 0.10 | FAIL: ground fractions swap between years |
| 5 SMR (provisional EMs) | misfit median; share < 0.03; outside [0, 1] | 0.022; 0.69; 0.086 | 0.03; –; 0.10 | pass (paper: ~90% < 0.03) |
| guard | Task C NPV bias; pure NPV / soil / rock own class | +0.08; 0.74 / 0.82 / 0.58 | 0.15; 0.70 | rock FAIL |

- **Reading:** dead canopy is close to ready; the canopy change floor is ~0.07. Dryland is the weakest objective (the class-map stratum plus a single crown-median EM gives almost no skill on drone cells). Bare-ground fractions are not year-stable (p95 0.3–0.4): herbaceous change on sparse ground can't be read below that until fixed. Herbaceous GV is over-predicted by ~0.08, mostly CRBU.
- **Threshold changes proposed before freezing:** stable-ground median Δ is degenerate (most bare pixels are 100% soil both years) → use |mean Δ| ≤ 0.02 instead. Add a known-change check: pixels of 2025 dead crowns (most were live in 2018: median 2018 ↔ 2025 angle 26°) should show Δdead > MDC. Others unchanged.
- **2018 crowns:** linking the new crown candidates to 2018 kept 4 of 39 (they changed); 2018 has no wood_crown bundle and relies on the snag `wood` pool.

**Dryland benchmark and library review (2026-12-30).** Neither is adequate yet:
- *Library:* one row, the median of 17 crown-footprint means (Artemisia 13, Purshia 4; 7 from Spring Creek); median crown 2 m², so footprints mix interspace; 4 of the 17 crowns are at locked test sites (leak). Dryland is modelled almost as well by herb + litter (see "Dryland-shrub endmember").
- *Test sets:* 2025 plots > 20% dryland: dev 17 (ALMO 10, CRBU 6, UPTA 1), test 11 (ALMO 7, CRBU 4, UPTA 0); a detection rate on 17 has a ±0.2 95% CI. The class-map stratum is circular on every field plot (all were classifier training data); only drone cells are independent. Existing drone dryland cells: 30, true dryland mean ~0.2 (max 0.64); 8 of the 10 locked `dryland_chm` cells are at dev sites and the 2 CRBU ones hold no dryland. Unused positives: 2026 supplemental 38 plots > 20% (ALMO / UPTA), 2023 vegmap 21 (CRBU), same circularity caveat.
- *User note:* lidar CHM (and, in practice, drone CHM) under-represents short shrubs; many target plants read ~0 m. Don't stratify or gate dryland on CHM.
- **Task D (built 2026-12-30; forest screen added at the user's request):** lidar CHM max over the 3 × 3 cell < 2 m (removes forest cells, 829k of 1.68M pool pixels; never used to select shrubs). `build_drone_review.py sample-dry` → 90 3 × 3 m point-intercept cells (Task A labels and tools) at the 9 sites with dryland evidence (dev: AlmontSouth, SpringCreek, UpperUpper, SlideRockRoad, TaylorRiverRoadLower, TrailCreek; test: AlmontNorth, GothicTownsiteDryMeadow, OneMileUpper), 45 per split. Strata: Mahalanobis distance in 8-index space (3 × 3 mean) to the 111 pixels of dev-site dryland crowns, binned on the crowns' own distances (near ≤ their p75 = 13.5% of the screened pool, mid ≤ 1.5 × p99, far) × drone green (< 0.25, 0.25–0.5, > 0.5); 5 per split × stratum, ≥ 6 m apart and from Task A cells. Page tab "D · Dryland" lists cells in a fixed shuffled order with the stratum hidden; QA 9. `apply` → `drone_dryland_cells_2025.csv`.
- **After labelling:** obj-2 primary benchmark = Task D (dev / test by site) + Task A dryland cells; rebuild the dryland endmember from dev-site drone cells (pixels ≥ 80% dryland as members, or regression to 100% cover); drop the 4 test-site crowns from the crown median; a dryland presence model (spectral, no CHM) to replace the class-map stratum. Obj-2 thresholds stay unfrozen until then; freeze objectives 1, 3, 4, 5 and guards now (needs per-objective freezing in the scorecard).

**Task D results and a drone-regression dryland endmember (2026-12-30).** 90 / 90 cells labelled (QA pending). Dryland sunlit share: max 0.52; > 0 in 47, ≥ 0.2 in 23, ≥ 0.3 in 11, ≥ 0.4 in 3. Strata worked: dev "near" mean 0.18 (12 / 15 with any) vs "far" 0.02 (5 / 15); test cells with any dryland: 24. AOP spectra: `extract_drone_pixels.py --drys` → `drone_dryland_spectra_2025.parquet` (3 × 3 pixels per cell, local).
- **No pure pixels needed.** Pure 1 m sage pixels hardly exist (open crowns, stems, self-shadow). Instead the dryland spectrum is solved from mixed cells with known drone fractions: per band, NNLS of the 3 × 3 cell spectrum on (GV, dryland, NPV, mineral) all-point fractions, shadow as a zero spectrum; dev-site cells of Tasks A + D (117). The result is 7.4° from the crown median, NDVI ≈ 0.42 (sage range), brighter in VIS / SWIR (silvery foliage; the crown median mixes interspace).
- **Leave-one-dev-site-out on the dev cells:** with the stratum, regression EM bias 0.00, r 0.40, heavy-cell (> 0.2) detection 0.55, none-cells > 0.10 9% (crown median: −0.03, 0.36, 0.40, 8%). Available everywhere: r 0.43, detection 0.70, but 27% false presence.
- **Presence, spectra only:** RF on 12 PCs of brightness-normalized 3 × 3 spectra, dryland ≥ 0.10, leave-one-site-out AUC 0.72 (117 cells, 40 positive); recall 0.70 at 39% false positive. The class-map stratum: recall 0.65, false positive 0.32. Separability, not endmember purity, now limits objective 2.
- **Implications:** adopt the regression EM (dev sites only; 2018 needs its own: the drone is 2025-only, so the linked-crown route or a gain-scaled 2025 EM, to be tested on stable sage). More labelled mixed cells help both the regression and a presence model more than pure-pixel hunting. Candidate extra covariates for presence: topography (slope, aspect, elevation, wetness), neighbourhood texture, snow-free DOY, the classifier's probabilities. Consider reporting dryland cover at 3 m or coarser, where errors average.

**2026 supplemental plots as a dryland benchmark (user suggestion, 2026-12-30).** They target dryland systems: 106 plots (ALMO / UPTA, 0.5–3 km from the drone sites, so independent of them), dryland share > 0 in 58, ≥ 0.2 in 41, ≥ 0.4 in 22, ≥ 0.6 in 8, max 0.90 (drone cells: max 0.52); species A. tridentata 31, Purshia 13, Chrysothamnus 15, A. cana 5. Per-pixel 2025 AOP spectra exist (`site_extraction_spectra_2026_06_29.csv`, 1–6 pixels per ~1 m² plot; 104 usable).
- **The spectrum is confirmed independently:** an NNLS regression on the plots' cover composition gives a dryland spectrum 1.7° from the drone-cell one (darker: no shadow term, so it carries average shade).
- **A much harder test, which the current approach fails** (exploratory, all 104 plots, before the split): calibration slope 0.14–0.30, r 0.16–0.51, detection of > 20% plots 0.55–0.71 across EMs (crown median / drone regression / plot regression) and stratum or everywhere. Unmixing hands most of the sage canopy to GV and NPV. The best figure (crown median in the stratum, r 0.51) is inflated: the class-map stratum catches 96% of these plots because they trained the classifier (and 41% of no-sage plots).
- **Split** (`data/small_reference/benchmark_plots_2026_split.csv`): 500 m blocks (21), a third held out, balanced by domain and dryland: test 33 plots / 7 blocks (12 > 20%, 7 ≥ 40%), dev 71 / 14 (26 > 20%). B2b (obj 1) now uses only the test blocks as locked; the dev blocks are dev for both objectives.
- **Obj-2 benchmarks:** locked = Task D test cells (24 with dryland) + 2026 test blocks; dev = Task A / D dev cells + 2026 dev blocks. Score without the class-map stratum (circular on every field plot) or with a non-classifier presence model.
- **Method implication:** per-pixel forced-EM unmixing can't recover sage cover (slope ~0.3). Next: a supervised dryland-cover model (spectra, plus topography / texture covariates) trained on dev cells + dev plots, scored on both locked sets; and a MESMA-style constrained alternative. Fit endmembers on dev only (the exploratory fits above used all plots and must not enter the library).

**Supervised dryland cover model (2026-12-30).** `code/python/dryland_cover_model.py train` (dev only) / `score` (locked; refused until obj-2 thresholds are frozen). Samples: Task A cells (minus the locked `random` / `dryland_chm`), Task D cells, 2025 meadow plots, 2026 plots (≤ 6 pixels per plot); target = dryland share of the non-shadow surface; split by site (cells, 2025 plots) or 500 m block (2026). Features: 12 PCs of the brightness-normalized spectrum, log brightness, NDVI, CAI, NDLI, red edge, SWIR ratios, VIS/NIR; terrain from the 2025 lidar DTM (elevation, slope, northness, eastness; 5 × 5 m). No CHM. Random forest; leave-one-group-out CV on 343 dev samples in 25 groups. Outputs `data/derived/dryland_model/`.

| Dev CV | r | slope | bias | detect > 20% | none > 0.10 |
|---|---|---|---|---|---|
| RF, spectra + terrain | 0.57 | 0.33 | +0.006 | 0.80 | 0.29 |
| RF, spectra only | 0.51 | 0.31 | +0.007 | 0.73 | 0.29 |
| RF weighted by cover class / gradient boosting / two-stage | 0.52–0.54 | 0.34–0.37 | | 0.71–0.86 | 0.19–0.38 |
| Site / block means (19 groups ≥ 4 samples), RF + terrain | **0.84** | **0.76** | +0.015 | – | – (MAE 0.042) |

- Elevation is the top feature (dryland sits low); spectral PCs 6–8, VIS/NIR and the 1650/2200 ratio follow. Terrain adds ~0.06 r.
- Per-sample compression is a signal limit (no learner fixes it) plus truth noise (1 m² plots vs 1–6 pixels, ~0.5 m misregistration, visual cover), which attenuates a slope against truth. Aggregated, the pattern is well captured.
- **Proposal for obj 2:** report dryland cover at an aggregated scale (e.g. 10–30 m, or stand / site summaries), not per 1 m pixel; obj-2 metrics on locked groups at both scales: per-sample (r ≥ 0.5) and group mean (r ≥ 0.75, slope 0.7–1.3, MAE ≤ 0.05). The model replaces the class-map stratum and forced dryland EM for objective 2; whether the dryland EM stays in the unmixing (to keep sage out of GV / NPV) is a separate question for objective 1.

**Thresholds frozen (2026-12-30, user approved; locked sets not yet scored).** `scorecard_thresholds.csv`, all `frozen = True`. User decisions: dryland reporting stays **per pixel** (the model is applied to the 3 × 3 m mean around each pixel, matching its training footprint); obj-2 thresholds = dryland-model per-sample r ≥ 0.5 and group-mean r ≥ 0.75, slope 0.7–1.3, MAE ≤ 0.05 (detection / false presence and the unmixing dryland numbers are logged as diagnostics); obj 4 uses |mean Δ| on stable ground (the median was degenerate) plus a known-change test on the CRBU 2025 dead crowns re-read in 2018 (`build_benchmarks.py crowns18`, 656 pixels). Obj 1 now pools the 2025 plots with the 2026 plots (dev blocks for dev; test blocks + all 2023 vegmap plots for locked).
- **Dev v2 run:** obj 1 bias +0.069 (FAIL; CRBU +0.10), MAE 0.139, slope 0.89; cells GV bias +0.053 (FAIL), r 0.79. Obj 2 (model) per-sample r 0.57, group r 0.84, slope 0.76, MAE 0.042: all pass. Obj 3 recall 0.92, live crowns mean dead 0.091 (FAIL). Obj 4 conifer passes; bare-ground mean Δ NPV +0.026 / soil −0.045 and p95 0.22 / 0.42 FAIL; known change: 70% of 27 dev crowns gained dead share > MDC (pass), but 22% lost more than MDC, so "no decrease" (≥ 0.95) FAILS.
- **Decided (user, 2026-12-31): "no decrease" dropped.** Crowns already dead in 2018 shed needles and fine twigs by 2025, exposing understory, so dead share can legitimately fall. The share with Δdead ≥ −MDC is still logged as a diagnostic, with no threshold; only "increase > MDC" (≥ 0.60) is scored.
- **Locked run held** until the methods for a milestone are settled: each look at the locked sets spends them.

**Secondary (ground NPV / soil), demoted 2026-12-30:** member review moved the bias by 0.003; ground NPV precision is weak (r ≈ 0.1). Ship ground NPV / soil flagged. Kept, at low priority:
- Pick round 2 (user) and pick extraction (Claude, then Hub): snap to pixel centre, `extent_m` expansion, 2018 gain, site grouping.
- Bundle review NPV round 2 (51 pending) and a short soil pass; `reason` for the round-1 drops (`noise` especially).
- Candidate rule fixes in `prune_endmember_candidates.py`: rule-sourced NPV `cr_angle` ≤ ~7.5° and an NPV (not lichen) CR match for litter and wood; crowns exempt. 4c `--out-max` 0.02 → ~0.005–0.01; seed 4c with reviewed keeps; noise / terrain-artifact filter for canopy pools once tagged cases exist.
- Apply the 2025 bundle decisions to the linked 2018 pools (no `bundle_review_2018.csv`).
- If the overlap needs it: SWIR-2 weighting; MESMA one-endmember-per-class; 4f sub-bundles only in open meadow and talus strata.

**Open questions for the user:**
- Frame herbaceous change as condition-dependent (two snapshots can't separate weather / phenology from trend), or normalize on stable references?
- Dead canopy: standing dead trees only, or dead shrub canopy too? (Dead aspen: exploratory, out of the locked metrics; see "Dead crowns".)
- Lift the classifier hold for the dryland stratum?

**Later**
- Dryland shrub: canopy-pure endmember from the Task A digitized cover (regress to 100%); direct cover / presence model to replace the class-based stratum.
- Decisions: soil and rock reported separately or as "mineral substrate"; geology stratifier (see "Open decisions").
- Drop the NEON fill bands at the next classifier PCA refit.

**Done**
- Stages 1–3, 3b in-situ ingest, 3c ground → AOP bridge, 4a automated pruning, 4b cluster review (2026-12-15 → 18).
- 4c bundle pruning: `endmember_library_2025.csv`, 261 rows (2026-12-19).
- Drone labelling Task A (cells) and Task B (360 substrate pixels); AOP spectra at labelled pixels and cells (`extract_drone_pixels.py`, Hub) (2026-12-18 → 22).
- 4d linked 2018 library: all candidates linked, co-registration checked (no shift needed), uniform radiometric gain found and applied; `endmember_library_2018.csv`, 109 rows (2026-12-19 → 21).
- 4e cross-year variants `none` / `class` / `total` (2026-12-22).
- Dryland-shrub stratum-only row in both years (2025 crown median; 2018 gain-corrected, Hub `dryland-extract`) (2026-12-22).
- Drone pixel and cell test: NPV bias sits in dark, rough and vegetation-mixed substrate (2026-12-22).
- User decision: soil and NPV stay separate in the plot-scale product (2026-12-22).
- 4f substrate sub-bundles + leave-one-site-out CV: the library alone trades plot-cell bias for pure-NPV accuracy, on thin evidence (2026-12-22).
- Pick template `data/small_reference/endmember_picks_template.gpkg` (`make_endmember_pick_template.py`) (2026-12-27).
- Pick round 1, heads-up on the 2025 mosaics (user, 2026-12-27/28): 44 mineral picks, all confidence 3 but one: rock_outcrop 17, gravel_talus 14, soil_light 7, soil_dark 5, soil_mid 1 (ALMO 16, CRBU 23, UPTA 5). No NPV yet; `site` not filled.
- NPV bundle review round 1 (user, 2026-12-29): 36 keep, 33 drop of 69; applied, 2025 library rebuilt (259 rows; NPV 67, of which 40 are new and pending). See "Bundle member review".
- Drone Task C sampled and built: 359 substrate pixels for 4×4 point-intercept fractions (2026-12-29). See "Drone labelling".
- Drone Task C labelled (user, 2026-12-30): 317 of 359 pixels. Pure NPV / soil / rock separate spectrally; the NPV bias is structural.
- Library change (2026-12-30): lichen_rock → soil; wood / wood_crown → `stratum = canopy`. Task C NPV bias +0.20 → +0.12, drone cells +0.13 → +0.06. Commit e0392fa.


## Stage 1 rules (r1 → r4, 2026-12-15/17)

- **Inputs:** the staged `indices_v1` / `qa_v1` tiles (or windows of the
  assembled COGs), the CHESS25 CHM, and SDP R3D018 landcover.
- **Thresholds** come from index quantiles by landcover class on 10 CRBU 2025
  tiles. Some examples:
  - water: L2 ≈ 0.1
  - soil/rock: CAI ≤ 0
  - litter: CAI ≥ 0.015
  - wood roofs: CAI reaches 0.04, hence the exclusion of buildings
- **Purity:** a pixel must pass its rule over its whole 3×3 neighbourhood
  (plus-shaped for snags).
- **Thinning:** at most one candidate per 20 m cell and 25 per subclass per
  tile.
- **Built surfaces:** all classes exclude pixels within 15 m of mapped
  buildings or pavement, and `dist_built_m` is kept for review. NPV wood must
  be in forest landcover, because tall NPV in town was rooftops.

**r2 (2026-12-15), re-checked domain-wide:** pixel distributions on 132 tiles spread over
CRBU 2025, by landcover × elevation band (flights DOY 178–188).

| Change | Why |
|---|---|
| snow: L2 ≥ 8 → ≥ 4, NDWI ≥ 0.2 → ≥ 0.4 | Late-June snow is aged: L2 is mostly 6–8, and L2 ≥ 8 kept only ~2% of it. NDWI is bimodal for bright alpine pixels (rock < 0, snow 0.5–0.8). This takes snow from 0 candidates to plenty above 3500 m. |
| new `herb_alpine` (≥ 3500 m, NDVI ≥ 0.75) | The 95th-percentile NDVI of alpine meadow is 0.79 at 3500–3800 m and 0.65 above 3800 m, so `herb` (≥ 0.85) never samples alpine turf. |
| `litter` split at 3500 m, adding `litter_alpine` | Above treeline, CAI > 0 with low NDVI is likely lichen-covered rock, which has the same index signature. Kept apart; decide from the spectra in stage 4. |
| NPV `wood`: slope ≤ 40° | A quarter of the passing pixels were on slopes > 52°: cliff artifacts in the CHM. Evergreen pixels above 3800 m with CHM ≥ 3 have NDVI 0.19 and slope 72°. |
| `dem` column added | Allows stratifying by elevation in review and pruning. |

Rules checked and left unchanged:
- **conifer, deciduous tree, shrub:** the thresholds sit near the per-class median-to-75th percentile at every elevation band.
- **water:** median L2 0.15.
- **soil:** median NDVI 0.10–0.14 on rock above 3200 m.

The soil bundle is dominated by alpine talus: 23–42% of sunlit pixels above 3500 m pass, against about 1% below 2900 m. Stratify soil by elevation or geology when pruning, so the low-elevation shale soils aren't swamped.

**r3 (2026-12-16): NPV re-grounded on dead-tree crowns.** Review of the r2 pool found
that NPV litter was mostly bright rock outcrop.

Ground truth came from 392 mapped standing-dead crowns at 18 sites (2025 tree-mortality
survey: PICO, ABLA, PSME, PIEN, POTR):
- 291 sunlit pixels with NDVI ≤ 0.4 and more than half the pixel inside a crown, from 88 crowns
- CAI does not separate them from the r2 litter: both are about 0.027, so rock here shows a CAI > 0 signature
- ARVI does separate them, because rock is strongly red-sloped. At matched NDVI (0.20–0.32), dead crowns have ARVI 0.14 and r2 rock-litter has 0.07; the ARVI/NDVI ratio is 0.57 vs 0.22.
- The 349 2025 meadow plots show no ARVI shift with NPV cover at fixed NDVI (coefficient −0.004 per 100% NPV), while CAI rises with NPV (+0.035). An ARVI floor therefore removes rock without penalizing real litter.

Rule changes:

| Change | Effect |
|---|---|
| All NPV rules: ARVI ≥ 0.10 | Keeps 92% of dead-crown pixels and 11% of r2 rock-litter |
| wood: NDVI ≤ 0.35, CAI ≥ 0.010 (was ≤ 0.30 / ≥ 0.015) | Matches dead-crown 10th/90th percentiles; crown pixels mix in some green |
| `--dead-crowns`: new subclass `wood_crown` (source `crown`) | Every sunlit pixel with its centre in a crown, NDVI ≤ 0.4, CHM ≥ 2. No 3×3 test: crowns are 2–14 m² |

Effect on 7 rock- and crown-heavy CRBU tiles:
- litter: 154 → 53 (on rock/bare landcover: 137 → 41)
- litter_alpine: 100 → 6
- wood: 19 → 35
- wood_crown: +16

The crown files are lab data and are not in the repo. Pass the folder of `*_Crowns.shp` files with `--dead-crowns`.

**r4 (2026-12-17): soil and NPV rules re-grounded on the in-situ ASD targets.**
Stage-1 indices were recomputed from the in-situ target means (NEON 2025 bands).

| In-situ check | Finding |
|---|---|
| Local soils | NDVI 0.14–0.24 (10th–90th pct). The r1–r3 soil rule (NDVI ≤ 0.12) kept 0 of 29 soil targets, only rock. This is why the soil pool was talus. |
| Bare soil and rock | Never CAI > 0 (90th pct −0.005 / −0.012) or NDLI > 0.004. ARVI ≤ 0.07. |
| NPV | ARVI spans −0.07 to 0.29, so the r3 floor (≥ 0.10) kept 9% of litter and 6% of wood. CAI and NDLI separate NPV from bare ground instead. |
| Lichen | Overlaps litter on every index (CAI 0.04, ARVI 0.10). It can't be split in stage 1. |

| Rule | r4 | In-situ pass rate (r3 → r4) |
|---|---|---|
| soil | NDVI ≤ 0.25, ARVI ≤ 0.05, CAI ≤ 0, NDLI ≤ 0.005 | soil 0 → 86%, rock 88 → 94%, leaf 22 → 0%, NPV 0% |
| NPV ground | NDVI ≤ 0.35, CAI ≥ 0.010, NDLI ≥ 0.005, ARVI ≥ 0 | litter 9 → 31%, wood 6 → 44%, rock 6 → 6% |
| NPV wood | as ground, but NDLI ≥ 0 (dead-crown pixels: NDLI 0.003–0.021) | — |

New subclasses:
- **soil** splits into `soil_open` (non-bare landcover), `soil_bare` (rock/bare
  landcover) and `soil_alpine` (≥ 3500 m). The per-tile cap then keeps
  low-elevation soils from being swamped by talus.
- **NPV litter** excludes rock/bare landcover. NPV-like pixels there become
  `lichen_rock`, since bare rock never has CAI > 0 in situ. Stage 4 labels them
  against the in-situ lichen targets.

Effect on the 7-tile r3 test set:
- **litter:** on rock/bare landcover 41 → 0; on meadow and understory 12 → 79.
- **lichen_rock:** 110 new.
- **soil:** 112 → 319 (open 86 / bare 133 / alpine 100). Median NDVI 0.09 → 0.15,
  which matches the in-situ soils.
- **wood:** 35 → 41.

Full r4 run, 2025 (CRBU / ALMO / UPTA). GV, shade, snow, water and wood_crown are unchanged from r3.

| Subclass | r3 | r4 | Median NDVI / CAI |
|---|---|---|---|
| soil (r3 `soil_rock`) | 8947 / 2044 / 3492 | — | — |
| soil_open | — | 6742 / 4171 / 2372 | 0.15–0.18 / −0.02 |
| soil_bare | — | 8536 / 4529 / 2326 | 0.13–0.17 / −0.02 |
| soil_alpine | — | 4822 / 604 / 3467 | 0.13–0.17 / −0.02 |
| litter | 1010 / 2297 / 583 | 3843 / 4672 / 1728 | 0.30 / 0.02–0.03 |
| litter_alpine | 80 / 18 / 477 | 1517 / 248 / 1728 | 0.31 / 0.02 |
| lichen_rock | — | 1927 / 1154 / 1169 | 0.26–0.29 / 0.02–0.03 |
| wood | 418 / 3816 / 526 | 737 / 4974 / 837 | 0.27–0.29 / 0.03 |

- 132 tiles were skipped because they fall outside CHM coverage.
- About 90% of `soil_open` and 70–80% of `litter` are on meadow landcover.
- ALMO litter includes 233 pixels on irrigated landcover, probably cut hay.
- Some `litter` sits on evergreen landcover with CHM < 0.5 m (240 / 678 / 228). These are probably canopy gaps; check them in QGIS.

**Shade check (2026-12-17).** Forest candidates almost always border mask-flagged
shade (within 2 m: wood_crown 100%, wood 93%, conifer 96%), because the JPL mask
flags only cast shadow. On 1,511 sampled candidates:
- More shaded neighbours dimmed `wood` by about 10% (L2 5.0 → 4.5). ARVI, NDVI,
  NDLI and CAI/L2 did not change: a uniform drop in brightness, which the shade
  endmember absorbs.
- Crown pixels bordering shade are the *brighter*, less green snag faces.
- Shaded pixels have a median L2 of 0.29; NPV candidates have a 10th percentile of 2.6 or more.

So shade adjacency is recorded as `shade_n3` / `shade_frac5`, not filtered.
Stage 4 tests whether shade-adjacent candidates prune worse. If they do, add a
brightness floor (L2 ≥ 2.0) for NPV and GV tree candidates. r4 does not include one.

**First test, r1** (8 southern CRBU 2025 tiles):

| Class | Subclass | Candidates | Landcover | Median indices |
|---|---|---|---|---|
| GV | conifer | 165 | — | NDVI 0.83 |
| GV | deciduous tree | 100 | — | NDVI 0.91 |
| GV | herb | 163 | — | NDVI 0.89 |
| GV | shrub | 54 | — | NDVI 0.89 |
| NPV | litter | 108 | mostly rock/bare | NDVI 0.23, CAI 0.033 |
| NPV | wood | 38 | all evergreen | CHM 6.6 m |
| Soil/rock | — | 83 | — | NDVI 0.10, CAI −0.015 |
| Water | — | 41 | — | L2 0.10 (earlier run) |
| Snow | — | 0 | — | none at these elevations |

## Stage 3 on the Hub

1. On the Hub, pull the branch. Upload the three stage-1 GeoPackages (about 66 MB) to `data/derived/endmembers/` with the JupyterLab file browser.
2. Run, from the repo root (resumable: rerun the same command after an interruption):
   ```bash
   python code/python/extract_endmember_spectra.py --domains CRBU ALMO UPTA --workers 8
   ```
3. Download `endmember_spectra_<D>_2025.parquet` (one per domain) and `endmember_spectra_2025_wavelengths.csv`.

- **Size:** 165k candidates and roughly 0.5 GB of output. Each worker holds one block of at most 0.45 GB, so 8 workers fit on a Large server.
- **Speed:** locally (outside AWS), 2 UPTA tiles took 1.3 min with 2 workers. 1,131 tiles should take well under an hour on the Hub.
- **Checks:**
  - The log reports `ndvi1` (the pixel) against the stage-1 `ndvi`. On the test tiles they match exactly (r = 1.000), so the candidate and store grids line up.
  - A coordinate that is off the store grid stops the run.
- **Server:** Large (8 CPU / 32 GB), `--workers 8`. The run is limited by reads and decompression, not memory.
- **Resume:** finished tiles are skipped and an in-progress tile is redone. Delete `endmember_spectra_<D>_2025_parts/` after rerunning stage 1, because parts are keyed by tile only.
- `--classes` drops classes (for example `shade_check`, 21k points) if time is short.

## Stage 4a: automated pruning (2026-12-17)

`code/python/prune_endmember_candidates.py` runs locally in about 15 s. Inputs are the stage-3 spectra; the endmember spectrum is the candidate pixel.

**Bands:** 400–2400 nm, minus the water windows, minus NEON's bad-band fill. The store holds −0.01 in every pixel at 384–399, 1360–1405, 1801–1966 and 2452–2512 nm. The script detects these from the data. 343 library bands remain; 321 are used for the in-situ match, which stops at 2290 nm.

| Flag | Rule |
|---|---|
| `qc_neg` | > 5% of library bands below −0.005 (not water) |
| `outlier` | spectral angle to the domain × subclass median > median + 3 MAD |
| `impure` | 3×3 purity angle > median + 3 MAD (not `wood_crown`) |
| `conflict` | the full-spectrum in-situ match is the wrong family, AND (NPV and soil) the SWIR-2 match is too |
| `insitu_ambiguous` | only one of the two matches is the wrong family. These are kept and reported per cluster. |

`auto_keep` = no flag and not `shade_check`. The kept candidates are clustered per domain × subclass (PCA 10 + k-means, k ≤ 15).

**In-situ matching: the debugging record**

The first version showed every candidate about 7.7° from its nearest in-situ target, whatever its class. That was not an AOP vs ASD offset:
1. **Fill bands (the cause).** 1951–1966 nm hold −0.01 but sit outside the 1800–1950 water window, so they entered every angle. SWIR-2 alone differed by 14° for every class; from 1970 nm it is 1.6°. With fill bands dropped, candidates sit 2–4° from their nearest target. The in-situ targets also differ from each other by 4–14° within a class.
2. **Rounded wavelengths (a real bug, small effect).** `data/raw/ESS-DIVE-Spectra/wavelengths_2025.csv` stores µm to 3 significant figures. Above 1000 nm, band centres are rounded to 10 nm: errors up to ±5 nm, and neighbouring bands share a centre. The in-situ ingest now resamples to the exact store centres and FWHM (`data/small_reference/neon_aop_2025_wavelengths.csv`). Angles changed by < 0.1°, in-situ index values by at most 0.013. The r4 rule pass rates are unchanged.

With the fix, the full-spectrum match is coherent: GV → GV about 100%, soil → mineral about 90%, NPV → NPV or lichen 90–95%. The SWIR-2 absorption-depth match (continuum-removed, 2000–2290 nm) is kept as a second opinion, because each test misfires where the other is strong:
- **Soils with a little green** (NDVI 0.17, CAI −0.013) match in-situ litter on the full spectrum, by about 0.4°. SWIR-2 says mineral for 95% of them.
- **ALMO dry wood** matches soil on the full spectrum. SWIR-2 says NPV for 96% of it.
- **The SWIR-2 match is not valid for GV.** Conifers match in-situ litter or wood: there are no conifer canopy targets.

**Result** (2025, 3 domains): 165,225 candidates → 132,952 `auto_keep` in 549 clusters.
- Most flags are `outlier` and `impure` (3–8% per subclass).
- `conflict` removes 0–1% of soil and no NPV.
- `insitu_ambiguous` marks 10–22% of soil and 10% of ALMO wood. Its share per cluster is in the cluster table, so review can drop whole ambiguous clusters.

Outputs, in `data/derived/endmembers/`:
- `endmember_prune_2025.parquet` (per candidate)
- `endmember_clusters_2025.csv` (per cluster, with 5 exemplar point ids)
- `endmember_cluster_spectra_2025.parquet` (cluster p10 / p50 / p90)

**Classifier side effect, not fixed (classifier on hold).** The 348-band classifier set includes 7 constant fill bands: 384–399 and 1956–1966 nm.
- After L2 normalisation they carry −0.01/brightness.
- PC11 and PC12 put about 35% of their squared loading on them.
- 2018 fills the same bands, so this adds no year artifact. It does put an inverse-brightness signal into PCs 11–12 through bands with no real data.
- Fix with the next PCA refit: drop the fill bands.
- The "~2 nm 2018 wavelength drift" also comes from the rounded CSVs. The exact store centres differ by 0.32 nm at most.

## Stage 4b: cluster review (2026-12-17)

`code/python/build_cluster_review.py` (page template: `code/python/review/cluster_review.html`).

```bash
python code/python/build_cluster_review.py build      # -> data/derived/endmembers/review/index.html
python code/python/build_cluster_review.py apply cluster_decisions_*.csv
```

- **`build`:** writes a local static page, with no server; open `index.html` in a browser. For each of the 549 clusters it shows:
  - size, elevation, landcover, purity, in-situ match and ambiguous share
  - p10–p90 spectra against the 3 nearest in-situ targets, optionally scaled to the cluster median
  - true-colour chips (41 m, 640/550/460 nm, fixed stretch) for 5 core exemplars (nearest the centroid) and 3 edge exemplars (farthest)
  - The chips come from the 2025 AOP store and are resumable. Locally they take about 8 s each per thread.
- **Decisions:** accept / reject / unsure, plus optional relabel and note, with keyboard shortcuts.
  - They save in the browser's localStorage and export as CSV, one file per reviewer.
  - Import merges CSVs, keeping the newer decision per cluster.
  - "Sort: ambiguous share" puts the clusters where the two in-situ tests disagree first.
- **`apply`:** merges any number of decision CSVs (newest per cluster wins) into `endmember_review_<Y>.parquet`, adding `review_decision`, `review_relabel`, `review_note` and `review_keep` (= `auto_keep` and accepted).

**Review outcome (2026-12-18, one reviewer, all 549 clusters):**
- 399 accepted, 74 rejected, 76 unsure. The rejection notes repeat two themes: shadow mixed in, and soil mixed with talus. Both are candidates for automated filters.
- Relabels (for example `deciduous_tree` → shrub) are stored in `review_relabel`, not yet applied to `class`.
- All 75 litter clusters were left unsure: brown litter and brown soil look the same in 1 m true colour.

**Litter is kept by spectrum, not by review** (`apply --purity-subclasses`, default `litter litter_alpine`):
- **Not soil:** litter CAI never overlaps accepted soil (litter p10 0.015, soil p90 −0.006). The 2000–2290 nm test calls no litter candidate mineral.
- **The real risk is green mixed in.** NDVI can't measure it: in-situ litter has NDVI 0.16–0.39 (p10–p90), the same range as the image litter (0.26–0.34).
- **Purity test:** two band depths that dead material lacks:
  - chlorophyll: 640–700 nm, against a 550–750 nm continuum
  - liquid water: 1150–1220 nm, against a 1080–1265 nm continuum
  - Each is scaled from 0 (median in-situ litter: 0.090, 0.010) to 1 (median accepted herb: 0.906, 0.145).
  - A candidate is kept when both are ≤ `--litter-gv-max` (0.10), and its cluster wasn't rejected.
- **Result:** 3,916 of 12,668 litter candidates kept: 3,243 litter and 673 litter_alpine. Alpine litter is thin, which is expected because dead alpine material decomposes fast.
  - Full-spectrum angle to the nearest field litter is 2.40° for kept candidates and 2.80° for removed ones.

## Stage 3c: ground → AOP bridge (2026-12-18)

`code/python/fit_insitu_bridge.py` pairs the 25 proximal plot spectra with the mean AOP spectrum of each plot's footprint pixels (2–28 pixels). The pixels come from the ESS-DIVE 2025 site extraction, so no S3 reads are needed.

- **Gain only.** Across plots, AOP vs ground r² is ≤ 0.21 in every band: the plots span a narrow reflectance range, and footprint and geolocation error dominate. An offset can't be fitted.
- **Median AOP / ground ratio** (smoothed with a 9-band running median): 0.80 at 450 nm, 0.86 at 550 nm, 0.88 at 670 nm, and 0.98–1.05 from 750 to 2290 nm.
  - The NIR and SWIR 90% bootstrap intervals include 1; the visible intervals exclude it.
- **The visible gain is canopy shading, not radiometry.** Applying the bridge moves flat surfaces away from the image candidates (angle to the 25 nearest kept candidates):

| In-situ targets | Raw | Bridged |
|---|---|---|
| soil, contact probe (n=26) | 1.38° | 1.67° |
| soil, proximal (n=3) | 1.11° | 1.57° |
| litter, contact probe (n=21) | 2.40° | 2.52° |
| litter, proximal (n=2) | 2.89° | 2.45° |
| litter, leaf clip (n=12) | 10.09° | 9.51° |

  - So in-situ material spectra are already on the AOP scale, within about 1.5–2.5°.
  - Use the bridge only to put proximal **plot** spectra on the AOP scale, for stage 6a validation.
- **Hybrid litter set:** `insitu_litter_hybrid_2025.csv` holds the 23 contact-probe and proximal litter targets, unbridged, with their match angles.
  - Leaf-clip items are excluded: single lab-measured leaves are about 10° from any image litter.
  - These go into the stage-5 hybrid library arm alongside the 3,916 image litter candidates.

## Stage 4c: bundle pruning (2026-12-19)

`code/python/build_endmember_library.py` runs locally in about 20 s.

- **Pools:** domain × subclass of `review_keep` candidates, after the review relabels (deciduous_tree and herb_alpine → `shrub`; soil_alpine and soil_bare → `rock`). Each pool is sampled to 2,000, stratified by stage-4a cluster.
- **Model:** the VIPER two-endmember model, x ≈ f·e + shade, with 0.2 ≤ f ≤ 1.05.
  - EAR = mean RMSE to the pool
  - MASA = mean spectral angle
  - in-CoB = pool spectra modelled at RMSE ≤ 0.015
  - out-CoB = share of other-class spectra in the domain modelled
- **Selection:** greedy coverage. Candidates with out-CoB > 2% are excluded. Each pick covers the most not-yet-covered pool spectra (ties go to the lowest EAR). It stops at 15, at 95% coverage, or when a pick adds < 1%.
- **Dryland shrub:** the median of 17 crown footprints (13 *Artemisia*, 4 *Purshia*), flagged `stratum_only`.
- **Not pruned:** the hybrid in-situ litter arm, which goes into stage 5 as is.

**RMSE threshold:**
- At 0.025, GV pools collapse to 1–2 spectra, and soil bundles model 15–20% of CRBU/UPTA NPV.
- At 0.010, soil pools hit the 15-spectrum cap at 55–80% coverage.
- 0.015 is the default.

**Result:** 261 endmembers. Coverage is the median of pool coverages.

| Class | ALMO | CRBU | UPTA | Coverage (min–median) |
|---|---|---|---|---|
| GV | 21 | 16 | 12 | 0.89–0.97 |
| NPV | 23 | 27 | 19 | 0.83–0.95 |
| Soil + rock | 43 | 46 | 36 | 0.84–0.91 |
| Snow | 3 | 4 | 5 | 0.95–0.96 |
| Water | 1 | 2 | 2 | 0.97–0.98 |

- Soil is the most diverse class at every threshold.
- The per-class counts are above the plan's 5–15. Bundle NNLS handles this; exhaustive MESMA (about 16 × 23 × 43 models per pixel) would need a further cut, which stage 5 decides.

**First check, bundle NNLS on the 349 meadow plots:**

| Comparison | GV bias | NPV bias | Soil bias |
|---|---|---|---|
| Field, non-dryland plots | +0.06 | +0.03 | −0.10 |
| Drone, 60 plot cells | +0.03 | +0.15 | −0.18 |

- Against field, NPV is better than with the one-per-class MESMA (+0.09). Soil is still missing.

Outputs:
- `endmember_library_2025.csv`
- `endmember_library_metrics_2025.parquet` (every sampled candidate)
- `endmember_library_2025_pools.csv` (per pool: k, coverage, and the share of other classes the bundle models)

## Dryland-shrub endmember (2026-12-18; in both years' libraries as a stratum-only row since 2026-12-22)

**Product definition (user decision):** the GV fraction is **live leaf** fraction. Some shortfall against field live cover, which counts the whole canopy outline including stems, is expected and acceptable in shrub stands.

**Group:** *Artemisia tridentata*, *A. cana*, *Chrysothamnus viscidiflorus*, *C. depressus*, *Ericameria nauseosa*, *Purshia tridentata*.
- They have similar leaves and canopy architecture, co-occur, and can't be told apart heads-up (*Artemisia* vs *Chrysothamnus*), so they're treated as one class.
- Herbaceous *Artemisia* (*A. frigida*, *A. dracunculus*, *A. campestris*) are excluded.
- **Current library gap:** stage 1's `shrub` rule needs NDVI ≥ 0.85, and these shrubs sit at 0.30–0.45. AOP sage crown pixels are about 20° from the nearest GV bundle median; other shrub crowns are 3.7°.

**Test:** an exploratory MESMA on the 349 2025 meadow plots.
- **Library:** one GV + one NPV + one soil endmember from the per-(domain, subclass) medians of `review_keep` pixels, with shade implicit.
- **Fit:** NNLS on 420–2290 nm without water or fill bands; GV fraction is shade-normalized.
- **Comparison:** GV fraction against field live cover. The leaf share is read from the Theil–Sen slope of the error against field dryland-shrub cover: a perfect live-leaf map under-reads by cover × (1 − leaf share).
- **Code:** the scripts were throwaway, outside the repo. Re-implement them with the sub-bundle.
- **Dryland endmember:** a forced fourth endmember.
  - **Image source:** the median of 17 2025 crown footprints (*Artemisia* 13, *Purshia* 4).
  - **In-situ source:** the mean of 3 sunlit proximal canopies (T0164 and T0177 *Artemisia*, T0179 *Chrysothamnus*).

| Dryland endmember used | Source | Implied leaf share (90% CI) | Bias, no dryland shrub | Bias, 1–20% | Bias, > 20% | Median abs error |
|---|---|---|---|---|---|---|
| nowhere (current) | – | 0.38 (0.21–0.55) | +0.036 | −0.08 | −0.23 | 0.113 |
| everywhere | image crowns | 0.78 (0.60–0.96) | +0.059 | +0.05 | −0.05 | 0.107 |
| map classes ≥ 10% dryland shrub | image crowns | 0.72 (0.53–0.90) | +0.050 | −0.01 | −0.085 | 0.106 |
| map classes ≥ 10% dryland shrub | in-situ canopy | 0.44 (0.28–0.62) | +0.037 | −0.07 | −0.23 | 0.111 |

- **Without the endmember:** dryland shrubs are modelled as herb + litter, with low fit error. The missing leaf goes to NPV: estimated NPV is about 0.5 in heavy-sage plots, against 0.15–0.30 in the field. This is a model-selection problem: fit error can't tell the explanations apart, so **adding the endmember as a regular GV option barely helps**. It wins in only 9–14% of sage plots.
- **Stratum:** the 2025 class maps (`{D}_class_3m_v1.tif`, majority over the plot footprint). It includes classes whose training plots average ≥ 10% dryland-shrub cover (`class_taxon_lists.csv`): the *Artemisia* and *Purshia* shrub classes, MD01–MD06, MD08, MD09, MD13, MD17 and MD18.
  - It catches 19 of 25 plots with > 20% dryland shrub, and also takes in 60 of 273 plots with none.
  - A sage-only stratum caught 8 of 14 heavy-sage plots. A strict sage stratum (≥ 15%) caught 2.
- **The in-situ canopies don't help.** The 2 sage canopies are 13° from the crown pixels. The image endmember leads.
- **Caveats:**
  - Only 25 plots have > 20% dryland shrub.
  - The 1 m² plots are compared with AOP footprints of 2–28 pixels, so the median absolute error is about 0.11 in every group.
  - The plots were classifier training data, so map capture elsewhere will be lower.
  - The crown-median endmember includes interspace and stems. Counting it as 100% GV flatters the 0.72 leaf share; the true share is probably between the two estimates.

**Plan:**
1. **Library:** add a `dryland_shrub` GV sub-bundle, used as a forced fourth endmember only in the dryland-shrub stratum. Use the 17-crown median until the drone-derived endmember exists.
2. **Drone labelling:** done by point intercept instead of polygons. The 30 dryland-shrub cells in Task A carry a `dryland_shrub` label, with no species (see "Drone labelling" below). The digitized cover gives:
   - **Per-AOP-pixel cover:** regress pixel spectra on cover and extrapolate to 100%, for a canopy-pure endmember.
   - **A direct dryland-shrub cover or presence model from AOP spectra:** this replaces the class-based stratum.
   - **A held-out half of the sites:** pixel-level validation.
3. **Canopy-to-leaf:** whatever conversion is left after the endmember is canopy-pure is a documented choice, not a fitted value.

## Bundle member review (2026-12-28)

Manual gut check of the selected bundle members (`endmember_library_<Y>.csv`), one at a time. A member models every pixel it fits, so one contaminated member spreads its error map-wide, and the 4c metrics (coverage, out-CoB, 3×3 purity) don't catch shaded rock called wood or litter over dark soil.

`code/python/build_bundle_review.py`:
- **`build`** (`--classes npv` by default) writes `data/derived/endmembers/bundle_review/index.html`. Per member:
  - chips: AOP true colour (41 m context, 11 m zoom), a CAI zoom (brown soil-like, teal NPV-like), and drone RGB + CHM (5 m at 1 cm) for the 11 NPV members inside a drone footprint
  - spectrum vs its pool's p10–p90, the nearest other-class candidate and the in-situ match (both scaled to the member)
  - NDVI, CAI, NDLI, a green proxy (0 = in-situ litter, 1 = herb), 3×3 purity, terrain
  - the other members of its bundle as thumbnails
- **Queue order:** the wrong-class share a member absorbs when the drone-labelled pixels and cells are unmixed (bundle NNLS). For NPV the top 35 of 69 carry 93% of it; 18 absorb none. The ranking only orders the queue; decisions come from the imagery and spectrum, so curation isn't tuned to the test it's judged on.
- **`apply`** merges exported CSVs (newest per member) into committed `data/small_reference/bundle_review_<Y>.csv`. `load_pool` reads it in every script that loads pools: `drop` removes the candidate, a relabel to a known subclass moves it (`--no-bundle-review` in `build_endmember_library.py` ignores it). Rebuilding the library brings in replacements, which show up as pending on the next `build`.
- 28 of the 69 NPV members have a green proxy above 0.10, the litter purity cut. Wood and wood_crown were never purity-filtered.
- **Drop reasons** (added 2026-12-29): mixture soil, mixture green, noise (note the nm range), shade, wrong class, built, other; keys 1–7 drop with that reason. Exported as a `reason` column.

**Round 1 (NPV, 2026-12-29): 36 keep, 33 drop.**

| Group | Kept | Note |
|---|---|---|
| wood_crown (mapped crowns) | 11/13 | |
| wood (rule) | 10/18 | drops not explained by any field |
| litter / litter_alpine | 6/16, 5/12 | 13 of 20 meadow-landcover litter dropped |
| lichen_rock | 4/10 | one keep relabelled to litter |
| UPTA / CRBU / ALMO | 4/19, 20/27, 12/23 | |
| first 35 by priority / rest | 18/35, 18/34 | queue order doesn't predict drops |

- **What separates them** (medians keep vs drop): `cr_angle` 5.7° vs 9.3° (p < 1e-5); CAI 0.044 vs 0.031; bundle soil confusion 0.003 vs 0.010; CR match in the lichen family 5 kept vs 16 dropped. Drops have lower EAR/MASA: they sit at the centre of their pools.
- **Reading:** the rules are loose (CAI ≥ 0.010; the CR test checks family only, and lichen is allowed for litter and wood; `cr_angle` is unused), and greedy coverage picks central, i.e. mixed, spectra from a contaminated pool.
- **Rules tested on these 69** (in-sample; leave-one-out accuracy of the `cr_angle` cut alone 0.77 vs 0.52 baseline):

| Rule | Keeps kept | Drops kept | Litter / alpine litter / wood pool surviving |
|---|---|---|---|
| `cr_angle` ≤ 7.5° | 33/36 | 11/33 | 59% / 44% / 87% |
| + NPV (not lichen) CR match | 30/36 | 8/33 | 50% / 32% / 83% |
| + CAI ≥ 0.035, crowns exempt | 29/36 | 8/33 | 31% / 9% / 46% |

  A higher CAI floor costs 90% of alpine litter; not recommended.
- **Noise (user observation):** high-frequency structure in some canopy spectra, possibly from the terrain step of the atmospheric correction. Not reproduced yet: band-to-band roughness (Savitzky–Golay residual) doesn't separate canopy keeps from drops and tracks CHM (ρ 0.72); residual O₂ / H₂O / CO₂ feature depths don't either. Needs tagged examples.
- **Rebuild after apply:** NPV 69 → 67 members, 40 new; 9 of the 36 keeps were not re-picked (still in their pools).

## Stage 4d: linked 2018 library (2026-12-19; results 2026-12-21)

**Why linked:** 2018 CRBU gets its own library, because the 2018↔2025 offset is mostly real greenness and phenology. Applying the 2018→2025 correction and the 2025 library would push canopy differences into the fractions. Instead of a fresh stage 1–4b pass with no in-situ or drone support for 2018, the 2025 review is transferred pixel by pixel.

`code/python/link_endmember_library.py`:

| Step | What it does |
|---|---|
| `points` | Every 2025 CRBU `review_keep` candidate: 52,736 points in 1,914 blocks, with the 2025 spectra embedded so the Hub needs only this file (116 MB). `--max-blocks N` keeps the bandwidth-limited greedy subsample (the first local design: 250 blocks, 9,728 points, 18%). |
| `extract` | Reads 2018 at those pixels, one bounding-box read per 500 × 500 block. Resumable, with retries. Per point: the centre pixel, the 3 × 3 mean, neighbourhood heterogeneity, and the angle from the 2025 spectrum to each of the nine 2018 pixels around it. `--shift DY,DX` re-reads 2018 offset by whole pixels. **Run on the Hub:** locally the virtual store gave about 19 MB/s on 2026-12-18 but about 0.4 MB/s on 2026-12-20. |
| `gain` | Per-band 2018/2025 radiometric gain: the median ratio over homogeneous, unchanged soil and rock pairs, refitted twice on pairs within their subclass angle threshold → `endmember_gain_CRBU_2018.csv`. Bands outside the library range keep gain 1. |
| `link` | Divides 2018 by the gain (`--no-gain` to skip), so the angle cut sees material change only and the 2018 library sits on the 2025 radiometric scale. **2018 imagery must be divided by the same gain before unmixing with it.** Logs a co-registration check first: on heterogeneous 2025 neighbourhoods, which of the nine 2018 offsets best matches the 2025 spectrum. A systematic net share beyond about ±0.15 toward one side means a whole-pixel misregistration; rerun `extract --shift`. Then for each pair: spectral angle, log brightness ratio, NDVI in both years. `linked_keep` = 2018 valid, angle ≤ the subclass median + 2 MAD (capped at 8°), and \|log ratio\| ≤ 0.4. The cut is per subclass because the paired angle includes 1 m geolocation error between flights. It writes `endmember_review_2018.parquet` and `endmember_spectra_CRBU_2018.parquet` in the stage-4c layout. |
| `build_endmember_library.py --year 2018 --domains CRBU --no-dryland` | Prunes 2018 unchanged (same RMSE and coverage rules). |
| `dryland-points` → `dryland-extract` → `dryland` | 2018 at the 4 CRBU 2025 dryland crowns (39 pixels; shrubs persist) plus the 3 2018 *Artemisia* crowns → a gain-corrected 2018 `dryland_shrub` median, with its angle to the 2025 CRBU median. Split so the Hub needs only a 4 KB points file: `dryland-points` (local, reads the raw site-spectra CSVs), `dryland-extract` (Hub, S3), `dryland` (local). |
| `pool` | The pooling test (below) → `endmember_pooling_2018.csv`. |

**Pooling test.** Hypothesis: the stable classes can share one bundle across years: soil, rock, conifer, water, lichen_rock and wood. Herb, shrub, litter and snow are expected to differ. For each subclass, using linked pairs that pass `linked_keep`:
- **Cross-year CoB:** the share of each year's pool modelled by each year's bundle (2-endmember model, RMSE ≤ 0.015, 0.2 ≤ f ≤ 1.05).
  - A subclass is `poolable` when using the other year's bundle loses ≤ 0.05 coverage in both directions.
- **Radiometric check:** the per-band median ratio 2018/2025 on linked pairs whose 3 × 3 neighbourhood is homogeneous in both years (`sa3_mean` ≤ 2°, about the 2025 p75), so misregistration can't bias it (visible, NIR, SWIR-1, SWIR-2). It should be about 1 for stable materials if the "radiometric null" from the year-effect work holds at 1 m.
- **The `linked_keep` share per subclass is itself a result.** A low share for herb or snow is expected. A low share for rock or conifer means geolocation or BRDF differences, not material change.

**If pooling passes:**
- Use one shared mineral, conifer and water bundle for both years: the union of both years' picks, re-pruned.
- Keep per-year GV-herb, shrub, NPV-litter and snow bundles.
- A shared mineral bundle keeps the soil/NPV split from moving between years for library reasons alone, which matters for a 2018→2025 change product.

**Bandwidth review (2026-12-21).** The first design was shaped by local S3 limits. Changed for the Hub run:
- **Link every candidate, not 18%.** The 250-block subsample gave 2018 pools of ~400 per subclass against 2025 pools of up to 2,000. Pool size changes what pruning picks, which would confound the pooling test. It also clustered the 2018 sample spatially in the densest blocks.
- **Check co-registration instead of absorbing it.** The per-subclass angle cut assumed 1 m misregistration is random. A systematic whole-pixel shift would instead bias every pair, and is cheap to detect from the 3 × 3 already read.
- **Homogeneous pairs for the radiometric ratio.** The smoke test's SWIR-2 darkening (0.84–0.94 on ~12 pairs) could be edge mixing; the homogeneous subset rules that out.

**Results (2026-12-21, Hub extract of all candidates):**
- **Coverage:** 44,047 of 52,736 points have 2018 data; 27,271 pass `linked_keep`.
- **Co-registration:** no systematic shift. On 3,147 heterogeneous points the best-matching 2018 offset is spread over all nine (centre 8%, net N–S −0.04, E–W −0.09). Position error is random at about 1 px, so no `--shift`.
- **Kept share:** lichen_rock 0.84, rock 0.79, soil 0.69–0.78, shrub 0.74, deciduous 0.67, litter 0.64–0.67, herb 0.45–0.60, conifer 0.56, snow 0.56, wood 0.16, water 0.09. Conifer is 2018-brighter (median log ratio +0.23) and water differs (+0.30).
- **2018 library:** 120 endmembers (GV 25, NPV 34, soil 53, snow 7, water 1) vs 2025 CRBU 89. The 2018 soil bundles also model 9–22% of the NPV pool.
- **Raw pooling fails everywhere except shrub** (loss 0.04). Soil loses 0.25–0.39 coverage when the 2025 bundle models the 2018 pool.
- **The cause is a smooth spectral tilt, not material change.** On homogeneous mineral pairs, 2018/2025 = 1.29 (450 nm), 1.21 (550), 1.17 (650), 1.09 (900), 1.07 (1150), 1.04 (1650), 0.98 (2100–2400).
  - The tilt (blue/SWIR-2 ratio ≈ 1.29) is the same within ±0.03 across elevation quartiles, illumination (cos i), northing, subclass and every 2025 flight line. Overall brightness varies with easting (blue 1.19–1.37), which looks like flight or BRDF differences; the 2-EM scale factor absorbs that.
  - First read as 5× the committed NDVI < 0.20 correction; that was a units error (the table is in L2-normalized units). See the year-effect reconciliation below.
- **A per-band gain fitted on soil and rock rescues pooling.** Leave-one-out within the minerals, and tested on held-out classes (max coverage loss, raw → with gain):

| Subclass | Raw | With mineral gain |
|---|---|---|
| soil_bare / soil_open / soil_alpine | 0.30 / 0.39 / 0.25 | 0.06 / 0.07 / 0.10 |
| rock | 0.27 | 0.14 |
| lichen_rock (held out) | 0.19 | 0.04 |
| litter (held out) | 0.22 | 0.04 |
| water (held out) | 0.19 | 0.05 |
| deciduous_tree (held out) | 0.11 | 0.04 |
| conifer / snow / herb / litter_alpine / wood | 0.10 / 0.21 / 0.46 / 0.44 / 0.22 | 0.08 / 0.17 / 0.38 / 0.20 / 0.21 |

  The gain is saved as `data/derived/endmembers/linked_gain_2018_minerals.csv`. Herb, snow, alpine litter and wood still differ after the gain, as expected for phenology and turnover.
- **`dryland`:** not run yet; it reads 2018 at the crown pixels, so it needs the Hub.

**Year-effect reconciliation (2026-12-21).** Script: `code/python/check_linked_year_gain.py` (needs raw 2018 linked spectra: `link --no-gain`).
- **Same tilt in both datasets.** v2 bare pairs (845 non-vegetated, NDVI < 0.2 both years, 3 × 3 means): 2018/2025 = 1.29 / 1.22 / 1.19 / 1.12 / 1.09 / 1.06 / 1.01 / 1.00 (450–2400 nm), vs linked minerals 1.28 / 1.20 / 1.17 / 1.10 / 1.07 / 1.04 / 0.99 / 0.98.
- **In L2 units all three agree:** committed NDVI < 0.20 delta, v2 bare and linked minerals are all about −0.005 in the visible and +0.004 in SWIR-2. The committed correction already carries the tilt in shape space.
- **The tilt is a multiplicative gain, not an additive offset.** Per-band additive and affine fits on the same minerals do worse, and break dark conifer and bright snow. The gain improves conifer (1.98° → 1.71° median pair angle), deciduous trees (1.72° → 1.44°), snow (2.41° → 2.24°), sagebrush (3.29° → 2.31°) and every mineral/NPV class (about 3.3° → 1.3°).
- **It applies to vegetation too; the meadow "worsening" is real greenness change.** Pooled meadow and shrub v2 pairs, binned by log(2018/2025 HLS LAI at acquisition):

| LAI ratio bin | n | Raw angle | Gain angle | Improved | Post-gain NIR ratio |
|---|---|---|---|---|---|
| ≤ −0.4 | 1,024 | 5.59 | 6.85 | 0.17 | 0.86 |
| −0.4 to −0.2 | 621 | 3.17 | 3.53 | 0.30 | 0.92 |
| −0.2 to −0.1 | 378 | 2.78 | 2.54 | 0.44 | 0.96 |
| −0.1 to 0 | 273 | 2.39 | 1.81 | 0.54 | 0.99 |
| 0 to 0.1 | 109 | 3.04 | 1.91 | 0.64 | 1.03 |
| > 0.1 | 143 | 3.79 | 2.97 | 0.70 | 1.04 |

  Where 2018 LAI was equal or higher, the gain makes meadow pairs agree better. Where it was lower, the raw tilt (2018 brighter in the visible and NIR) was partly cancelling the greenness deficit. After the gain, the NIR ratio tracks the LAI change monotonically.
- **Revises the year-effect "radiometric null".** The null still holds in its narrow sense: flight-day and view-geometry terms don't beat a single global offset, and the tilt's shape is constant across flight lines. But "the bare offset worsens vegetation, so the vegetated offset isn't radiometric" was the wrong inference: a uniform radiometric gain exists and applies to every material. The vegetated correction (M6) absorbs gain and greenness condition together. That is right for the classifier, which wants class-consistent spectra, but not for unmixing, which should keep the real greenness difference.
- **Consequence for 4d:** `linked_keep` was thresholded on raw 2018 spectra. For herbs that favoured pairs where the tilt masked a greenness drop. Apply the gain before `link` so the angle cut sees material change only. Done below.

**Gain-corrected rebuild (2026-12-22).** `gain` → `link` → `build_endmember_library.py --year 2018 --domains CRBU --no-dryland` → `pool`. The raw-spectra run's outputs are superseded.
- **Gain:** fitted on 6,137 pairs; 1.289 (450–520 nm), 1.212, 1.181, 1.106 (800–900), 1.076, 1.045 (1500–1750), 0.987, 0.980 (2200–2400).
- **Link:** median mineral pair angle falls from about 3.4° to 1.3–1.8° and the per-subclass cuts tighten to 3.1–4.4°. Herb keeps 4,104 pairs (was 4,618) as the tilt no longer hides greenness drops; herb_alpine 934 (was 1,041). 26,958 kept overall.
- **Library:** 108 endmembers (GV 22, NPV 31, soil 48, snow 6, water 1), vs 120 raw and 89 for 2025 CRBU. soil_open's bundle still models 28% of the NPV pool, the same soil/NPV overlap as 2025.
- **Pooling** (max coverage loss from swapping bundles, raw → gain; poolable at ≤ 0.05):

| Subclass | Raw | Gain | Poolable |
|---|---|---|---|
| soil_bare / soil_open | 0.30 / 0.39 | 0.03 / 0.05 | yes |
| lichen_rock / litter | 0.19 / 0.22 | 0.02 / 0.04 | yes |
| water / deciduous_tree / shrub | 0.19 / 0.11 / 0.04 | 0.04 / 0.05 / 0.03 | yes |
| conifer / soil_alpine / snow | 0.10 / 0.25 / 0.21 | 0.06 / 0.08 / 0.09 | near |
| rock | 0.27 | 0.14 | no: the 2025 rock bundle covers 0.82 of the 2018 pool |
| herb / herb_alpine / litter_alpine / wood | 0.46 / 0.23 / 0.44 / 0.22 | 0.28 / 0.14 / 0.25 / 0.13 | no (phenology, turnover) |

- **Residual 2018/2025 ratios after the gain:** about 1.00 in every region for soil and rock, and 0.96–0.99 for lichen and litter. Vegetation is still brighter in 2018 in the visible (1.10–1.16) and SWIR-2 (1.08–1.15), herb is lower in NIR (0.92), and conifer is uniformly brighter (log ratio +0.15). That is canopy condition and BRDF, which per-year GV bundles keep.
- **Done (2026-12-22):** shared bundles for the poolable classes (stage 4e); soil_alpine pooled, conifer and snow per-year; 2018 `dryland` row added.

## Stage 4e: cross-year library variants (2026-12-22)

`code/python/pool_endmember_library.py` writes the full CRBU library for each year under three pooling modes, so unmixing experiments can swap them: `endmember_library_CRBU_{none,class,total}_{2025,2018}.csv`, plus a coverage table in `endmember_pooling_variants_CRBU.csv`.

| Mode | Shared across years | Per-year |
|---|---|---|
| `none` | nothing (the 4c/4d libraries) | everything |
| `class` (user decision 2026-12-22) | soil_bare, soil_open, soil_alpine, lichen_rock, litter, water, deciduous_tree, shrub | conifer, snow, rock, herb, herb_alpine, litter_alpine, wood, wood_crown |
| `total` | every subclass | nothing |

- **Shared bundle:** the union of both years' picks for the subclass, re-pruned with the 4c rules on both years' pools combined. Each year's pool is subsampled to the same size so neither year dominates (`--no-balance` to skip). 2018 spectra carry the 4d gain, so both years sit on the 2025 scale; **2018 imagery must be divided by `endmember_gain_CRBU_2018.csv` before unmixing with any 2018 variant.**
- **`--pooled`** changes the class-mode set for other experiments.
- **Stratum-only rows** (dryland_shrub) stay per-year in every mode.
- **Sizes (with the 2018 dryland row):** `none` 96 (2025) / 109 (2018); `class` 99 / 111 with 61 shared; `total` 107 / 107.
- **Coverage of each year's own pool** barely moves. In `class` mode only deciduous_tree (2018 0.99 → 0.94), water (0.99 → 0.95) and soil_bare (0.92 → 0.90) drop. `total` mode also costs snow (2018 0.96 → 0.93), herb_alpine (0.97 → 0.94) and wood (2025 0.94 → 0.91). The shortfalls come from the 4c stopping rule (stop at 95% of the *combined* pool); a per-year minimum would be stricter.
- **Caveat on `total`:** a union of picks keeps year-specific members (herb 5 = 3 from 2018 + 2 from 2025), so coverage stays high by construction. Whether one year's bundle serves the other is the 4d pooling test. The question `total` answers in unmixing is whether the larger merged bundles add cross-class confusion, and that shows up in fractions, not coverage.
- **Next:** stage 5 runs per mode (see "Status and to-do").
- **2018 dryland row (2026-12-22, Hub `dryland-extract`):** 4 re-read 2025 CRBU crowns + 3 own 2018 crowns, gain-corrected. 6.5° from the 2025 CRBU crown median; NDVI 0.48 vs 0.59, consistent with 2018's low sagebrush-zone LAI. Carried into all three variants as a per-year stratum-only row.

## Stage 4f: substrate sub-bundles (2026-12-22)

User decision: soil and NPV stay separate in the plot-scale product. The NPV bias is to be fixed through library representation or the unmixing algorithm. This stage is the library lever.

`code/python/build_substrate_bundles.py`: soil-class sub-bundles (`sub_soil_dark`, `sub_soil_mid`, `sub_gravel_talus`, `sub_rock_outcrop`, domain `all`) from the Task B labelled pixels. soil_light is left out: it already has near twins in the pool (0.9°).
- **Why the pool misses them:** labelled dark soil has NDVI 0.36 (median), above the image soil pool's p99 of 0.24, so the stage-1 rules never picked it up. As with litter, NDVI is no purity test for dark substrate. Dark soil is 4.4° from the nearest soil candidate and 1.3° from the nearest NPV candidate.
- **Green contamination:** on the litter purity scale (680 nm chlorophyll and 1200 nm water depths; 0 = in-situ soil, 1 = median herb), dark soil scores 0.33, rock outcrop 0.23, gravel 0.16 and mid soil 0.10, vs an image soil pool p95 of 0.14. Raw labelled pixels as soil endmembers let soil absorb GV (held-out GV bias +0.02 → −0.06).
- **De-greening (default):** remove the smallest fraction f of the domain's median herb spectrum that brings both depths to 0.06 (the soil pool median): s = (x − f·g)/(1 − f). Median f is 0.02 (mid soil) to 0.10 (rock outcrop); 45 of 48 pixels qualify. GV bias stays at +0.01 to +0.02.
- **Separability is the knob.** Leave-one-site-out CV (`cv`): 56 held-out plot cells vs drone, 98 mineral pixels, 19 litter/wood pixels.

| Library | GV bias | NPV bias | Soil bias (r) | Mineral pixels soil / NPV | Litter+wood pixels NPV / soil |
|---|---|---|---|---|---|
| base 4c | +0.02 | +0.13 | −0.15 (0.65) | 0.66 / 0.25 | 0.87 / 0.06 |
| de-greened, out-CoB ≤ 0.10 | +0.02 | +0.11 | −0.13 (0.65) | 0.69 / 0.22 | 0.86 / 0.07 |
| de-greened, out-CoB ≤ 0.20 | +0.01 | +0.03 | −0.04 (0.71) | 0.76 / 0.16 | 0.66 / 0.26 |
| raw, out-CoB ≤ 0.10 | −0.06 | +0.08 | −0.02 (0.49) | — | 0.83 / 0.08 |

- **The step between 0.10 and 0.15 is a handful of pixels:** one dark soil (Snodgrass), one rock outcrop (SpringCreek) and three gravel pixels, each modelling 12–20% of the NPV pool. They fix the plot-cell soil bias but move about 0.2 of the labelled litter and wood pixels to soil. The overlap is real at the 4c RMSE (0.015), so the library alone can only trade one error for the other. The evidence is also thin (5 dark soils, 6 outcrops).
- **Outputs:** `endmember_library_2025_substrate_out0.10.csv` (separable; 8 rows) and `..._out0.20.csv` (overlaps NPV; 13 rows). Each is the full 2025 library plus the sub-bundle rows.
- **Next, the algorithm lever:**
  - **SWIR-2 weighting:** cellulose and lignin absorption (2050–2200 nm) is where NPV and soil differ; uniform RMSE is dominated by VIS–NIR shape.
  - **One endmember per class (MESMA):** model selection instead of bundle NNLS, which lets overlapping members share.
  - **Stratified use:** sub-bundles only in open meadow and talus strata, like dryland_shrub. Labelled wood is mostly at SpringCreek, AlmontSouth and TrailCreek, so check whether those overlap the strata first.
  - Optionally, a targeted second labelling round of dark and rough substrate.
- **Decided next (2026-12-23), before the algorithm lever:** the user adds ad-hoc soil, rock, wood and NPV pixels picked on the mosaics at known surfaces, and does more curation of the endmember candidates. Then rerun the 4f CV to check whether the soil–NPV overlap is an artifact of the candidate pools and labels so far, or real spectral overlap.

## Drone pixel and cell test (2026-12-22)

AOP 2025 spectra at the drone-labelled pixels and 3 × 3 cells (`extract_drone_pixels.py`, Hub), unmixed by bundle NNLS with GV/NPV/soil endmembers (stratum-only rows excluded). Exploratory script in the scratchpad, not in the repo.
- **Pure light soil unmixes as soil.** soil_light pixels (n = 50): soil 0.82, NPV 0.11. soil_mid 0.65 / 0.28. Litter and wood pixels: NPV 0.87.
- **Darker and rougher minerals leak to NPV.** gravel_talus NPV 0.37, rock_outcrop 0.69, soil_dark 0.51 (n = 25 / 6 / 5). Across 98 mineral-labelled pixels the median soil share of non-green is 0.86, but 23% are below 0.5.
- **No single endmember is to blame.** The leak runs through wood and wood_crown (0.20–0.37 of those pixels). Removing wood, and also lichen_rock, moves the cell bias by ≤ 0.01: litter takes their place.
- **Cells keep the plot-scale bias:** 60 plot cells, NPV +0.13 (r 0.42), soil −0.16 (r 0.67), GV +0.02 (r 0.81) against drone sunlit fractions. With pure soils mostly right, the error sits in dark, rough and vegetation-mixed substrate, matching the meadow-plot finding (soil among plants is missed).
- **Library variants on 2025 CRBU cells (n = 30)** barely differ (soil bias −0.16 to −0.19). `total` lowers the NPV bias (+0.09 vs +0.14) but its NPV r drops to about 0. Pooling should be judged on 2018→2025 stability, not 2025 accuracy.
- **Followed up:** the substrate sub-bundles are stage 4f; a soil/NPV merge for the plot-scale product was ruled out (user decision 2026-12-22). The in-situ dark organic soils T0016/T0087/T0089 have no image analogue.


## NPV / soil bias and soil diversity (2026-12-18, exploratory)

**Finding:** on meadow plots, NPV is overestimated by +0.09 and soil underestimated by −0.11 on average; GV is fine (+0.02, r 0.77). Field cover is top-down and non-overlapping and sums to 100%, so it compares directly with shade-normalized fractions.
- **It's soil turned into NPV.** Where the field records no soil, NPV is accurate. On plots with ≥ 10% field soil, the median plot gets only 17% of its soil detected as soil.
- **Ruled out:**
  - the unmixing method: synthetic mixtures of kept pixels at field fractions recover soil within +0.01 (r 0.88)
  - geolocation: proximal plot spectra show the same bias
  - library granularity: 92 soil-cluster medians instead of 9 subclass medians
  - context bundles, darkened soils, and the choice of NPV subclass
- **Where it's worst:** detection falls with green cover, not canopy height. It's worst in CRBU and UPTA.
- **In-situ soils:**
  - 40 of the 47 in-situ soil and rock spectra have a near-twin among the image candidates (≤ 1.5°).
  - Three dark, organic-rich soils (T0016, T0087, T0089; visible reflectance 0.04–0.05) have no image analogue (5–9°). Image soils bottom out at about 0.09 (p5).
  - **Stage 1 r4 excludes these soils:** their NDVI is 0.27–0.33 and ARVI 0.10–0.19, both inflated because red reflectance is so low; T0087/T0089 also have NDLI 0.02.
  - Added as endmembers, these three nearly black spectra act as shade substitutes and become a catch-all (picked in 62% of plots, soil r 0.13).
  - The other 41 in-situ soils halve both biases (NPV +0.04, soil −0.06) but lower soil r to 0.46.
- **Implications:**
  - The image soil pool is too narrow: dark shale soils and the talus–gravel–soil continuum are missing.
  - Pruning is insensitive to the bias, so it can proceed independently.
  - Validate on GV and on total non-green (NPV + soil). Flag the NPV/soil split in vegetated pixels as low confidence until the drone labelling is done.
  - In-situ dark soils stay out of the library.

## Drone labelling (2026-12-18)

**Data:** `code/python/build_drone_review.py` uses the 18 Mavic 3M sites from 2025, with RGB at about 2.5 cm and CHM at 5 cm (Google Drive `CHESS/Data/UAS_Mosaics`). Multispectral is not used yet.
- **Coverage:** 424 ha in all three domains. The footprints contain all 349 meadow plots and all 178 shrub crowns from 2025.
- **Timing:** each drone flight is within ±4 days of the AOP flight, except Schofield Park (+8 days).

**`prepare`: registration.**
- Drone RGB is box-averaged onto the AOP 1 m grid at 0.25 m shifts out to ±4 m, then refined at 0.125 m.
- The best shift maximizes the correlation of brightness and excess green with AOP true colour.
- All 18 sites: drone = AOP + 1.25 to 2.25 m E and 0.1 to 1.0 m S, improving the match at every site (r 0.24–0.71 → 0.38–0.79). The offset is consistent across sites, which suggests a datum difference. Visual checks at Snodgrass and OneMileUpper line up.
- **CHM caveats:** the ground level isn't 0 at many sites (bare meadow reads 0.3–0.7 m), so filters use height above the local 9 × 9 m minimum. SpringCreek and AlmontSouth CHM mosaics have a few corrupt tiles (LZW decode errors).
- Every drone read applies the shift.
- `prepare` also writes 1 m summaries per site: drone green fraction, shadow fraction, CHM p90, the fraction of shrub-height cells (0.15–2 m), and AOP NDVI and true colour.

**`sample`: Task A, point-intercept cells.**
- Cells are 3 × 3 m and aligned to the AOP grid. Each has 5 × 5 points at 0.6 m spacing.
- Labels: GV, dryland shrub, NPV, soil (fine, < about 5 cm), rock or gravel (clasts ≳ 5 cm, the smallest reliably visible), shadow, other. The field protocol's 1 cm² rock threshold can't be resolved at 2.5 cm, so drone rock is a coarse-clast class.
- Strata:

| Stratum | Cells | Purpose |
|---|---|---|
| Field plots with ≥ 20% soil + rock | 20 | drone vs field vs AOP: field-call check |
| Field plots with ≥ 25% NPV | 10 | same |
| Field plots with ≤ 15% soil + NPV | 10 | same |
| Mixed meadow (AOP NDVI 0.3–0.7, drone non-green 0.3–0.8, CHM < 0.5 m) | 25 | where soil turns into NPV |
| Dryland shrub: 10 plots with ≥ 20% field dryland-shrub cover, 10 with 1–19%, and 10 off-plot cells in dryland map classes with the highest CHM shrub cover | 30 | dryland-shrub cover regression and stratifier. The drone CHM smooths small shrubs away and its ground level is off by 0.3–0.7 m at some sites, so the cover gradient comes from the field plots |
| Random, filling sites with the fewest cells first; ≥ 4 per site | 25+ | unbiased check |

**`sample`: Task B, substrate pixels.**
- About 360 AOP 1 m pixels drawn from footprint pixels with AOP NDVI < 0.4, drone green < 0.1, CHM p90 < 0.3 m and shadow < 0.3. The stage 1 soil rules aren't applied, so dark organic soils are eligible.
- Stratified by domain × AOP visible-brightness quintile.
- Labels: soil dark / mid / light, gravel or talus, rock outcrop, litter, wood, mixed, reject.

**`build`:** 5 × 5 m RGB and CHM chips at 1 cm per pixel, and a static page (`data/derived/drone_review/index.html`) with keyboard labelling, a loupe, CSV export and import, and blind QA passes on 10% of items.

**`apply`:** writes per-cell point fractions (including shadow-free fractions, with field cover for plot cells) and per-pixel labels.

**Status (2026-12-28):**
- done: AOP spectra for the labelled pixels and cells; substrate sub-bundles (stage 4f); the NPV/soil test against drone fractions
- open: the dryland-shrub test against drone cover; soil and rock reported separately or merged as "mineral substrate"

Human time: about 60–75 min for Task A (3,000 points), 30–40 min for Task B, and about 20 min for QA.

**Task C: substrate fractions (2026-12-29).** Task B's one-label-per-pixel design gave 213 "mixed" and only 6 litter pixels, and the rule candidates barely reach the footprints (litter 12, litter_alpine 0, lichen_rock 11). So `sample-sub` draws 1 m AOP pixels from the footprints independently of the rules, for 4×4 point intercept (0.25 m spacing; labels gv / litter / wood / soil / rock / lichen / shadow / other):
- **Pool:** 405,708 pixels with AOP NDVI < 0.45, drone green < 0.35, height above ground < 0.3 m, shadow < 0.3.
- **Strata:** AOP CAI (< −0.005, −0.005–0.01, 0.01–0.03, ≥ 0.03) × drone green (< 0.1, 0.1–0.35), 12 per domain × stratum, ≤ 4 per site per stratum, ≥ 3 m apart: 288 pixels from all 18 sites.
- **Plus** the rule-sourced litter / lichen_rock candidates inside the footprints and up to 2 soil candidates per site × subclass: 71.
- `apply` writes `drone_substrate_<Y>.csv` (point fractions, sunlit fractions). Spectra: `extract_drone_pixels.py --subs` → `drone_substrate_spectra_<Y>.parquet` (runs locally, ~6 min).

**Task C results (labels 2026-12-30: 317 of 359 pixels × 16 points; 42 skipped for deep shadow; no QA pass yet).** Truth = sunlit fractions; NPV = litter + wood, mineral = soil + rock + lichen.
- **Pure materials separate.** 1-NN leave-one-out on the full spectrum: NPV (≥ 0.8, n = 38) 36 correct; soil 52/57; rock 12/18 (rock ↔ soil confusion). NPV ↔ mineral confusions: 4 of 113. The soil–NPV overlap is **not** intrinsic to pure surfaces.
- **CAI:** pure soil p90 −0.006, pure NPV p10 0.014; pure rock overlaps NPV (median 0.008, p90 0.038). The r4 rule (CAI ≥ 0.010) passes 97% of pure NPV and 13% of pure mineral.
- **Library candidates inside the footprints:** soil candidates are 88% mineral (good). Litter candidates average 64% NPV, 29% mineral (3 of 12 ≥ 0.8). lichen_rock candidates are 76% rock, 18% lichen, 0 litter.
- **Pure pixels available:** NPV ≥ 0.8 37 (12 wood-dominated; litter alone ≥ 0.8 only 9), soil 57, rock 13.
- **Unmixing (domain bundle NNLS, stratified pixels only):**

| Library | NPV bias | NPV RMSE | soil bias | pure rock → NPV | pure NPV → NPV |
|---|---|---|---|---|---|
| pre-review | +0.204 | 0.315 | −0.202 | 0.54 | 0.85 |
| post-review (current) | +0.201 | 0.312 | −0.198 | 0.56 | 0.85 |
| no snag members (wood, wood_crown) | +0.182 | 0.302 | −0.189 | 0.53 | 0.83 |
| no snags + lichen_rock as soil class | **+0.077** | 0.283 | −0.085 | 0.31 | 0.71 |
| … + drone pure pixels as members (leave-one-site-out) | +0.133 | 0.277 | −0.054 | 0.31 | 0.81 |

- **Reading:** the NPV bias is structural, not member contamination. Round-1 bundle review moved it by 0.003. The levers are lichen_rock in the NPV class (it models rock: pure rock 56% NPV) and tall-snag members in ground pixels (wood_crown takes 15–18% of rock and mixed pixels). Without snag members, ground wood is missing (pure NPV → 0.71); drone pure wood / downed wood should fill it. What's left with the fix sits on bare, green-free ground (+0.09 to +0.14 in the g0 strata): thin litter or crust labelled soil at 1 cm, or a real model limit.

**Library change (2026-12-30, user approved).** `build_endmember_library.py`: lichen_rock → class soil (`--lichen-npv` restores); new `stratum` column, wood / wood_crown = `canopy` (stratum_only, out of the general bundle; for CHM ≥ 2 m), dryland row = `dryland_shrub`. Drone ground wood (`wood_ground`: Task B wood + Task C NPV ≥ 0.8 with wood ≥ 0.5; 27 pixels, 7 sites; k = 5) is behind `--ground-wood`, off: it brought the Task C bias back to +0.20 even leave-one-site-out, the same mixture effect as the snags. Rebuilt with the 2018 library, its dryland row, the pooling test, the CRBU variants and the substrate libraries.

| Test | Library | NPV bias | NPV RMSE | soil bias |
|---|---|---|---|---|
| Task C (246 stratified px) | before (post-review) | +0.201 | 0.312 | −0.198 |
| | rebuilt | +0.118 | 0.282 | −0.087 |
| | rebuilt + wood_ground | +0.223 | 0.332 | −0.179 |
| Task A cells (48, non-dryland) | before | +0.130 | 0.260 | −0.165 |
| | rebuilt | +0.055 | 0.272 | −0.056 |
| 4f CV, held-out plot cells (56) | base, 2026-12-22 | +0.13 | | −0.15 (r 0.65) |
| | base, rebuilt | +0.05 | | −0.03 (r 0.44) |

- Rebuilt Task C by domain: ALMO +0.14, CRBU +0.15, UPTA +0.06. Pure NPV → 0.77 NPV (0.85 before): the cost of losing snag members on ground wood. Pure rock → 0.29 (0.43).
- The rebuild is +0.04 worse than relabelling the old members in place (+0.077), because reselection changes the litter picks; within noise for n = 246, and the rebuild is the consistent one.
- NPV correlation on plot cells stays weak (r ≈ 0.1), and soil r fell; the bias fix is not a precision fix. Task B outcrop / dark-soil pixels still unmix at ~0.48 NPV.

## In-situ spectra (2025)

**Source:** Kanaley et al. 2025, ESS-DIVE
[doi:10.15485/2997555](https://doi.org/10.15485/2997555). ASD FieldSpec4,
350–2500 nm, 2025-06-26 to 07-12, almost all CRBU.

| Mode | Targets | Contents | Role |
|---|---|---|---|
| Contact probe (`cp`, lamp) | 256 spectra | NPV 120: wood decay series, bark, sage wood, litters, lichen incl. on rock. Soil 84, rock 41 (granite, red, orange, gray), gravel 9 | material reference: candidate labelling, pruning strata |
| Leaf clip (`lc`, lab) | 120 spectra | Dead fir needles, cones, stems, senescing leaves, flowers | material reference (NPV wood / crown) |
| Proximal (`prx`, sunlit, 8° FOV, ±48 h of AOP) | 478 plot + 71 pure | 25 meadow plots of 1×1 m, all in the 2025 site table with field cover incl. NPV / dirt / rock. Pure-surface PV, soil, rock, NPV at 7 of them | ground ↔ AOP bridge; validation |

**How it combines with the image candidates:**
- **Not endmembers by default.** Lamp-lit, centimetre-scale spectra lack the
  atmosphere and 1 m structure.
- **Hybrid library is a stage-5 test arm only.** Add bridge-corrected in-situ
  spectra for materials with no pure 1 m pixels: lichen on rock, meadow herb
  litter, dark low-elevation soils. Compare three libraries (image-only,
  hybrid, in-situ-only) on RMSE and stage-6 validation.

**Ingest (2026-12-17):** 905 spectra in 196 targets.
- 15 metadata rows have no published spectrum.
- 7 endmember replicates fail the cosine-similarity QC (< 0.985).

| Class | Subclass | Targets (cp / lc / prx) |
|---|---|---|
| npv | litter | 21 / 12 / 2 |
| npv | wood | 10 / 5 / 1 |
| npv | lichen, lichen on rock | 10 / 0 / 0 |
| npv | mixed with PV | 7 / 4 / 0 |
| soil | soil | 26 / 0 / 3 |
| soil | rock, rock with lichen | 13 / 0 / 3 |
| soil | gravel | 2 / 0 / 0 |
| gv | leaf / canopy | 1 / 22 / 5 |
| plot | plot | 25 (prx) |
| excluded | flowers, bad | 24 |

**First check of the r3 rules against the in-situ spectra.** ARVI ≥ 0.10:
- Rejects all in-situ rock and gravel, and 89% of soil.
- Keeps only 52–60% of contact-probe litter and wood, and none of the 3
  sunlit proximal NPV targets (ARVI 0.07–0.08).
- Rejects lichen on rock (ARVI 0.00–0.05, CAI 0.036). Bare in-situ rock has
  CAI −0.022, so the CAI > 0 "rock-litter" in r2 was probably lichen-covered
  rock.

So the floor trades NPV recall for precision. In stage 4, full-spectrum
matching against these targets should replace index thresholds where it
separates lichen from litter better.

**Caveats:**
- Proximal spectra stop at 2300 nm (noisy above).
- Most `cp` and all `lc` spectra have only an area code, no site.
- No snow, water or forest-canopy measurements; little outside CRBU.

## Open decisions

- **Snow:** summer flights leave only aged residual patches (r2 now finds them above 3500 m). Candidates come
  from the high-elevation tiles; a polygon pass may be needed.
- **Lichen on rock:** decided 2026-12-30 (user): class soil. Drone Task C shows the
  `lichen_rock` candidates are 76% rock, 18% lichen, 0 litter; as NPV they pulled
  rock to NPV. See "Task C results".
- **Soil/rock sub-bundles:** add a geology stratifier (shale / granite /
  talus) if one class bundle leaves structured residuals.
- **NPV vs soil:** the cellulose and lignin features (CAI, NDLI) are weak in
  mixtures. The validation plots decide whether NPV fractions are reliable
  enough to ship, or ship flagged.
- **Sum-to-one:** leave fractions unforced, with shade absorbing brightness,
  or force them. Decide after the stage 5 tests.

**Methods round 1 (2026-12-31, autonomous; log: `docs/unmixing_experiments.md`).** Dev fails 10 → 3 with: stable ground excluding snow / water (benchmark rule), the 2025 library for 2018 (÷ gain), SWIR2 cellulose / clay feature rows below canopy, dead canopy = canopy-stratum NPV, herbaceous GV = GV − 0.54 × supervised dryland cover (replaces the circular class-map stratum), local SVD apex EMs. Remaining: bare p95 (≈ 2× a 1 m floor of 0.07–0.10), rock guard (benchmark). Scorecard defaults now encode this configuration. User decisions listed in the round summary.
