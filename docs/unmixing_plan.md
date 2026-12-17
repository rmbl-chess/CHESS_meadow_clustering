# Spectral unmixing product — plan

A shared 1 m fraction map from the AOP spectrometer. Classes: green
vegetation (GV), soil/rock, non-photosynthetic vegetation (NPV), water,
snow and dark (photometric shade). It ships with a mixture-residual layer
and is intended as a general environmental-science resource. It sits
alongside the `pca` / `indices` / `uncertainty` / `qa` products
(`docs/derived_products_plan.md`).

## Approach

- **Endmembers come from the image itself, at near-pure 1 m pixels.**
  Library spectra (USGS splib07, ECOSTRESS) are used only to label and
  sanity-check candidates. They carry no residual errors from NEON's
  atmospheric correction, so as endmembers they would bias the fractions.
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
| 3. Spectra | adapt `extract_year_effect_spectra.py` (single pixel + 3×3; same `point_id`, `x_utm`, `y_utm`) | Hub | candidate spectra |
| 4. Library | prune per class (EAR / MASA / CoB); check against splib07 / ECOSTRESS features | local | endmember library CSV, versioned |
| 5. Unmix | add an `unmix` product to `generate_aop_products.py` (cube read per tile) | Hub | `fractions_v1`, `unmix_rmse` |
| 6. Validate | 2025 meadow plot cover (`Non-vegetated dirt` / `rock` / `NPV`), 2018 Bare / Litter, year-effect bare points; synthetic mixtures | local | validation report |

## Stage 1 rules (r1 → r3, 2026-12-15/16)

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

## Open decisions

- **Snow:** summer flights leave only aged residual patches (r2 now finds them above 3500 m). Candidates come
  from the high-elevation tiles; a polygon pass may be needed.
- **Soil/rock sub-bundles:** add a geology stratifier (shale / granite /
  talus) if one class bundle leaves structured residuals.
- **NPV vs soil:** the cellulose and lignin features (CAI, NDLI) are weak in
  mixtures. The validation plots decide whether NPV fractions are reliable
  enough to ship, or ship flagged.
- **Sum-to-one:** leave fractions unforced, with shade absorbing brightness,
  or force them. Decide after the stage 5 tests.
