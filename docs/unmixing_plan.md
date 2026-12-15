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

## Stage 1 rules (r1, 2026-12-15)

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

**First test** (8 southern CRBU 2025 tiles):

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

- **Snow:** summer flights leave only residual patches. Candidates must come
  from the high-elevation tiles; a polygon pass may be needed.
- **Soil/rock sub-bundles:** add a geology stratifier (shale / granite /
  talus) if one class bundle leaves structured residuals.
- **NPV vs soil:** the cellulose and lignin features (CAI, NDLI) are weak in
  mixtures. The validation plots decide whether NPV fractions are reliable
  enough to ship, or ship flagged.
- **Sum-to-one:** leave fractions unforced, with shade absorbing brightness,
  or force them. Decide after the stage 5 tests.
