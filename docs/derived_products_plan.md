# AOP spectrometer derived products — plan

Shareable 1 m products from the NEON AOP spectrometer mosaics, built on what the
classifier and the 2018↔2025 harmonization work have taught us. The 3 m PC
maps (`generate_aop_pc_maps.py` → `09_inference.R`) remain the classifier's
fast-iteration path; nothing here changes them.

## Products (v1)

One COG per product × domain × year: BAND interleave, ZSTD, 512 px blocks,
internal overviews, EPSG:32613, 1 m. The grid matches the NEON mosaic, the GLT
and the CHESS25 lidar DTM/DSM/CHM (origin 316000 / 4327000).

| Product | Bands | Storage | Notes |
|---|---|---|---|
| `pca_v1` | PC01–PC20 | Int16 × 1/16000 | Classifier PCA of the per-pixel L2-normalized spectrum on 348 bands (matched by `band_number`). \|PC\| ≤ 2 by construction, so nothing clips; quantization ~2e-5 vs 1 m noise ~3e-4. The 3×3 mean equals the classifier's 3 m PCs. |
| `indices_v1` | ndvi, ndwi, pri, ndgi, evi2, nirv, kndvi, arvi, evi, savi, ndli, red_edge_slope, cai, l2_norm | Int16, per-band scale | Raw reflectance, shade not masked (see below). The first 11 use the formulas of the Analysis Hub tutorial `04_spectral_indices.ipynb`. The last 3 are the classifier's extras: dividing red_edge_slope / cai by `l2_norm` gives its L2 versions; normalized differences are identical. Formulas are in `product_metadata.json`. |
| `qa_v1` | line_idx, sunlit, acq_doy, solar_zenith, solar_azimuth, slope, aspect, cos_i, days_since_gup, rel_lai, lai_q95 | Float32 | Slope, aspect and cos i come from the 1 m lidar DTM (Horn). HLS layers are 30 m nearest and need `{D}_{Y}_hls_stage_30m.tif`. A `*_qa_lines.csv` sidecar maps line_idx → flight line, date and UTC start. |
| `uncertainty_v1` | rfl_unc_rel_median | Int16 × 1e-4 | Median over retained bands of NEON `reflectance_uncertainty / reflectance`. Reads the uncertainty cube as well, so tiles take roughly twice as long. |

**ARVI** uses Kaufman & Tanré's RB = Red − γ(Blue − Red) = 2·Red − Blue (γ = 1).
The tutorial had `red - γ*(red - blue)`, which reduces to Blue; it is fixed in
`CHESS_Analysis_Hub` to match.

**Shade is not masked** in any product (user decision 2026-12-14), so users choose
their own threshold. Mask with `qa_v1` band `sunlit`, or the mosaic shade masks
(1 = sunlit, 0 = shaded, same 1 m grid):
`https://rmbl-chess-data.s3.us-east-2.amazonaws.com/AOP/spectrometer/shademasks/<D>_<Y>_mosaic_shade.tif`.
Shade biases brightness-scaled indices (nirv, evi, evi2, savi) strongly downward
over canopy; see tutorial 04, section 3. The user guide should link both.

Every product folder carries a `product_metadata.json` (bands, scales, source,
code commit, PCA band numbers). Scaled Int16 bands set GDAL scale/offset, so
terra, rioxarray (`mask_and_scale=True`) and QGIS apply the scaling
automatically.

## S3 layout (`s3://rmbl-chess-data/AOP/spectrometer/derived/`)

```
<product>_v1/<D>_<Y>_<product>_v1.tif        shared COG (or _<band>.tif if split per band)
<product>_v1/product_metadata.json
qa_v1/<D>_<Y>_qa_lines.csv
tiles/<product>_v1/<D>/<Y>/*.tif             staging (deleted after assembly)
```

Domain-years: CRBU 2018 (458 tiles), CRBU 2025 (525), ALMO 2025 (399),
UPTA 2025 (355).

## Hub workflow

Prerequisite: the Hub credentials need `s3:PutObject`, `s3:DeleteObject` and
`s3:ListBucket` on `AOP/spectrometer/derived/*`. Both scripts test this first
and stop with a message if it fails.

```bash
# 1. stage 1 km tiles (resumable; local tmp only one tile per worker)
#    default --products: pca indices uncertainty qa
python code/python/generate_aop_products.py --year 2025 --domains CRBU ALMO UPTA \
    --workers 4
python code/python/generate_aop_products.py --year 2018 --domains CRBU --workers 4
# 2. assemble + upload the shared COGs (one at a time through --tmp-dir)
python code/python/mosaic_aop_products.py --year 2025 --domains CRBU ALMO UPTA
python code/python/mosaic_aop_products.py --year 2018 --domains CRBU
# 3. after checking the COGs: rerun step 2 with --delete-tiles (or delete tiles/ directly)
```

- **Interruptions:** rerun the same command. Both scripts skip what is already uploaded:
  - staged tiles, including `.empty` markers for tiles with no valid pixels
  - finished COGs, or the remaining bands of an interrupted per-band assembly

  The generator refuses to resume if the product definition (bands, scales or PCA basis) no longer matches the staged `product_metadata.json`; bump `--version` instead. `--overwrite` regenerates everything.
- **Server:** XLarge (32 CPU / 64 GB). Workers peak at ~5.5 GB each with all four products (measured on the Hub), so use `--workers 9`; the script caps workers to the server's memory limit automatically (4 on Large).
- **Disk:**
  - Step 1 keeps only one tile per worker in `/tmp`.
  - Step 2 needs about 1.4× the product size free in `--tmp-dir`     (interior 1 km tiles: pca 28 MB and qa 14 MB measured; indices ~24 MB for 14 bands and uncertainty ~2 MB are estimates scaled from the 7-band test, to confirm with the first Hub tile. So CRBU 2025 at 525 tiles ≈ 15 / 13 / 1 / 7 GB staged, ~1.3× more with overviews; all four domain-years ≈ 120 GB staged, ~150 GB of shared COGs). It falls back to one COG per band when space is short. Point `--tmp-dir` at the node's scratch disk, not EFS home.
- **ALMO / UPTA QA:** run `extract_acquisition_covariates.py` for those domains first, or their HLS QA bands stay NaN.

## Validated (one CRBU tile, 2025)

- QA 1 m vs the per-point covariates and the 3 m QA prototype:
  - flight line agrees at 99.98% of pixels
  - sunlit fraction is identical
  - cos i r = 0.97
  - DTM slope (3 m mean) vs SDP 3 m slope r = 0.96
- PCA 1 m, averaged 3×3, vs the regenerated classifier 3 m mosaic: r = 1.000 for all 20 PCs, max |difference| 3e-5 (Int16 rounding).
- Index ranges are plausible (NDVI 1–99%: 0.15–0.90).
- Speed: 3.4 min per tile from outside AWS (pca + indices); expect it to be several times faster on the Hub (same region).
- Not yet tested on real data: the 7 new index bands and `uncertainty` (two local attempts timed out reading S3). Formulas checked against the tutorial on synthetic reflectance. First Hub step: `--tile-limit 1 --dest /tmp/aop_test` and check ranges.
- New 3 m mosaics (band fix) vs PCs of the extracted point spectra: 2025 r = 0.955–0.991 for every PC.

## Next

1. **Harmonized 2018** (`pca_harmonized_v1`, CRBU 2018): apply the step-3 offset
   model at 1 m.
   - It is linear in PC space.
   - The covariates already exist at 1 m (cos i, CHM) or 30 m (HLS).
   - ndvi_avg uses the 2025 1 m PCs.
   - Caveat: the model was fit on 3×3 means.
2. **MNF.** Run `sample_aop_noise.py` on the Hub, then rerun
   `29_representation_benchmark.R` with the spatial noise covariance.
   - A spectral-difference MNF ≈ PCA (+0.6 pt), so ship it only if the spatial version wins.
   - An MNF basis that suppresses the 2018–2025 difference cuts year noise by a third but costs 3–4 pts of accuracy. That suits a change-detection product.
3. **Classifier follow-up.** The 6 indices add +3 pts CV accuracy (0.646 vs 0.615)
   but are dropped at inference. Add them to the 3 m maps.
4. **Catalog / docs.**
   - Register the products in the SDP catalog, or as STAC items.
   - Document the CHESS25 lidar DTM/DSM/CHM, which are public but undocumented.
   - Write a short user guide covering scaling, the PCA basis version and shade masking (link the shade masks and tutorial 04).
5. **Later candidates:** mixture fractions + residual (MESMA with the crown library),
   trait maps (with CHESS_trait_upscaling), spectral diversity, and
   year-invariant embeddings, all scored with `29_representation_benchmark.R`.

**Versioning:** `pca_v1` is tied to the current `aop_classifier_pca.csv`. Any
PCA refit means a new version suffix, never an overwrite.
