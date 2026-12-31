# Classification ↔ unmixing integration — roadmap

Started 2026-12-31. The classifier (`code/meadow`, `code/shrub`, `code/joint`) and the unmixing product
(`docs/unmixing_plan.md`, `docs/unmixing_experiments.md`) have run as parallel tracks. This page lists
where each can improve the other, and the experiments that test it. Classifier re-inference stays on
hold: everything here is CV / benchmark only until a feature set earns new mosaics.

## Ideas

| # | Direction | Idea | Why it might work | Status |
|---|---|---|---|---|
| U1 | unmix → class | **Feature space that separates cover from composition:** SVD / bundle fractions (structure) + PCs of the SMR residual (composition) + narrow-band indices, in place of L2-normalized PCs | PC1 of the normalized spectra is mostly cover / brightness (dropped as nuisance in clustering); meadow classes are composition, shrub vs meadow is structure | I1: rejected for classification |
| U2 | unmix → class | **Year invariance:** fraction features and the uniform 2018 gain may drift less between years than PCs | Fractions have a measured stable-ground floor; PCs were 54% map-wide change before gating | in I1 (year-noise + flip-rate metrics) |
| U3 | unmix → class | **Dual-evidence change gating:** keep a 2018→2025 class change only if the margin beats τ *and* a fraction changed by more than its 3×3 MDC | A class flip with no cover change is likely an artefact | after the 3×3 stable metrics |
| U4 | unmix → class | **Physical screens:** GV fraction in place of NDVI for the shrub-pixel filter (NDVI ≥ 0.20) and the sampling-priority live-cover gate (≥ 25%) | GV is linear in cover; NDVI is not | open |
| U5 | unmix → class | **Hierarchical classifier:** physiognomy (bare / sparse / herb / shrub / tree) from fractions + CHM, then community within stratum | Targets meadow ↔ shrub confusion; a fallback product when the fine class is uncertain | open |
| U6 | unmix → class | **Training-pixel purity:** flag mixed / high-soil crown footprints by fraction | Cleaner labels | open |
| C1 | class → unmix | **Class probabilities as a dryland prior:** sagebrush-class probability as a dryland-model feature or an endmember-bundle constraint (MESMA-style) | ALMO dryland model predicts 0.145 on no-sage plots and leans on elevation (E14) | I2: rejected |
| C2 | class → unmix | **Class-specific herbaceous calibration** (GV − c·D, NPV reading) by broad meadow class | CRBU +0.05 bias tracks litter under herbs; litter differs wet vs dry meadow | round 2 |
| C3 | class → unmix | **Map-wide sanity check:** mean fractions by class vs `class_taxon_lists.csv` composition | Cheap; catches gross errors the sparse validation misses | open |
| S1 | shared | **One preprocessing chain:** bad-band list (PCA still holds the 7 NEON fill bands), 2018 correction (classifier: NDVI-stratified; unmixing: uniform gain), snow / water screen | A reviewer will ask why there are two corrections for one year effect | open |
| S2 | shared | **One stable-ground benchmark** for the τ calibration and the fraction MDC; 3×3 m support for change | Same noise floor, one number | after stable9 |

Leakage guard for C1 / C2: classifier CV folds must hold out the plots that validate the unmixing.

## Experiments

| ID | Question | Design | Result |
|---|---|---|---|
| I1 | Does a fractions + SMR-residual (+ indices) feature set beat normalized PCs for classification, clustering fidelity and year invariance? | `code/joint/30_feature_set_export.R` → `code/python/experiments/class_features.py` → `code/joint/31_feature_set_benchmark.R`; same RF CV (stratified 5-fold × 3 seeds, + DOY + CHM) and metrics as `29_representation_benchmark.R`, plus a 2018 vs 2025 predicted-class flip rate at the paired points | **Rejected** for classification (below). Found a shrub band-matching bug in `02_training.R` |
| I2 | Does sagebrush-class probability improve the dryland cover model (esp. ALMO)? | `code/python/experiments/dryland_class_prior.py`: classifier-implied dryland cover Σ P(c)·q_c as a dryland-model covariate; classifier refit per CV group without training sites within 500 m; frozen pkl untouched | **Rejected** (below) |
| I3 | Dual-evidence change gating | Flip share at stable points and the class-change map share, τ alone vs τ + fraction MDC | pending |

## I1 results (2026-12-31)

Run: `data/derived/experiments/I1/run3.log`, `feature_set_benchmark.csv`. 1,205 sites, 60 classes; every arm
+ DOY + CHM; 2018 paired points ÷ gain for every arm. RF CV SE ≈ 0.003–0.007.

| Set | n | acc | meadow acc | shrub macro recall | floristic r | year noise bare / veg | flip bare / veg |
|---|---|---|---|---|---|---|---|
| **pca20** (L2 PCA, baseline) | 22 | **0.615** | **0.634** | 0.388 | 0.138 | 0.124 / 0.177 | 0.245 / 0.498 |
| pca20 + idx (8) | 30 | 0.607 | 0.624 | 0.400 | **0.180** | 0.105 / **0.156** | **0.202** / 0.502 |
| mix (bundle + SVD fractions) | 13 | 0.433 | 0.441 | 0.222 | 0.058 | 0.134 / 0.246 | 0.408 / 0.650 |
| smrP20 (SMR residual PCs) | 22 | 0.593 | 0.599 | **0.405** | 0.085 | **0.091** / 0.197 | 0.326 / **0.487** |
| mix + smrP20 | 33 | 0.588 | 0.594 | 0.379 | 0.072 | 0.107 / 0.215 | 0.279 / 0.500 |
| mix + smrL20 (landscape fit) | 33 | 0.578 | 0.592 | 0.331 | 0.155 | 0.147 / 0.222 | 0.252 / 0.519 |
| mix + smrnP20 (normalized residual) | 33 | 0.592 | 0.605 | 0.355 | 0.071 | 0.127 / 0.191 | 0.257 / 0.505 |
| mix + smrP20 + idx | 41 | 0.583 | 0.590 | 0.380 | 0.112 | 0.097 / 0.194 | 0.184 / 0.510 |
| pca20 + mix | 33 | 0.605 | 0.624 | 0.366 | 0.087 | 0.128 / 0.203 | 0.265 / 0.517 |
| pca20 + mix + idx | 41 | 0.588 | 0.600 | 0.389 | 0.119 | 0.114 / 0.184 | 0.204 / 0.510 |
| deployed28 (production table) | 28 | 0.646 | 0.637 | 0.506 | – | – | – |
| dep_pc20 (production PCs only) | 22 | 0.654 | 0.650 | 0.499 | – | – | – |

- **Nothing beats the normalized PCs in CV.** SMR residual PCs lose 2 points overall and 3.5 on meadows (+1.7 on
  shrubs), and floristic fidelity drops (0.085 vs 0.138). The residual is mostly the same information as
  PCs 2+, minus the cover signal, and cover does carry class information (dry vs wet meadow).
- **Fractions are weak features** (0.43 alone) and dilute the PCs when added (−1 point). They are a 4–6-number
  NNLS compression of the spectrum.
- **Year invariance is not fixed by any feature set.** Unweighted-RF predicted classes flip at about 50% of
  vegetated paired points whatever the features: the margin gating (`22`) is still needed. Indices give the
  best bare-ground flip rate (0.20 vs 0.25) and year noise; SMR PCs give the lowest bare year noise (0.091).
- **Indices:** −0.8 points of CV accuracy, but better floristic r and year stability. That is a weak case for adding
  them to inference, not a strong one.
- Mistake fixed during the run: `veg_spectra.rds` / `shrub_veg_spectra.rds` and `year_effect_paired.rds` hold
  L2-normalized spectra. Unmixing features need reflectance, so `30` builds plain site means from the per-pixel
  tables, and the paired points come from `year_effect_v2_spectra.parquet` (run 1 is invalid for those arms).

**Bug found: shrub band matching in `code/joint/02_training.R`.** `shrub_veg_spectra.rds` carries the
ESS-DIVE wavelength table (SWIR rounded to 10 nm), so nearest-wavelength matching maps the 348 PCA bands to
236 distinct shrub bands. The production joint table's shrub PCs disagree with correctly projected ones
(r 0.71–0.76 on PC18). 2018 meadow rows disagree too (r 0.90 on PC3, cause not yet traced). This is the same
bug fixed in the Python inference tools on 2026-11-30 (eb5198b), but `02` was never fixed. Effects:
(1) the production CV (0.646; shrub recall 0.51) is likely inflated, because shrub rows carry a processing artefact
meadow rows lack; (2) shrub training rows do not match the regenerated mosaics. Fix: match by band number
(as `resolve_kept_bands()`).
2018 meadow rows match production exactly; the r 0.90 above came from re-normalizing the stored means in this benchmark, not from production.

**Fixed and rerun 2026-12-31 (user decision):** `02` now selects shrub bands by band number with `05`'s water-mask rule
and asserts the set equals the meadow set (348 distinct). Joint CV (`data/derived/experiments/joint02_rerun.log`):

| | before | after |
|---|---|---|
| overall accuracy (unweighted / balanced) | 0.642 / 0.646 | 0.606 / 0.606 |
| meadow mean balanced recall (45 classes) | 0.566 | 0.566 |
| shrub mean balanced recall (15 classes) | 0.524 | 0.423 |
| share of misclassified shrub sites predicted as a meadow class | 0.07 | 0.62 |
| share of misclassified meadow sites predicted as a shrub class | 0.02 | 0.09 |

Biggest shrub drops: *Artemisia tridentata* 0.79 → 0.29 (now confused with MD13 / MM26), *Dasiphora fruticosa* 0.71 → 0.32,
*Sambucus racemosa* 0.42 → 0.11. Meadow recall does not move. Before the fix, shrub errors stayed inside the shrub
classes, which is the signature of a row-type tag. The new numbers are the honest shrub accuracy on these features. The
production COGs in `aop_classified/` were trained on the old table, so they carry the mismatch until re-inference
(still on hold). Sagebrush vs dry meadow is now the main shrub weakness: a target for U5 (structure stage) and for
DOY / CHM covariates.

**Decision:** keep the L2-normalized PCs as the classifier feature space. SMR outputs stay an unmixing product
(objective 5), not classifier inputs. The unmixing → classification value is in U3 (change gating), U4
(screens) and U5 (hierarchy), not in replacing features.

## I2 results (2026-12-31)

Run: `data/derived/experiments/I2_run1.log`, `I2/dryland_class_prior_metrics.csv`. 343 dev samples,
leave-one-group-out as `dryland_cover_model.py train`. Classifier: 60-class spectral RF (20 L2 PCs + the dryland
model's indices; no DOY / CHM, which the drone cells lack), refit per group without the 29–67 training sites
within 500 m. q_c from `class_taxon_lists.csv` (e.g. MD01 0.80, MD05 0.62, MD02/MD03 0.52; sagebrush and
bitterbrush shrub classes 1).

| Arm | r (all dev) | MAE | ALMO MAE | ALMO no-sage mean | ALMO no-sage > 0.10 | CRBU r | UPTA r |
|---|---|---|---|---|---|---|---|
| base (frozen design: spectra + terrain) | **0.567** | 0.092 | 0.134 | 0.143 | 0.78 | 0.290 | **0.614** |
| + class_dry | 0.560 | **0.091** | 0.132 | 0.137 | 0.72 | **0.329** | 0.556 |
| class_dry, no terrain | 0.517 | 0.094 | **0.130** | **0.124** | **0.62** | 0.275 | 0.401 |
| class_dry alone | 0.469 | 0.153 | – | – | – | – | – |

- **No gain.** Overall r is unchanged within noise (0.567 → 0.560). ALMO false dryland on no-sage plots falls
  slightly (0.143 → 0.137), and more without terrain (0.124), but overall r drops to 0.517.
- **Why:** the classifier sees the same spectra, so it makes the same confusion. The class prior alone puts 0.144
  dryland on no-sage samples (bias +0.12). The ALMO false positives are spectral look-alikes (dry,
  sparse graminoid / forb on soil), not a missing community signal.
- **Caveat:** the deployed classifier also uses snow-free DOY. A DOY raster at the drone cells could still
  separate early-melt dry meadow from sage. That is a cheap follow-up if ALMO dryland stays the bottleneck, but it is
  phenology, not the class prior.

**Decision:** keep the frozen dryland model. C1 is closed for the dryland model; C2 (class-specific
herbaceous calibration) remains for the grass/forb round.
