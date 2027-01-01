# Unmixing methods round 1 — experiment log

Started 2026-12-31 12:25. Budget: this machine, about 12–18 h. Plan context: `docs/unmixing_plan.md`
("Metrics, thresholds and benchmarks", "Thresholds frozen").

## Protocol

- **Dev sets only.** Locked sets stay unscored until the user calls a milestone. Thresholds in
  `data/small_reference/scorecard_thresholds.csv` are frozen and are not edited in this round.
- **One hypothesis per experiment.** Each experiment names the failure it targets, the change, and the
  expected effect, then runs the full dev scorecard (`code/python/unmix_scorecard.py --label "E##: ..."`), so a
  gain on one objective cannot hide a loss on another. Every run is appended to
  `data/small_reference/unmix_scorecard_log.csv` (the `options` column records the switches).
- **Explainable methods only.** Changes must fit in a methods paragraph: physically motivated
  constraints, standard spectral features, simple gates. No black-box tuning of many knobs against the dev set.
- **Adoption rule.** A change is adopted when it fixes or clearly improves its target metric without turning any
  passing metric into a fail. A move of more than 0.02 in the wrong direction on any other metric has to be argued
  explicitly in the entry. Rejected experiments stay in this log with their numbers.
- Tools: `code/python/experiments/run_sweep.sh` (parallel dev runs, appended to the log in order),
  `code/python/experiments/compare_runs.py <label prefixes>` (side-by-side table, `*` = FAIL).
- **Benchmark-definition fixes** (as opposed to method changes) are allowed only when they use a rule fixed in
  advance (for example an index threshold) that does not look at the unmixing result. They apply to dev and
  locked alike and are flagged here.
- Commit after each experiment or decision.

## Starting point (dev v2, frozen thresholds)

| Objective | Fails |
|---|---|
| 1 Grass/forb | plots_herb_bias +0.069 (CRBU +0.101); cells_gv_bias +0.053 |
| 3 Dead canopy | live_crowns_mean_dead 0.091 |
| 4 Change | stable bare NPV mean +0.026, soil mean −0.045, p95 NPV 0.224, soil 0.419 |
| guard | pure_rock_own_class_share 0.58 |

Targets for this round, in order: (1) bare-ground year stability, (2) CRBU herbaceous GV bias, (3) live-crown
false dead, (4) a dryland endmember kept in the unmixing, (5) rock as soil.

## Experiments

### E01 — Diagnose bare-ground instability (diagnostic, no method change)

Bare dev pixels (n = 415), 2018 ÷ gain vs 2025:

- **Radiometry is not the cause.** After the gain, bare pixels match between years within 1–3% (blue 0.998,
  SWIR2 1.026). Simulated 1% noise or the leftover SWIR tilt moves fractions by p95 ≈ 0.02 only.
- **Library mismatch causes the mean bias.** Unmixing both years with the 2025 library (2018 ÷ gain): NPV mean
  +0.026 → +0.005, soil −0.044 → −0.019, p95 soil 0.42 → 0.26. The linked 2018 library is a different member set,
  so the same surface gets different members.
- **NPV swings are a fitting artifact.** ΔNPV does not track the change in cellulose absorption
  (r = 0.06; sign agreement 59% on swings > 0.1). Bare ground has no cellulose feature (median CAI −0.003).
- **GV swings are surfaces the model cannot express.** Big GV swings sit on pixels with NDVI ≤ 0 in one year:
  snow (NDSI > 0.4: 7% of pixels in 2025, 9% in 2018) and wet or dark surfaces, fit as conifer GV because the
  scorecard unmixer has no water or snow members.
- Adding water and snow members everywhere is worse (water acts as a second shade member: bare soil share
  0.91 → 0.51), so they must be gated by index.

Leads to E02 (benchmark: drop snow / water pixels), E03 (same library both years), E04 (SWIR2 feature rows).

### E02 — Stable ground excludes snow and water (benchmark-definition fix) — ADOPTED

Rule fixed in advance, no unmixing involved: a stable-ground pixel is dropped when either year has NDSI > 0.4 or
NDWI > 0 (`snow_water()` in the scorecard). Applies to dev and locked. Dev: 44 of 1,002 pixels dropped (all bare).
Bare soil p95 |Δ| 0.419 → 0.238; the rest is unchanged.

### E03 — Unmix 2018 with the 2025 library (2018 ÷ gain) — ADOPTED (`--lib18 same`)

Same members in both years, so a stable surface gets the same members. Bare NPV mean +0.029 → +0.007, soil mean
−0.025 → −0.002 (both now pass), NPV p95 0.242 → 0.154, soil p95 0.238 → 0.168.
**Trade-off, argued:** conifer p95 rises (GV 0.073 → 0.092, NPV 0.065 → 0.084; both still pass), and because the
known-change test uses conifer NPV p95 as its MDC, known change falls 0.704 → 0.630 (still ≥ 0.60). Accepted: the
linked library biased every bare-ground mean beyond the threshold, and a single library is simpler to describe.
The linked 2018 library stays available for material-state checks.

### E04 — SWIR2 absorption-depth rows in the NNLS (everywhere) — REJECTED as is

Two linear band combinations are appended to the system as extra rows, weight w: cellulose depth
(CAI = ½(R2031 + R2211) − R2101) and Al-OH clay depth (½(R2120 + R2270) − R2200). Linear in reflectance, so linear
mixing holds; the rows force the fit to honour the diagnostic features rather than the overall shape alone.
w = 10 / 30 / 100: CRBU herb bias 0.101 → 0.091 / 0.074 / 0.063; pooled 0.068 → 0.063 / 0.052 / 0.048 (passes at
100); cells GV bias passes at w ≥ 30; pure NPV 0.74 → 0.83, pure soil 0.82 → 0.87, rock 0.58 → 0.64.
But in canopy, live-crown false dead 0.091 → 0.139 and known change fails (0.556): leaf water absorption overlaps
the 2100 nm feature and bark is real cellulose, so the feature does not separate dead foliage in crowns.

### E05 — Feature rows below canopy only (CHM < 2 m) — ADOPTED at w = 100 (`--feat-w 100 --no-feat-canopy`)

| w | pooled herb bias | CRBU | cells GV bias | live crowns | bare NPV / soil p95 | fails |
|---|---|---|---|---|---|---|
| E03 (0) | 0.068* | 0.101* | 0.053* | 0.091* | 0.154* / 0.168* | 7 |
| 30 | 0.052* | 0.074 | 0.043 | 0.091* | 0.160* / 0.182* | 5 |
| **100** | **0.048** | **0.063** | **0.041** | 0.091* | 0.163* / 0.195* | **4** |
| 300 | 0.050* | 0.061 | 0.046 | 0.091* | 0.158* / 0.186* | 5 |

Canopy metrics are identical to E03. **Trade-off, argued:** bare soil p95 0.168 → 0.195 (+0.027; already
failing). Accepted for clearing two objective-1 fails; bare p95 is the next target.
Why the CRBU herb bias fell: in green–litter mixtures predicted NPV was far below field NPV
(field herb share 0.70–0.85: predicted NPV 0.02 vs field 0.13); the cellulose row recovers some of that litter.

### E06 — Brightness normalization for bare-ground p95 — REJECTED (no effect, by construction)

Remaining bare swings (E03) coincide with large between-year brightness changes (median |Δ log brightness| 0.22 on
swinging pixels vs 0.13; shade p95 0.51). Unit-norm unmixing gave identical fractions: with implicit shade and
shade-normalized fractions NNLS is already scale-invariant, so the swings come from shape changes (illumination
geometry, moisture), not brightness itself. A sum-to-one constraint was slightly worse (NPV p95 0.182).

### E07 — Dead canopy = canopy-stratum NPV only — ADOPTED (`--dead canopy_npv`, now default)

Diagnosis: in dev live-crown pixels (12,402 px, 198 crowns) NPV was 0.046 general-bundle litter + 0.041 wood /
wood_crown. Ground litter seen through crown gaps is not dead canopy, so dead canopy is now the share of the
canopy-stratum NPV members (wood, wood_crown) in pixels with CHM ≥ 2 m. Same definition in the known-change test.
E07a (the adopted defaults re-run) reproduced E05b exactly: runs are deterministic.

| | live crowns mean dead | live px > 0.3 | dead-crown recall | known change |
|---|---|---|---|---|
| E05b | 0.091* | 0.081 | 0.916 | 0.630 |
| E07b | **0.045** | 0.029 | 0.873 | 0.667 |

**Trade-off, argued:** recall −0.043, still above target (0.85) and minimum (0.75); some dead crowns were
read through litter members, likely where needles have dropped and the ground shows.

### E08 — Rock guard diagnosis (no method change)

The 18 drone "pure rock" sub-cells (16 CRBU, 8 sites) have median NDVI 0.25 and a positive cellulose depth
(median CAI 0.012), and predicted NPV tracks CAI (r = 0.86). The AOP spectrum really carries a cellulose-like
feature there (crustose lichen, plants within the 1 m footprint, or co-registration). Not tuned: 18 pixels, and the
signal is in the data. Logged as a benchmark limitation for the user.

### E09 — Drop atmospherically noisy bands for bare-ground p95 — REJECTED

Offline on the stable sets (adopted config): dropping < 450 nm, the 940 / 1130 nm water-vapour wings, wider
1380 / 1880 nm windows, > 2350 nm, or all of these moves bare NPV p95 by −0.005 to +0.013 and soil p95 by
−0.016 to +0.001, and worsens conifer p95 (up to 0.103). Residual atmospheric error is not the driver.

### E10 — Co-registration / texture noise floor — DIAGNOSTIC: bare p95 is near the 1 m floor

`code/python/experiments/shift_floor.py` (extraction) + `shift_floor_analyze.py`: 3 × 3 means at all nine 1 m
offsets, both years, 371 dev stable-bare points (snow / water out); adopted unmixer.

| p95 \|Δ\| | GV | NPV | soil |
|---|---|---|---|
| 2018 vs 2025, same pixel (the scorecard metric) | 0.077 | 0.163 | 0.195 |
| 2025 vs 2025 shifted 1 m (same flight) | 0.054 | 0.073 | 0.104 |
| 2018 vs 2018 shifted 1 m | 0.040 | 0.069 | 0.088 |
| 2018 at its best-matching offset (optimistic co-registration) | 0.066 | 0.144 | 0.168 |

- The 1 m texture + offset floor alone is ≈ 0.07 (NPV) and ≈ 0.09–0.10 (soil): the per-pixel MDC minimum (0.10)
  leaves no margin for soil even for a perfect method.
- Co-registration explains little: the best of nine offsets removes ≈ 0.02, and best offsets scatter in all
  directions (no systematic shift; consistent with the stage-4d check).
- The year delta is ≈ 2× the floor: real between-flight change in spectral shape at the same spot.
- **SMR residual:** the cross-year residual difference is 4× the within-year neighbour difference (median 0.113
  vs 0.028); only 5% of points meet the plan's residual-stability criterion. The residual is strongly
  year-specific: use it for change only with care (or after a residual-space year correction, not attempted).

### E13 — Do the bare swings follow illumination or terrain? — DIAGNOSTIC: no

Spearman ρ of |ΔNPV| / |Δsoil| with |Δshade| 0.08 / 0.14, slope 0.07 / 0.00, northness 0.00 / 0.00, elevation
−0.01 / −0.10, change in blue/NIR ratio 0.09 / 0.23. Steep (> 25°) points are not worse (p95 0.160 / 0.178 vs
0.184 / 0.220). No illumination-geometry correction is indicated. **Stopped the bare-ground hunt:** what remains
is pixel-scale between-flight change on surfaces where NPV and soil are nearly interchangeable for this
library, on top of a floor at the threshold. For the user: per-pixel bare MDC at 1 m is ≈ 0.16 (NPV) and 0.20
(soil); a coarser MDC (for example 3 × 3 aggregates) could be reported alongside.

### E11 — Herbaceous GV = GV − c·D (supervised dryland cover) instead of the class-map stratum — ADOPTED (`--herb-dry model`, now default)

Diagnosis (E07 config): dev plots with field dryland > 10% that escape the class-map stratum read herb GV
+0.19 to +0.22 too high (sage counted as green); the stratum dropped 44 of the 62 such plots and is circular on
field plots (they trained the classifier).
Method: unmix without a dryland member; herbaceous GV = GV (CHM < 0.5 m) − c·D, clipped at 0, where D is the
supervised dryland cover (objective 2) and c is the GV the unmixing assigns per unit of dryland cover:
least squares without intercept on dev drone cells (Tasks A + D, 129 cells, 16 sites, 63 with dryland),
GV = 0.92·herb + **0.54**·dryland (site bootstrap 90% interval 0.41–0.63;
`code/python/experiments/dryland_gv_coef.py`). Dev plots use the model's leave-one-group-out predictions.

| | plots scored | pooled bias | ALMO | CRBU | UPTA | MAE | slope | r |
|---|---|---|---|---|---|---|---|---|
| E07b | 144 | 0.048 | −0.002 | 0.063 | 0.045 | 0.126 | 0.843 | 0.847 |
| E11 | 193 | **0.007** | −0.016 | 0.053 | −0.022 | 0.132 | 0.931 | 0.857 |

**Site-bootstrap check** (`code/python/experiments/bootstrap_ci.py`; paired, on the 119 dev plots both
configurations score; 2,000 resamples of sites / blocks): change in |bias| from dev v2 to round 1, pooled −0.049
(90% CI −0.072 to +0.009; 17 groups), CRBU −0.058 (−0.097 to −0.014), UPTA −0.007, **ALMO +0.073 (worse:
−0.001 → −0.074 on these non-stratum plots)**. Cause: the dryland model predicts 0.145 on ALMO plots with no field
sage (80% > 0.10) vs 0.17–0.24 on sagey plots: within ALMO it mostly encodes the domain, so c·D subtracts sage GV
that is not there. The class-map stratum looked better only because it is circular on these training plots.
Kept, because the model-based estimate is the honest deployment error; the lever is objective 2's per-sample
discrimination.
- **E11b / E11c (rejected):** treating D < 0.10 / < 0.20 as absent: pooled bias 0.018 / 0.042, CRBU 0.068 / 0.074,
  ALMO −0.012 / +0.036; worse overall, ALMO not fixed.

Everything else unchanged. **Locked path (done):** test plots of every year (2023 vegmap, 2025 test sites, 2026
test blocks) get D from the frozen dryland model on plot-mean spectra + terrain, the way its plot samples are built
(`dryland_plot_predict`). Smoke-tested on dev 2026 plots only. Found and fixed on the way: the pickled model
could not be loaded outside its script (`Model` on `__main__`), which would also have broken the locked objective-2
scoring (`load_dryland_model`).

### E12 — Local SVD endmembers for SMR (objective 5) — BUILT

`code/python/experiments/svd_local_ems.py`: 30 random valid 500 m blocks per domain × 1,500 random pixels of the
2025 mosaics (128,750 px; 126,867 after the snow mask). PCA on the library band mask (PC1–3: 76 / 23 / 0.5% of
variance); S, V, D = convex-hull vertices in PC1–3 spanning the largest triangle (N-FINDR with p = 3, Winter 1999),
each the mean of the 50 nearest pixels. EM sensitivity: the same on 10 random halves of the blocks.
- S: bright soil (6–7° from the soil_bare / soil_open library medians); V: 1.3° from the herb median (NDVI 0.91);
  D: ≈ 0 reflectance (deep shadow / water).
- On the dev drone substrate pixels (n = 359), unit-sum least squares, not clipped:

| | provisional (library medians) | local apex |
|---|---|---|
| misfit median | 0.022 | **0.013** |
| share misfit < 0.03 | 0.69 | **0.87** (paper ≈ 0.90) |
| fractions outside [−0.05, 1.05] | 8.6% | **0.3%** |
| EM sensitivity, min fraction r over 10 halves | — | **0.999** (plan: ≥ 0.98) |

**For the user:** the frozen objective-5 thresholds are written for the provisional EMs
(`svd_provisional_*`); the local metrics (`svd_local_*`) are logged without thresholds. Proposal: apply the same
thresholds to the local set. The published Sousa et al. (2022) EMs still need the paper or file.

**State after E11:** 3 dev fails: stable bare NPV p95 0.163, soil p95 0.195, pure rock 0.64.

## Round 1 summary (closed 2026-12-31)

Dev scorecard: **10 fails → 3** (dev v2 → E11 configuration, now the scorecard defaults). Nothing locked was
scored; thresholds untouched.

| Objective | dev v2 | round 1 | |
|---|---|---|---|
| 1 pooled herb bias / CRBU / cells GV bias | 0.068* / 0.101* / 0.053* | 0.007 / 0.053 / 0.041 | all pass; ALMO non-sage plots worse (E11) |
| 1 MAE / slope | 0.139 / 0.887 | 0.132 / 0.931 | |
| 3 live crowns dead / recall | 0.091* / 0.916 | 0.045 / 0.873 | |
| 4 bare mean Δ NPV / soil | +0.026* / −0.044* | +0.001 / +0.003 | |
| 4 bare p95 NPV / soil | 0.224* / 0.419* | 0.163* / 0.195* | at ≈ 2× the 1 m floor (E10) |
| 4 conifer p95 GV / NPV; known change | 0.073 / 0.065; 0.70 | 0.092 / 0.084; 0.67 | pass |
| 5 SVD misfit / out of range | 0.022 / 8.6% (provisional) | 0.013 / 0.3% (local, E12) | |
| guard rock | 0.578* | 0.64* | benchmark limitation (E08) |

**Decisions for the user**
1. Apply the frozen objective-5 thresholds to the local SVD EMs (`svd_local_*`)?
2. Bare-ground per-pixel MDC: the 0.10 limit sits on the 1 m floor. Keep it as an aspirational fail, or add a
   coarser-support MDC alongside (no threshold change without you)?
3. Rock guard: the 18 drone "pure rock" cells carry a real cellulose-like signal; keep, re-label, or drop?
4. ALMO herbaceous error now tracks the dryland model's per-sample discrimination: worth a round on objective 2?
5. Milestone: the configuration is a candidate for the first locked run when you call it.

### Draft methods text (adopted pipeline)

> Fractional cover was estimated per 1 m pixel by non-negative least squares on a domain-specific endmember bundle
> with an implicit zero-reflectance shade term; fractions are reported normalized by the non-shade total. Bands
> in the 1340–1450 and 1800–1950 nm water absorption windows, beyond 2400 nm, and NEON fill bands were excluded.
> Below canopy (lidar CHM < 2 m), two linear absorption-depth features, the cellulose absorption index
> (½(R2031 + R2211) − R2101) and an Al-OH clay depth (½(R2120 + R2270) − R2200), were appended to the spectrum and
> to each endmember as additional rows with weight 100, so that the fit honours the diagnostic SWIR features of
> non-photosynthetic vegetation and soil; because both are linear in reflectance, the linear mixing model is
> preserved. In canopy pixels (CHM ≥ 2 m) wood and dead-crown endmembers were added to the bundle, and dead-canopy
> cover was defined as the fraction of those canopy members only, so that ground litter visible through crown
> gaps is not counted as dead canopy. Herbaceous green cover was computed as green vegetation in pixels with CHM
> < 0.5 m minus 0.54 × the dryland-shrub cover predicted by a separate supervised model; the coefficient is the
> green fraction the unmixing assigns per unit of dryland-shrub cover, estimated by least squares on 129 drone
> cells with point-intercept cover (site-bootstrap 90% interval 0.41–0.63). For change, 2018 imagery was divided
> by a per-band radiometric gain and unmixed with the same 2025 endmember library, so that unchanged surfaces
> receive the same members in both years. Substrate–vegetation–dark (SVD) endmembers for the spectral mixture
> residual were taken as the apexes of the largest triangle on the convex hull of the first three principal
> components of 126,867 random pixels from the three 2025 mosaics (snow excluded), each averaged over the 50
> nearest pixels, and inverted by unit-sum least squares.

## User decisions on round 1 (2026-12-31) and follow-ups

1. **Objective-5 thresholds revised** (user): the provisional-EM rows are replaced by the local-EM metrics —
   misfit median ≤ 0.03 (target 0.02), share misfit < 0.03 ≥ 0.80 (target 0.90), share outside [−0.05, 1.05] ≤ 0.10
   (target 0.05), EM sensitivity min r ≥ 0.98 (target 0.99). Dev: 0.013 / 0.87 / 0.003 / 0.999, all pass (share
   below its target). The provisional metrics stay logged as diagnostics. Objective 5 has no locked set.
2. **3 × 3 m block change** (user): see "Stable-ground support" below.
3. **Lichen-covered rock** (user): Task C "pure rock" cells whose AOP spectrum has CAI above the midpoint
   between the rock members' maximum (0.0021) and the lichen_rock members' minimum (0.0144), i.e. CAI > 0.0083,
   are re-labelled lichen-covered rock (`data/small_reference/taskc_lichen_covered_rock.csv`, 9 of 18; their drone
   lichen share is 0.125–0.19 vs mostly 0–0.06). Rule is spectral, not from the unmixing. Pure rock guard: 0.88
   on the remaining 9 (pass); lichen-covered rock reads 0.40 soil (diagnostic, no threshold).
4. **Grass/forb accuracy round** — next, after the locked run.
5. **First locked run** approved for the round-1 configuration.

Dev after 1 + 3: 2 fails (bare p95 NPV, soil).

### Stable-ground support: 1 m vs 3 × 3 m block change (decision 2)

`build_benchmarks.py stable9` extracts the nine raw 1 m pixels around every stable point, both years (2,093
points; 8 shards, ~2 h). `unmix_scorecard.score_stable_support` unmixes each pixel and logs 1 m (centre pixel)
and 3 × 3 (mean of the nine unmixed fractions) change as diagnostics. The frozen thresholds stay on the legacy
metrics. Check: the conifer 1 m rows reproduce the legacy single-pixel metrics exactly.

| dev p95 \|Δ\| | bare GV | bare NPV | bare soil | conifer GV | conifer NPV | conifer soil |
|---|---|---|---|---|---|---|
| 1 m (centre pixel) | 0.113 | 0.167 | 0.199 | 0.092 | 0.084 | 0.049 |
| 3 × 3 m (mean of unmixed pixels) | 0.096 | 0.141 | 0.179 | 0.090 | 0.080 | 0.037 |
| legacy (bare: unmixed 3 × 3 mean spectrum) | 0.077 | 0.163 | 0.195 | 0.092 | 0.084 | 0.049 |

Mean 3 × 3 deltas are small (bare |mean| ≤ 0.005; conifer GV −0.015, NPV +0.012).

- **3 × 3 support helps little:** bare NPV / soil p95 fall by about 0.02, and both stay above 0.07.
- **No georegistration offset (dev, L2-normalized spectra, 2018 / gain):** the 2018 centre pixel best matches the
  2025 centre in 11% (bare) and 10% (conifer) of points, about the 1/9 expected by chance. The best-match
  offsets scatter in every direction, and the centre has the lowest median distance (bare 0.028; neighbours
  0.031–0.035).
- **The year difference swamps spatial texture:** the cross-year distance is 2.3× the within-2025
  adjacent-pixel distance (0.028 vs 0.012). The SMR residual shows the same, at a cross-year to neighbour median
  of 2.96, with only 16% of bare points at or below their neighbour difference.
- **Verdict on "more broadly":** a coarser support is not a georegistration fix, because there is no
  misregistration to fix. Report 3 × 3 change as a companion product, with a bare MDC of about 0.14 (NPV) and
  0.18 (soil) against 0.17 / 0.20 at 1 m. Do not move the thresholds or the default support.

### First locked run (decision 5; round-1 configuration, commit 6206b7a)

`unmix_scorecard.py --sets locked`; frozen dryland pkl md5 checked. The locked set fails 6 of 26 thresholded
metrics, against 2 on dev. Objective 5 has no locked set.

| metric | dev | locked | target / min | locked |
|---|---|---|---|---|
| plots herb bias (pooled) | +0.007 (193) | −0.053 (332) | 0.03 / 0.05 | FAIL |
| plots herb MAE (pooled) | 0.132 | 0.163 | 0.12 / 0.14 | FAIL |
| plots herb slope (pooled) | 0.93 | 0.75 | 0.9 / 0.8–1.2 | FAIL |
| plots herb bias, CRBU | +0.053 (70) | −0.070 (255) | 0.05 / 0.08 | pass |
| cells GV bias / r | +0.041 / 0.81 (64) | +0.025 / 0.90 (24) | | pass |
| dead crowns recall ≥ 0.3 | 0.87 (71) | 0.83 (78) | 0.85 / 0.75 | pass |
| live crowns mean dead / pixel share > 0.3 | 0.045 / 0.029 | 0.022 / 0.008 | | pass |
| stable bare NPV / soil p95 | 0.163 / 0.195 | 0.156 / 0.194 | 0.07 / 0.10 | FAIL (both) |
| stable conifer GV / NPV p95 | 0.092 / 0.084 | 0.092 / 0.079 | 0.07 / 0.10 | pass |
| known change: dead increase > MDC | 0.67 (27) | 0.375 (24) | 0.8 / 0.6 | FAIL |
| dryland model sample r / group r / slope / MAE | 0.57 / 0.84 / 0.76 / 0.042 | 0.55 / 0.86 / 0.82 / 0.045 | | pass |

- **Herbaceous GV (objective 1):** the pooled fail comes from the 2023 vegmap plots (B2: 181 CRBU 1 m² plots,
  locked-only by design, so dev has none). They are scored against 2025 imagery, two seasons after the field
  survey, and read low (bias −0.120, MAE 0.190, r 0.54). The 2025 and 2026 plots hold up: locked bias
  +0.051 / −0.085 and MAE 0.124 / 0.158 against dev +0.036 / −0.068 and 0.134 / 0.125. Without B2 the locked herb
  pool would be about +0.027 bias (151 plots, computed from the logged per-source rows).
- **Bare-ground p95:** the same as dev; this is the known 1 m floor (E10, E13, support check above).
- **Known change (dead crowns, CRBU):** the largest dev–locked gap. It is 0.29 at n = 24–27, about 2.2 SE, and
  `no_decrease` is 0.42 against 0.70 on dev. Not diagnosed on the locked set (protocol); candidates for the next
  dev round are 2018 grey-phase mortality and crown-edge pixels.
- Dead-crown detection, live-crown false positives, drone cells and the dryland model all generalize, with
  locked values at or better than dev.

# Round 2 — grass/forb accuracy (started 2026-12-31, after the user's go-ahead)

Same protocol. Nothing that the first locked run depends on is changed until that run is done: experimental
dryland models are written with a `_r2...` tag (`dryland_cover_model.py --tag`; untagged training of an
experimental model is refused), and the frozen `dryland_cover_rf.pkl` is checked by md5 (24e9f270...).

### R2-D1 — Where does the objective-1 error come from? (diagnostic, round-1 configuration)

| domain | bias, model D | bias, field D (oracle) | MAE, model D | MAE, oracle |
|---|---|---|---|---|
| ALMO | −0.016 | −0.020 | 0.148 | **0.106** |
| CRBU | +0.053 | +0.055 | 0.114 | 0.107 |
| UPTA | −0.022 | −0.021 | 0.133 | 0.132 |

- ALMO per-plot error is mostly dryland-estimate error (oracle D cuts MAE by 0.04).
- CRBU's +0.05 bias is untouched by D. Its error rises with field NPV (Spearman +0.27) and falls with field herb
  share (−0.41): litter among or under green herbs is still under-detected, part of which may be geometry (field
  litter cover includes litter beneath the canopy, which the sensor cannot see).

### E14 — Unmixing + SVD fractions as dryland-model covariates — REJECTED

Covariates u_gv, u_npv, u_soil, u_shade (round-1 unmixing of the sample spectrum) and local SVD S/V/D added to the
RF. Dev leave-one-group-out: per-sample r 0.567 → 0.539, slope 0.33 → 0.32, detection 0.80 → 0.80, false presence
0.29 → 0.28. Top feature is elevation (0.17): the model mostly learns an elevation / domain prior, which is the
ALMO false-presence mechanism. With 343 dev samples in 25 groups, within-domain discrimination looks
data-limited rather than feature-limited.
