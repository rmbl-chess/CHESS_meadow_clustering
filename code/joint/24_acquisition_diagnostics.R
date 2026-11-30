# 24_acquisition_diagnostics.R — what drives the 2018->2025 year effect?
#
# Step 1 of the phenology-aware harmonization. Partitions the paired-point
# 2018/2025 spectral difference (raw, and after the production NDVI-bin
# correction) among covariate blocks:
#   pheno    HLS stage at each year's own acquisition day: days since
#            midGUP, relative LAI (fraction of the season's q05..q95 range)
#   radiom   flight day (factor, each year) + signed backscatter view zenith
#            (GLT scan position x sun/view relative azimuth)
#   illum    local solar incidence cos(i), each year
#   elev     elevation
#   amount   mean NDVI (what the current correction keys on)
#   cond     REGIONAL greenness condition: 500 m focal mean of the 30 m
#            Δ peak LAI (HLS q95, 2025 − 2018) over vegetated cells
#   local    local − regional Δ peak LAI (mostly real local change; a
#            harmonization must NOT absorb this block)
# then checks whether the change maps (23_class_change.R) line up with the
# 2018/2025 stage mismatch.
#
# v2 (2026-11-30): runs on the v2 design (code/joint/26) + re-extracted v1
# points. The calibration set (`use`) excludes purposes chosen FOR real change
# (local_change, audit_*); those stay in the RDS for later checks.
#
# Inputs:
#   data/derived/year_effect_v2/year_effect_v2_spectra.parquet   (Hub extractor)
#   data/derived/year_effect_v2/spectra_acq_covariates.csv       (extract_acquisition_covariates.py)
#   data/derived/year_effect_v2/cache_family_3m.tif              (26)
#   data/derived/acq_covariates/CRBU_{2018,2025}_{acq,hls_stage}_30m.tif
#   data/small_reference/year_effect_correction_2018_to_2025_by_ndvi.csv
#   data/derived/{sagebrush,willow}_change_300m.tif
#   R3D009 DEM, R5D013 slope, R5D006 aspect, R4D061 / R6D007 snow persistence (rSDP)
# Outputs (data/derived/year_effect_v2/):
#   year_effect_paired_covariates.csv   (one row per paired point)
#   year_effect_paired.rds              (-> 25)
#   year_effect_variance_partition.csv
#   year_effect_flightday_summary.csv
#   docs/figures/acq_diagnostics_maps.png
#   docs/figures/acq_diagnostics.pdf

suppressPackageStartupMessages({
  library(tidyverse)
  library(terra)
  library(nanoparquet)
  library(mgcv)
  library(rSDP)
})
terra::terraOptions(progress = 0)
set.seed(42)

domain     <- "CRBU"
agl_m      <- 1000      # nominal NEON flying height above ground
acq_dir    <- "data/derived/acq_covariates"
min_line_frac <- 2 / 3  # 3x3 window mostly within one flight line
v2_dir     <- "data/derived/year_effect_v2"
regional_r <- 500       # m, as in 26
calib_purposes <- c("fit", "invariant", "v1_reextract")
families <- c(sagebrush = 1, dry_meadow = 2, mesic_meadow = 3,
              wet_meadow = 4, riparian_shrub = 5, other_shrub = 6,
              conifer = 7, deciduous_tree = 8, bare = 9)   # = 26

# --- 1. Spectra: L2-normalize, pair, current correction -------------------
spec <- nanoparquet::read_parquet(file.path(v2_dir, "year_effect_v2_spectra.parquet"))
wls  <- readr::read_csv("data/raw/ESS-DIVE-Spectra/wavelengths_2025.csv",
                        show_col_types = FALSE) |>
  dplyr::transmute(band_number = as.integer(band_number),
                   wavelength_nm = center_wavelength * 1000)
band_cols <- sprintf("rfl_band_%d", wls$band_number)
good_band <- with(wls, wavelength_nm >= 400 & wavelength_nm <= 2400 &
                    !(wavelength_nm > 1340 & wavelength_nm < 1450) &
                    !(wavelength_nm > 1800 & wavelength_nm < 1950))
bi <- function(nm) which.min(abs(wls$wavelength_nm - nm))

raw <- as.matrix(spec[, band_cols])
# Snow screen on raw reflectance (scale-free NDSI, green vs SWIR1).
spec$ndsi <- (raw[, bi(560)] - raw[, bi(1640)]) / (raw[, bi(560)] + raw[, bi(1640)])
nrm <- sqrt(rowSums(raw^2, na.rm = TRUE)); nrm[!is.finite(nrm) | nrm == 0] <- NA
l2 <- raw / nrm
spec$ndvi_l2 <- (l2[, bi(860)] - l2[, bi(660)]) / (l2[, bi(860)] + l2[, bi(660)])

i18 <- which(spec$year == 2018L); i25 <- which(spec$year == 2025L)
ids <- intersect(spec$point_id[i18], spec$point_id[i25])
m18 <- l2[i18[match(ids, spec$point_id[i18])], ]
m25 <- l2[i25[match(ids, spec$point_id[i25])], ]
pts <- spec[i18[match(ids, spec$point_id[i18])],
            c("point_id", "x_utm", "y_utm", "point_type", "purpose",
              "stratum", "fold", "ndvi_l2", "ndsi")] |>
  dplyr::rename(ndvi18 = ndvi_l2, ndsi18 = ndsi) |>
  dplyr::mutate(ndvi25 = spec$ndvi_l2[i25[match(ids, spec$point_id[i25])]],
                ndsi25 = spec$ndsi[i25[match(ids, spec$point_id[i25])]])
cat(sprintf("Paired points: %d\n", nrow(pts)))

# Production correction: bin by the 2018 site NDVI (as 04_join_spectra does).
cor <- readr::read_csv(
  "data/small_reference/year_effect_correction_2018_to_2025_by_ndvi.csv",
  show_col_types = FALSE)
bins <- c("ndvi_lt_0.20", "ndvi_0.20_0.40", "ndvi_0.40_0.60",
          "ndvi_0.60_0.80", "ndvi_ge_0.80")
dmat <- cor |> dplyr::select(band_number, ndvi_bin, delta) |>
  tidyr::pivot_wider(names_from = ndvi_bin, values_from = delta) |>
  dplyr::arrange(band_number)
b18 <- as.character(cut(pts$ndvi18, c(-Inf, .2, .4, .6, .8, Inf),
                        labels = bins, right = FALSE))
delta_rows <- t(as.matrix(dmat[, bins]))[match(b18, bins), , drop = FALSE]
delta_rows[is.na(delta_rows)] <- 0
diff_raw <- m25 - m18
diff_cor <- m25 - (m18 + delta_rows)

# --- 2. Covariates ---------------------------------------------------------
acq <- readr::read_csv(file.path(v2_dir, "spectra_acq_covariates.csv"),
                       show_col_types = FALSE)
wide_cov <- acq |>
  dplyr::select(point_id, year, line_idx, line_frac, date, acq_doy,
                acq_hour_utc, xtrack_m,
                sunlit_frac, solar_zenith, solar_azimuth,
                hls_midGUP, hls_peakDOY, hls_days_since_gup,
                hls_days_since_peak, hls_rel_lai_30m, hls_lai_acq_30m,
                hls_LAIamp, hls_lai_q95, hls_gup_fillmethod,
                hls_peak_fillmethod, hls_phenoSNR) |>
  tidyr::pivot_wider(names_from = year, values_from = -c(point_id, year),
                     names_glue = "{.value}_{year}")
d <- pts |> dplyr::left_join(wide_cov, by = "point_id")

# Topography + snow persistence at points.
xy <- terra::vect(d[, c("x_utm", "y_utm")], geom = c("x_utm", "y_utm"),
                  crs = "EPSG:32613")
grab <- function(id, layer = 1) {
  r <- rSDP::sdp_get_raster(id)
  if (terra::nlyr(r) > 1) r <- r[[layer]]
  terra::extract(r, terra::project(xy, terra::crs(r)), ID = FALSE)[[1]]
}
cat("Extracting DEM / slope / aspect / snow persistence ... ")
d$elev   <- grab("R3D009")
d$slope  <- grab("R5D013")
d$aspect <- grab("R5D006")
d$snow_clim <- grab("R4D061")
r6 <- rSDP::sdp_get_raster("R6D007")
d$snow_2018 <- terra::extract(r6[[grep("2018", names(r6))]],
                              terra::project(xy, terra::crs(r6)), ID = FALSE)[[1]]
cat("done\n")

# 2025 lifeform family (3 m, as in 26) and the regional / local Δ peak LAI.
fam_r <- terra::rast(file.path(v2_dir, "cache_family_3m.tif"))
d$family_map <- names(families)[match(
  terra::extract(fam_r, xy, ID = FALSE)[[1]], families)]
s18 <- terra::rast(file.path(acq_dir, sprintf("%s_2018_hls_stage_30m.tif", domain)))
s25 <- terra::rast(file.path(acq_dir, sprintf("%s_2025_hls_stage_30m.tif", domain)))
dq <- s25[["lai_q95"]] - s18[["lai_q95"]]
veg30 <- max(s18[["lai_q95"]], s25[["lai_q95"]]) > 0.3
w <- terra::focalMat(dq, regional_r, "circle")
w[w > 0] <- 1; w[w == 0] <- NA   # terra: NA (not 0) excludes a cell
regional <- terra::focal(terra::mask(dq, veg30, maskvalues = c(0, NA)), w,
                         "mean", na.rm = TRUE)
d$dq_local    <- terra::extract(dq, xy, ID = FALSE)[[1]]
d$regional_dq <- terra::extract(regional, xy, ID = FALSE)[[1]]
d$dev_dq      <- d$dq_local - d$regional_dq

# View geometry. CRBU lines are flown N-S and xtrack_m is the pixel's signed
# easting offset from its line's track centre (+ = east of track), so the
# sensor lies due west (xtrack > 0) or due east of the pixel. VZA from the
# offset and a nominal AGL. Backscatter (sensor on the sun side, toward the
# hotspot) is rel_az ~ 0; bs_vza = VZA * cos(rel_az) is the signed view
# zenith in the solar principal plane, + = backscatter. Morning sun is in
# the ESE, so pixels WEST of track are the backscatter side.
view_geom <- function(xtrack, saz) {
  vza <- atan(abs(xtrack) / agl_m) * 180 / pi
  vaz <- ifelse(xtrack > 0, 270, 90)
  rel <- abs(((saz - vaz + 180) %% 360) - 180)
  vza * cos(rel * pi / 180)
}
cos_inc <- function(sza, saz, slope, aspect) {
  z <- sza * pi / 180; s <- slope * pi / 180
  cos(z) * cos(s) + sin(z) * sin(s) * cos((saz - aspect) * pi / 180)
}
for (y in c(2018, 2025)) {
  g <- function(v) d[[paste0(v, "_", y)]]
  d[[paste0("bs_vza_", y)]] <- view_geom(g("xtrack_m"), g("solar_azimuth"))
  d[[paste0("cosi_", y)]] <- cos_inc(g("solar_zenith"), g("solar_azimuth"),
                                     d$slope, d$aspect)
}
d <- d |> dplyr::mutate(
  day_2018 = factor(format(as.Date(date_2018), "%m-%d")),
  day_2025 = factor(format(as.Date(date_2025), "%m-%d")),
  ndvi_avg = (ndvi18 + ndvi25) / 2,
  d_stage_gup = hls_days_since_gup_2025 - hls_days_since_gup_2018,
  d_rel_lai   = hls_rel_lai_30m_2025 - hls_rel_lai_30m_2018,
  d_acq_doy   = acq_doy_2025 - acq_doy_2018,
  d_midgup    = hls_midGUP_2025 - hls_midGUP_2018,
  snow_anom_2018 = snow_2018 - snow_clim,
  melt_band = cut(snow_clim, c(-Inf, 120, 145, Inf),
                  labels = c("early (<120)", "mid (120-145)", "late (>145)")),
  snow_any = pmax(ndsi18, ndsi25) > 0.4 & point_type == "non_vegetated",
  calib = purpose %in% calib_purposes,
  qual = sunlit_frac_2018 == 1 & sunlit_frac_2025 == 1 &
        line_frac_2018 >= min_line_frac & line_frac_2025 >= min_line_frac &
        !snow_any &
        is.finite(hls_days_since_gup_2018) & is.finite(hls_days_since_gup_2025) &
        is.finite(bs_vza_2018) & is.finite(bs_vza_2025) &
        is.finite(cosi_2018) & is.finite(cosi_2025) &
        is.finite(regional_dq) & is.finite(dev_dq),
  use = calib & qual
)
cat("\nScreening (paired points):\n")
print(with(d, c(
  n = nrow(d),
  shaded_either = sum(!(sunlit_frac_2018 == 1 & sunlit_frac_2025 == 1), na.rm = TRUE),
  line_edge = sum(!(line_frac_2018 >= min_line_frac & line_frac_2025 >= min_line_frac), na.rm = TRUE),
  snow = sum(snow_any, na.rm = TRUE),
  passed_screen = sum(qual, na.rm = TRUE),
  used_calibration = sum(use, na.rm = TRUE))))
d$use[is.na(d$use)] <- FALSE; d$qual[is.na(d$qual)] <- FALSE
cat("\nCalibration points by purpose x lifeform (2025 map):\n")
print(with(d[d$use, ], table(family_map, purpose, useNA = "ifany")))

readr::write_csv(d, file.path(v2_dir, "year_effect_paired_covariates.csv"))
saveRDS(list(d = d, m18 = m18, m25 = m25, delta_ndvi = delta_rows,
             wls = wls, good_band = good_band),
        file.path(v2_dir, "year_effect_paired.rds"))

# --- 3. Descriptives: flight days, stage mismatch -------------------------
fd <- d |> dplyr::filter(!is.na(day_2018)) |>
  tidyr::pivot_longer(c(day_2018, day_2025), names_to = "year",
                      values_to = "day", names_prefix = "day_") |>
  dplyr::group_by(year, day) |>
  dplyr::summarise(n = dplyr::n(), elev_mean = mean(elev, na.rm = TRUE),
                   snow_clim_mean = mean(snow_clim, na.rm = TRUE),
                   .groups = "drop")
readr::write_csv(fd, file.path(v2_dir, "year_effect_flightday_summary.csv"))
cat("\nFlight days x mean elevation of the points flown:\n")
print(as.data.frame(fd))

cat("\nStage mismatch by melt band (vegetated, used points):\n")
print(as.data.frame(
  d |> dplyr::filter(use, point_type == "vegetated") |>
    dplyr::group_by(melt_band) |>
    dplyr::summarise(n = dplyr::n(),
                     acq18 = median(acq_doy_2018), acq25 = median(acq_doy_2025),
                     gup18 = median(hls_midGUP_2018, na.rm = TRUE),
                     gup25 = median(hls_midGUP_2025, na.rm = TRUE),
                     stage18 = median(hls_days_since_gup_2018),
                     stage25 = median(hls_days_since_gup_2025),
                     d_stage = median(d_stage_gup),
                     rel18 = median(hls_rel_lai_30m_2018, na.rm = TRUE),
                     rel25 = median(hls_rel_lai_30m_2025, na.rm = TRUE),
                     snow_anom18 = median(snow_anom_2018, na.rm = TRUE),
                     regional_dq = median(regional_dq, na.rm = TRUE),
                     .groups = "drop")), digits = 3)

# --- 4. Variance partition of the difference spectra ----------------------
blocks <- list(
  pheno  = "s(hls_days_since_gup_2018, k = 5) + s(hls_days_since_gup_2025, k = 5) + s(hls_rel_lai_30m_2018, k = 5) + s(hls_rel_lai_30m_2025, k = 5)",
  radiom = "day_2018 + day_2025 + s(bs_vza_2018, k = 5) + s(bs_vza_2025, k = 5)",
  illum  = "s(cosi_2018, k = 5) + s(cosi_2025, k = 5)",
  elev   = "s(elev, k = 5)",
  amount = "s(ndvi_avg, k = 5)",
  cond   = "s(regional_dq, k = 5)",
  local  = "s(dev_dq, k = 5)"
)

partition <- function(diff, sel, label, n_pc = 8) {
  X <- diff[sel, good_band]
  pc <- prcomp(X, center = TRUE, scale. = FALSE)
  vexp <- pc$sdev^2 / sum(pc$sdev^2)
  n_pc <- min(n_pc, ncol(pc$x))
  dd <- d[sel, ]
  dd$day_2018 <- droplevels(dd$day_2018); dd$day_2025 <- droplevels(dd$day_2025)
  r2 <- function(f, y) {
    dd$y <- y
    m <- mgcv::gam(as.formula(paste("y ~", f)), data = dd, method = "REML")
    summary(m)$r.sq
  }
  purrr::map_dfr(seq_len(n_pc), function(j) {
    y <- pc$x[, j]
    full <- r2(paste(unlist(blocks), collapse = " + "), y)
    purrr::map_dfr(names(blocks), function(b) {
      tibble::tibble(
        target = label, pc = j, var_frac = vexp[j], block = b,
        r2_alone  = r2(blocks[[b]], y),
        r2_unique = full - r2(paste(unlist(blocks[names(blocks) != b]),
                                    collapse = " + "), y),
        r2_full = full)
    })
  })
}

vp <- list()
for (pt in c("vegetated", "non_vegetated")) {
  sel <- d$use & d$point_type == pt
  cat(sprintf("\nVariance partition: %s (n = %d)\n", pt, sum(sel)))
  vp[[paste(pt, "raw")]] <- partition(diff_raw, sel, paste(pt, "raw"))
  vp[[paste(pt, "ndvi_corrected")]] <- partition(diff_cor, sel,
                                                 paste(pt, "ndvi_corrected"))
}
vp <- dplyr::bind_rows(vp)
readr::write_csv(vp, file.path(v2_dir, "year_effect_variance_partition.csv"))

# Variance-weighted over the PCs kept (share of the PCs' total variance).
vp_sum <- vp |>
  dplyr::group_by(target, block) |>
  dplyr::summarise(
    pcs_var = sum(var_frac),
    r2_alone  = sum(var_frac * r2_alone)  / sum(var_frac),
    r2_unique = sum(var_frac * r2_unique) / sum(var_frac),
    r2_full   = sum(var_frac * r2_full)   / sum(var_frac),
    .groups = "drop")
cat("\nVariance-weighted R2 per block (top 8 PCs of the difference spectra):\n")
print(as.data.frame(vp_sum), digits = 3)

# Mean (not variance) part: how much of the *mean* corrected offset still
# tracks stage? Mean residual spectrum by d_stage tercile.
veg <- d$use & d$point_type == "vegetated"
terc <- cut(d$d_stage_gup[veg], quantile(d$d_stage_gup[veg], 0:3 / 3),
            include.lowest = TRUE)
mean_by <- function(diff, lab) {
  purrr::map_dfr(levels(terc), function(t) {
    tibble::tibble(wavelength_nm = wls$wavelength_nm,
                   resid = colMeans(diff[veg, ][terc == t, , drop = FALSE]),
                   tercile = t, target = lab)
  })
}
mres <- dplyr::bind_rows(mean_by(diff_raw, "raw"),
                         mean_by(diff_cor, "NDVI-corrected")) |>
  dplyr::mutate(resid = ifelse(good_band[match(wavelength_nm, wls$wavelength_nm)],
                               resid, NA))

# Mean corrected NIR-plateau residual (800-900 nm) by lifeform x regional
# condition quartile: what an NDVI-binned correction leaves behind.
nir <- which(wls$wavelength_nm >= 800 & wls$wavelength_nm <= 900)
fam_cond <- d |> dplyr::mutate(
  nir_raw = rowMeans(diff_raw[, nir]), nir_cor = rowMeans(diff_cor[, nir])) |>
  dplyr::filter(use, point_type == "vegetated", !is.na(family_map)) |>
  dplyr::mutate(cond_q = cut(regional_dq,
                             quantile(regional_dq, 0:4 / 4, na.rm = TRUE),
                             include.lowest = TRUE)) |>
  dplyr::group_by(family_map, cond_q) |>
  dplyr::summarise(n = dplyr::n(), nir_raw = mean(nir_raw),
                   nir_cor = mean(nir_cor), .groups = "drop")
readr::write_csv(fam_cond, file.path(v2_dir, "year_effect_nir_by_family_condition.csv"))
cat("\nMean 2025-2018 NIR (800-900 nm, L2) residual by lifeform x regional ΔLAI quartile:\n")
print(as.data.frame(fam_cond), digits = 3)

# --- 5. Change maps vs stage mismatch -------------------------------------
st18 <- terra::rast(file.path(acq_dir, sprintf("%s_2018_hls_stage_30m.tif", domain)))
st25 <- terra::rast(file.path(acq_dir, sprintf("%s_2025_hls_stage_30m.tif", domain)))
a18  <- terra::rast(file.path(acq_dir, sprintf("%s_2018_acq_30m.tif", domain)))
a25  <- terra::rast(file.path(acq_dir, sprintf("%s_2025_acq_30m.tif", domain)))
dstage <- st25[["days_since_gup"]] - st18[["days_since_gup"]]
drel   <- st25[["rel_lai"]] - st18[["rel_lai"]]
names(dstage) <- "d_stage_gup"; names(drel) <- "d_rel_lai"

chg_tbl <- purrr::map_dfr(c("sagebrush", "willow"), function(g) {
  f <- sprintf("data/derived/%s_change_300m.tif", g)
  if (!file.exists(f)) return(NULL)
  ch <- terra::rast(f)
  ds <- terra::resample(dstage, ch, method = "average")
  dr <- terra::resample(drel, ch, method = "average")
  sc <- terra::resample(terra::project(rSDP::sdp_get_raster("R4D061"),
                                       ch), ch, method = "average")
  tibble::tibble(group = g, delta = terra::values(ch)[, 1],
                 d_stage = terra::values(ds)[, 1],
                 d_rel = terra::values(dr)[, 1],
                 snow_clim = terra::values(sc)[, 1]) |>
    tidyr::drop_na()
}) |>
  dplyr::mutate(melt_band = cut(snow_clim, c(-Inf, 120, 145, Inf),
                                labels = c("early (<120)", "mid (120-145)", "late (>145)")))
cat("\nChange (300 m) vs stage mismatch, Spearman rho:\n")
print(as.data.frame(
  chg_tbl |> dplyr::group_by(group, melt_band) |>
    dplyr::summarise(n = dplyr::n(),
                     rho_dstage = cor(delta, d_stage, method = "spearman"),
                     rho_drel   = cor(delta, d_rel,   method = "spearman"),
                     .groups = "drop")), digits = 3)

# --- 6. Figures ------------------------------------------------------------
dir.create("docs/figures", showWarnings = FALSE)
map_df <- function(r, lab) {
  as.data.frame(r, xy = TRUE, na.rm = TRUE) |>
    setNames(c("x", "y", "value")) |> dplyr::mutate(panel = lab)
}
theme_map <- theme_void(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
pm1 <- ggplot(dplyr::bind_rows(map_df(floor(a18[["acq_doy"]]), "2018"),
                               map_df(floor(a25[["acq_doy"]]), "2025")) |>
                dplyr::mutate(date = format(as.Date(value - 1,
                  origin = paste0(ifelse(panel == "2018", 2018, 2025), "-01-01")), "%b %d")),
              aes(x, y, fill = date)) +
  geom_raster() + coord_equal() + facet_wrap(~panel) +
  scale_fill_viridis_d(option = "turbo", name = NULL) +
  labs(title = "AOP acquisition date (modal flight line, 30 m)") + theme_map
pm2 <- ggplot(map_df(dstage, "d_stage"), aes(x, y, fill = pmax(pmin(value, 40), -40))) +
  geom_raster() + coord_equal() +
  scale_fill_gradient2(low = "#2166ac", mid = "grey95", high = "#b2182b",
                       name = "days (clipped ±40)") +
  labs(title = "Stage mismatch: days-since-green-up, 2025 − 2018",
       subtitle = "+ = 2025 flown later in its season than 2018") + theme_map
ggsave("docs/figures/acq_diagnostics_maps.png", pm1, width = 10, height = 7, dpi = 150, bg = "white")
ggsave("docs/figures/acq_diagnostics_dstage_map.png", pm2, width = 6, height = 7, dpi = 150, bg = "white")

grDevices::cairo_pdf("docs/figures/acq_diagnostics.pdf", width = 11, height = 7,
                     onefile = TRUE)
print(pm1); print(pm2)
print(ggplot(vp_sum, aes(block, r2_unique, fill = block)) +
        geom_col() + facet_wrap(~target, nrow = 1) +
        geom_point(aes(y = r2_alone), shape = 21, fill = "white", size = 2) +
        labs(y = "variance-weighted R² (bar = unique, dot = alone)",
             x = NULL, title = "What explains the 2018↔2025 difference spectra?",
             subtitle = "Top-8 PCs of the paired L2-normalized difference; sunlit, single-line, snow-free points") +
        theme_minimal(base_size = 10) +
        theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1)))
print(ggplot(mres, aes(wavelength_nm, resid, colour = tercile)) +
        geom_hline(yintercept = 0, colour = "grey60") +
        geom_line(na.rm = TRUE) + facet_wrap(~target, ncol = 1) +
        scale_colour_brewer(palette = "RdBu", direction = -1,
                            name = "Δ days-since-GUP tercile") +
        labs(y = "mean 2025 − 2018 (L2-normalized)",
             title = "Vegetated points: mean difference spectrum by stage mismatch") +
        theme_minimal(base_size = 10) + theme(legend.position = "top"))
if (nrow(fam_cond)) {
  print(ggplot(fam_cond, aes(cond_q, nir_cor, colour = family_map,
                             group = family_map)) +
          geom_hline(yintercept = 0, colour = "grey60") +
          geom_line() + geom_point(aes(size = n)) +
          labs(x = "regional Δ peak LAI quartile (2025 − 2018)",
               y = "mean NIR residual after NDVI-bin correction",
               colour = "lifeform",
               title = "Does the corrected offset track regional greenness condition?") +
          theme_minimal(base_size = 10) +
          theme(axis.text.x = element_text(angle = 30, hjust = 1)))
}
print(ggplot(d |> dplyr::filter(use, point_type == "vegetated"),
             aes(hls_midGUP_2018, hls_midGUP_2025, colour = elev)) +
        geom_abline(colour = "grey50") + geom_point(size = 0.6, alpha = 0.6) +
        scale_colour_viridis_c(name = "elev (m)") +
        labs(title = "HLS mid green-up, 2018 vs 2025 (vegetated points)",
             x = "midGUP 2018 (DOY)", y = "midGUP 2025 (DOY)") +
        theme_minimal(base_size = 10))
if (nrow(chg_tbl)) {
  print(ggplot(chg_tbl, aes(d_stage, delta, colour = melt_band)) +
          geom_hline(yintercept = 0, colour = "grey60") +
          geom_point(size = 0.6, alpha = 0.5) +
          geom_smooth(method = "gam", formula = y ~ s(x, k = 5), se = FALSE) +
          facet_wrap(~group, scales = "free_y") +
          labs(x = "mean Δ days-since-GUP (2025 − 2018), 300 m",
               y = "Δ class-group fraction (2025 − 2018)",
               title = "Do the change maps track the stage mismatch?") +
          theme_minimal(base_size = 10) + theme(legend.position = "top"))
}
grDevices::dev.off()
cat("\nWrote docs/figures/acq_diagnostics.pdf + map PNGs\n")
