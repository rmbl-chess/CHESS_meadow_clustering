# 26_year_effect_sample_design.R — v2 paired-point design for fitting and
# validating the condition/phenology-aware 2018->2025 correction.
#
# Design (see the year-effect harmonization memory / 24-25 findings):
#   fit           lifeform family x regional-condition bin x 2018-stage bin,
#                 restricted to cells whose local greenness change matches
#                 their region (|local - regional| <= 1 robust SD), so the
#                 fitted offset can't absorb local real change. Trees get
#                 family x condition only (stage is ill-defined there).
#   local_change  |local - regional| >= 2.5 robust SD, by family x sign:
#                 held out to check that the correction leaves real change alone.
#   audit_*       3 m class TRANSITIONS behind the known artifacts, 3x3-
#                 consistent: early/mid-melt sagebrush loss, late-melt willow
#                 loss, late-melt willow gain (includes the suspected 2025
#                 shadow patch). Validation only.
#   invariant     bare/rock by melt tercile — global radiometric offset only.
# All points: one flight line + sunlit in both years (30 m pre-screen here,
# exact 1 m 3x3 screen in stage 2), 9 m-pure lifeform (>= 7/9 for sagebrush
# and wet meadow), spectrally
# homogeneous in both years (PC1-3 local SD), >= 90 m apart (and from the v1
# points), 2 km CV blocks -> 5 folds.
#
# Two stages, same script:
#   stage 1 (no screening file yet): writes candidates (2x oversampled,
#     ranked within stratum) + a re-extract list for v1 points lacking spectra,
#     and prints the extractor command for the 1 m screen.
#   stage 2 (screening file present): keeps the first target_n candidates per
#     stratum that pass the 1 m screen -> final points + coverage figure.
#
# Inputs:
#   data/derived/aop_classified/CRBU_class_3m_v1.tif, CRBU_2018_class_3m_v1_gated.tif, class_lookup.csv
#   data/derived/aop_pc_maps_mosaic/CRBU_pc_mosaic_{2018,2025}.tif
#   data/derived/acq_covariates/CRBU_{2018,2025}_{acq,hls_stage}_30m.tif
#   data/raw/SDP/UG_landcover_1m_v4.tif (R3D018); R4D061 via rSDP
#   data/derived/year_effect_spectra.parquet (v1 locations — NOT
#   year_effect_points.csv, whose ids were reassigned after extraction)
# Outputs (data/derived/year_effect_v2/):
#   candidates.csv, reextract_v1_points.csv            (stage 1)
#   year_effect_v2_points.csv / .gpkg                    (stage 2)
#   cache_*.tif                                          (intermediates)
#   docs/figures/year_effect_v2_design.pdf               (stage 2)

suppressPackageStartupMessages({
  library(tidyverse)
  library(terra)
  library(nanoparquet)
  library(rSDP)
})
terra::terraOptions(progress = 0, memfrac = 0.6)
set.seed(20261129)

domain     <- "CRBU"
out_dir    <- "data/derived/year_effect_v2"
acq_dir    <- "data/derived/acq_covariates"
cls_dir    <- "data/derived/aop_classified"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

min_spacing  <- 90      # m between any two points (incl. v1)
audit_spacing <- 30     # audits sample clustered transition patches; validation
                        # only, so analyse them with spatial dependence in mind
oversample   <- 2       # candidates per final point
block_m      <- 2000    # CV block size
n_folds      <- 5
regional_r   <- 500     # m radius for the regional condition smooth
fit_dev_sd   <- 1.0     # |local - regional| <= this many robust SD -> fit
local_dev_sd <- 2.5     # >= this -> local_change
het_q_fit    <- 0.60    # spectral-heterogeneity quantile cap (within family)
het_q_val    <- 0.75    # looser cap for validation strata
targets <- c(fit_veg = 45, fit_tree = 40, local_change = 35,
             audit = 150, invariant = 100)

cand_path   <- file.path(out_dir, "candidates.csv")
screen_path <- file.path(out_dir, "candidates_acq_covariates.csv")

families <- c(sagebrush = 1, dry_meadow = 2, mesic_meadow = 3,
              wet_meadow = 4, riparian_shrub = 5, other_shrub = 6,
              conifer = 7, deciduous_tree = 8, bare = 9)
fam_name <- setNames(names(families), families)
veg_fams <- 1:6; tree_fams <- 7:8

cached <- function(name, expr, datatype = "FLT4S") {
  f <- file.path(out_dir, paste0("cache_", name, ".tif"))
  if (file.exists(f)) return(terra::rast(f))
  r <- force(expr)
  terra::writeRaster(r, f, overwrite = TRUE, datatype = datatype,
                     gdal = c("COMPRESS=ZSTD", "PREDICTOR=2", "TILED=YES"))
  terra::rast(f)
}

# ===========================================================================
# STAGE 2 — finalize from the 1 m screen
# ===========================================================================
if (file.exists(cand_path) && file.exists(screen_path)) {
  cat("Stage 2: finalizing from the 1 m GLT/shade screen\n")
  cand <- readr::read_csv(cand_path, show_col_types = FALSE)
  scr <- readr::read_csv(screen_path, show_col_types = FALSE) |>
    dplyr::select(point_id, year, sunlit_frac, line_frac) |>
    tidyr::pivot_wider(names_from = year, values_from = c(sunlit_frac, line_frac))
  cand <- cand |> dplyr::left_join(scr, by = "point_id") |>
    dplyr::mutate(pass_1m = dplyr::coalesce(sunlit_frac_2018 == 1 &
                                            sunlit_frac_2025 == 1 &
                                            line_frac_2018 == 1 &
                                            line_frac_2025 == 1, FALSE))
  final <- cand |> dplyr::filter(pass_1m) |>
    dplyr::group_by(stratum) |> dplyr::arrange(rank, .by_group = TRUE) |>
    dplyr::filter(dplyr::row_number() <= target_n) |> dplyr::ungroup()
  cov <- cand |> dplyr::group_by(purpose, stratum, target_n) |>
    dplyr::summarise(candidates = dplyr::n(), passed = sum(pass_1m),
                     .groups = "drop") |>
    dplyr::left_join(final |> dplyr::count(stratum, name = "selected"),
                     by = "stratum") |>
    dplyr::mutate(selected = dplyr::coalesce(selected, 0L))
  cat("\nPass rate of the 1 m screen:", round(mean(cand$pass_1m), 3), "\n")
  cat("\nSelected by purpose:\n")
  print(as.data.frame(cov |> dplyr::group_by(purpose) |>
          dplyr::summarise(strata = dplyr::n(),
                           short_strata = sum(selected < target_n),
                           target = sum(target_n),
                           selected = sum(selected))))
  cat("\nSelected fit points by family:\n")
  print(table(final$family[final$purpose == "fit"]))
  readr::write_csv(cov, file.path(out_dir, "stratum_coverage.csv"))
  out <- final |> dplyr::select(-dplyr::starts_with(c("sunlit_frac_", "line_frac_")),
                                -pass_1m)
  readr::write_csv(out, file.path(out_dir, "year_effect_v2_points.csv"))
  sf::st_write(sf::st_as_sf(out, coords = c("x_utm", "y_utm"), crs = 32613,
                            remove = FALSE),
               file.path(out_dir, "year_effect_v2_points.gpkg"),
               delete_dsn = TRUE, quiet = TRUE)
  cat(sprintf("\nWrote %s (%d points)\n",
              file.path(out_dir, "year_effect_v2_points.csv"), nrow(out)))

  dir.create("docs/figures", showWarnings = FALSE)
  grDevices::cairo_pdf("docs/figures/year_effect_v2_design.pdf", width = 11,
                       height = 8, onefile = TRUE)
  print(ggplot(out, aes(x_utm, y_utm, colour = purpose)) +
          geom_point(size = 0.5) + coord_equal() +
          labs(title = "Year-effect v2 paired points", x = NULL, y = NULL) +
          theme_minimal(base_size = 10))
  print(ggplot(out |> dplyr::filter(purpose == "fit"),
               aes(regional_dq, rel_lai_2018, colour = family)) +
          geom_point(size = 0.6, alpha = 0.6) + facet_wrap(~family) +
          labs(x = "regional Δ peak LAI (2025 − 2018, 1 km)",
               y = "2018 relative LAI at acquisition",
               title = "Fit points cover the condition × stage space") +
          theme_minimal(base_size = 10) + theme(legend.position = "none"))
  print(ggplot(cov |> dplyr::filter(purpose == "fit"),
               aes(stratum, selected / target_n)) +
          geom_col() + coord_flip() +
          labs(y = "selected / target", x = NULL, title = "Fit-stratum fill") +
          theme_minimal(base_size = 7))
  grDevices::dev.off()
  cat("Wrote docs/figures/year_effect_v2_design.pdf\n")
  quit(save = "no")
}

# ===========================================================================
# STAGE 1 — candidates
# ===========================================================================
cat("Stage 1: building candidate pool\n")
c25 <- terra::rast(file.path(cls_dir, "CRBU_class_3m_v1.tif"))
ref <- c25

# --- 3 m lifeform family + 9 m purity --------------------------------------
lookup <- readr::read_csv(file.path(cls_dir, "class_lookup.csv"),
                          show_col_types = FALSE)
sage_grp   <- c("Artemisia tridentata", "MD01", "MD13", "MD18", "MD03", "MD05")
willow_grp <- c("Salix other", "Salix wolfii")
lookup <- lookup |> dplyr::mutate(family = dplyr::case_when(
  final_label %in% c(sage_grp, "Purshia tridentata") ~ "sagebrush",
  final_label %in% c(willow_grp, "Alnus incana", "Betula glandulosa",
                     "Cornus sericea", "Lonicera involucrata",
                     "Dasiphora fruticosa")          ~ "riparian_shrub",
  grepl("^[MSA]W\\d", final_label)                   ~ "wet_meadow",
  grepl("^[MSA]D\\d", final_label)                   ~ "dry_meadow",
  grepl("^[MSA]M\\d", final_label)                   ~ "mesic_meadow",
  TRUE                                               ~ "other_shrub"))
cat("\nClass -> family:\n"); print(table(lookup$family))

fam <- cached("family_3m", {
  rcl <- cbind(lookup$class_code, families[lookup$family])
  f_cls <- terra::classify(c25, rcl, others = NA)
  lc1 <- terra::rast("data/raw/SDP/UG_landcover_1m_v4.tif")
  lc3 <- terra::resample(terra::crop(lc1, terra::ext(ref) + 3), ref,
                         method = "near")
  f_lc <- terra::classify(lc3, cbind(c(1, 2, 6), c(7, 8, 9)), others = NA)
  f <- terra::cover(f_cls, f_lc)
  # Any open water / snow / built / paved in the cell -> excluded.
  terra::mask(f, lc3 %in% c(4, 5, 7, 8), maskvalues = 1)
}, datatype = "INT1U")

# 9/9 same family, except sagebrush + wet meadow: >= 7/9 with the centre in
# the family. Both are fine-grained mosaics at 3 m (sage/dry-meadow,
# wet/mesic) and cover only ~1.2 km2 each at 9/9, which starved their strata.
relaxed_fams <- c(families[["sagebrush"]], families[["wet_meadow"]])
relaxed_min  <- 7
pure <- cached("pure_3m_relaxed", {
  p9 <- terra::focal(fam, 3, "min") == terra::focal(fam, 3, "max")
  p9 <- terra::ifel(is.na(p9), 0, p9)
  for (f in relaxed_fams) {
    n_f <- terra::focal(fam == f, 3, "sum", na.rm = TRUE)
    p9 <- terra::ifel(fam == f & n_f >= relaxed_min, 1, p9)
  }
  terra::mask(p9, fam)
}, datatype = "INT1U")

# --- spectral heterogeneity (PC1-3 local SD, both years) -------------------
het <- cached("het_3m", {
  one_year <- function(yr) {
    pc <- terra::rast(sprintf("data/derived/aop_pc_maps_mosaic/CRBU_pc_mosaic_%d.tif", yr))[[1:3]]
    if (!terra::compareGeom(pc, ref, stopOnError = FALSE))
      pc <- terra::resample(pc, ref, method = "near")
    v <- Reduce(`+`, lapply(1:3, function(k) terra::focal(pc[[k]], 3, "sd")^2))
    h <- sqrt(v)
    med <- stats::median(terra::spatSample(h, 1e6, "regular", na.rm = TRUE)[[1]])
    h / med                                              # unitless, per year
  }
  max(one_year(2018), one_year(2025))
})

# --- 3 m transition masks for the audits ------------------------------------
c18 <- terra::rast(file.path(cls_dir, "CRBU_2018_class_3m_v1_gated.tif"))
if (!terra::compareGeom(c18, ref, stopOnError = FALSE))
  c18 <- terra::resample(c18, ref, method = "near")
codes <- function(lbls) lookup$class_code[lookup$final_label %in% lbls]
trans <- cached("transitions_3m", {
  s18 <- terra::focal(c18 %in% codes(sage_grp), 3, "sum")
  s25 <- terra::focal(c25 %in% codes(sage_grp), 3, "sum")
  w18 <- terra::focal(c18 %in% codes(willow_grp), 3, "sum")
  w25 <- terra::focal(c25 %in% codes(willow_grp), 3, "sum")
  # Both maps must be classified across the whole 3x3: `%in%` returns FALSE
  # on NA, which would turn 2018 no-data / landcover-masked cells into
  # spurious "absent in 2018" transitions.
  ok <- terra::focal(!is.na(c18), 3, "sum") == 9 &
        terra::focal(!is.na(c25), 3, "sum") == 9
  # 1 sage loss, 2 willow loss, 3 willow gain (3x3-consistent)
  t <- terra::ifel(s18 == 9 & s25 == 0, 1,
       terra::ifel(w18 == 9 & w25 == 0, 2,
       terra::ifel(w18 == 0 & w25 == 9, 3, NA)))
  terra::mask(t, ok, maskvalues = c(0, NA))
}, datatype = "INT1U")

# --- 30 m eligibility + strata ---------------------------------------------
a18 <- terra::rast(file.path(acq_dir, sprintf("%s_2018_acq_30m.tif", domain)))
a25 <- terra::rast(file.path(acq_dir, sprintf("%s_2025_acq_30m.tif", domain)))
s18 <- terra::rast(file.path(acq_dir, sprintf("%s_2018_hls_stage_30m.tif", domain)))
s25 <- terra::rast(file.path(acq_dir, sprintf("%s_2025_hls_stage_30m.tif", domain)))
single <- function(a) {
  li <- a[["line_idx"]]
  a[["line_frac"]] == 1 &
    terra::focal(li, 3, "min") == terra::focal(li, 3, "max")
}
elig30 <- single(a18) & single(a25) &
  a18[["sunlit_frac"]] >= 0.95 & a25[["sunlit_frac"]] >= 0.95 &
  s25[["domain"]] == 1
qc30 <- s18[["gup_fillmethod"]] == 0 & s25[["gup_fillmethod"]] == 0 &
  s18[["peak_fillmethod"]] == 0 & s25[["peak_fillmethod"]] == 0 &
  s18[["phenoSNR"]] >= 2 & s25[["phenoSNR"]] >= 2
dq <- s25[["lai_q95"]] - s18[["lai_q95"]]
veg30 <- max(s18[["lai_q95"]], s25[["lai_q95"]]) > 0.3
w <- terra::focalMat(dq, regional_r, "circle")
w[w > 0] <- 1; w[w == 0] <- NA   # terra: NA (not 0) excludes a cell
regional <- terra::focal(terra::mask(dq, veg30, maskvalues = c(0, NA)), w,
                         "mean", na.rm = TRUE)
dev <- dq - regional
stack30 <- c(elig30, qc30, dq, regional, dev, s18[["rel_lai"]],
             s25[["rel_lai"]], a18[["acq_doy"]], a25[["acq_doy"]])
names(stack30) <- c("elig30", "qc30", "dq", "regional_dq", "dev",
                    "rel_lai_2018", "rel_lai_2025", "acq_doy_2018",
                    "acq_doy_2025")

# --- sample the 3 m pool, attach attributes ---------------------------------
pool_mask <- terra::mask(fam, pure, maskvalues = c(0, NA))
draw <- function(r, size, label) {
  s <- terra::spatSample(r, size = size, method = "random", na.rm = TRUE,
                         xy = TRUE, values = TRUE)
  cat(sprintf("  drew %d %s cells\n", nrow(s), label))
  s
}
# Stratified by family so rare lifeforms (sagebrush!) aren't thinned by
# area before any screening.
# (terra's method = "stratified" segfaults on this raster; sample cell ids.)
pool_mask <- terra::writeRaster(pool_mask, file.path(tempdir(), "pool_mask.tif"),
                                overwrite = TRUE, datatype = "INT1U")
pool <- purrr::map_dfr(families, function(f) {
  cc <- terra::cells(pool_mask, f)[[1]]
  cc <- if (length(cc) > 100000) sample(cc, 100000) else cc
  xy <- terra::xyFromCell(pool_mask, cc)
  tibble::tibble(x_utm = xy[, 1], y_utm = xy[, 2], fam = f)
})
invisible(gc())
cat("Pool draw by family:\n"); print(table(fam_name[as.character(pool$fam)]))
# Transition cells are sparse: take all of them.
aud <- terra::as.data.frame(trans, xy = TRUE, na.rm = TRUE) |>
  dplyr::rename(x_utm = x, y_utm = y, trans = 3)
cat("Transition cells (1 sage loss, 2 willow loss, 3 willow gain):\n")
print(table(aud$trans))

attach <- function(df) {
  xy <- as.matrix(df[, c("x_utm", "y_utm")])
  df <- dplyr::bind_cols(df, terra::extract(stack30, xy))
  df$het <- terra::extract(het, xy)[, 1]
  if (!"fam" %in% names(df)) df$fam <- terra::extract(fam, xy)[, 1]
  df
}
pool <- attach(pool); aud <- attach(aud)
r4 <- terra::crop(rSDP::sdp_get_raster("R4D061"),
                  terra::project(terra::ext(ref) + 1000, terra::crs(ref), terra::crs(rSDP::sdp_get_raster("R4D061"))))
r4 <- r4 * 1   # pull the CRBU window into memory
snow_at <- function(df) terra::extract(
  r4, terra::project(terra::vect(df[, c("x_utm", "y_utm")],
                                 geom = c("x_utm", "y_utm"), crs = "EPSG:32613"),
                     terra::crs(r4)), ID = FALSE)[[1]]
pool$snow_clim <- snow_at(pool); aud$snow_clim <- snow_at(aud)

cascade <- pool |>
  dplyr::mutate(family = fam_name[as.character(fam)]) |>
  dplyr::group_by(family) |>
  dplyr::summarise(drawn = dplyr::n(),
                   elig_line_sun = sum(elig30 == 1, na.rm = TRUE),
                   plus_het = sum(elig30 == 1 & is.finite(het), na.rm = TRUE),
                   plus_qc = sum(elig30 == 1 & is.finite(het) & qc30 == 1, na.rm = TRUE),
                   plus_stage = sum(elig30 == 1 & is.finite(het) & qc30 == 1 &
                                    is.finite(rel_lai_2018), na.rm = TRUE),
                   plus_dev_fit = sum(elig30 == 1 & is.finite(het) & qc30 == 1 &
                                      is.finite(rel_lai_2018) & abs(dev) <= 0.3, na.rm = TRUE))
cat("\nFilter cascade by family (dev cut shown at 0.3 ~ 1 robust SD):\n")
print(as.data.frame(cascade))
pool <- pool |> dplyr::filter(elig30 == 1, is.finite(het))
aud_loose30 <- terra::extract(
  a18[["line_frac"]] == 1 & a25[["line_frac"]] == 1 &
    a18[["sunlit_frac"]] >= 0.8 & a25[["sunlit_frac"]] >= 0.8,
  as.matrix(aud[, c("x_utm", "y_utm")]))[, 1]
aud  <- aud[dplyr::coalesce(aud_loose30 == 1, FALSE) & is.finite(aud$het), ]

dev_sd <- stats::mad(pool$dev[pool$fam %in% veg_fams & pool$qc30 == 1],
                     na.rm = TRUE)
cond_breaks <- stats::quantile(
  pool$regional_dq[pool$fam %in% c(veg_fams, tree_fams)], 0:4 / 4, na.rm = TRUE)
cat(sprintf("\nRobust SD of local - regional Δ peak LAI: %.3f\n", dev_sd))
cat("Regional-condition bin edges:", round(cond_breaks, 2), "\n")

het_cap <- pool |> dplyr::group_by(fam) |>
  dplyr::summarise(cap_fit = stats::quantile(het, het_q_fit),
                   cap_val = stats::quantile(het, het_q_val))

pool <- pool |> dplyr::left_join(het_cap, by = "fam") |>
  dplyr::mutate(
    family = fam_name[as.character(fam)],
    cond_bin = cut(regional_dq, cond_breaks, labels = paste0("C", 1:4),
                   include.lowest = TRUE),
    stage_bin = cut(rel_lai_2018, c(-Inf, 0.7, 0.9, Inf),
                    labels = c("S1_lt0.7", "S2_0.7-0.9", "S3_gt0.9")),
    melt_tercile = cut(snow_clim, stats::quantile(snow_clim, 0:3 / 3, na.rm = TRUE),
                       labels = c("early", "mid", "late"), include.lowest = TRUE))

# --- strata ------------------------------------------------------------------
strata <- dplyr::bind_rows(
  # fit — vegetated families: family x condition x stage
  pool |> dplyr::filter(fam %in% veg_fams, qc30 == 1, abs(dev) <= fit_dev_sd * dev_sd,
                        het <= cap_fit, !is.na(cond_bin), !is.na(stage_bin)) |>
    dplyr::mutate(purpose = "fit", target_n = targets[["fit_veg"]],
                  stratum = paste("fit", family, cond_bin, stage_bin, sep = "|")),
  # fit — trees: family x condition (no HLS QC: low amplitude by nature)
  pool |> dplyr::filter(fam %in% tree_fams, abs(dev) <= fit_dev_sd * dev_sd,
                        het <= cap_fit, !is.na(cond_bin)) |>
    dplyr::mutate(purpose = "fit", target_n = targets[["fit_tree"]],
                  stratum = paste("fit", family, cond_bin, sep = "|")),
  # local change — vegetated families x sign
  pool |> dplyr::filter(fam %in% veg_fams, qc30 == 1,
                        abs(dev) >= local_dev_sd * dev_sd, het <= cap_val) |>
    dplyr::mutate(purpose = "local_change", target_n = targets[["local_change"]],
                  stratum = paste("local_change", family,
                                  ifelse(dev > 0, "greener", "browner"), sep = "|")),
  # invariant bare by melt tercile
  pool |> dplyr::filter(fam == 9, het <= cap_fit, !is.na(melt_tercile)) |>
    dplyr::mutate(purpose = "invariant", target_n = targets[["invariant"]],
                  stratum = paste("invariant", melt_tercile, sep = "|"))
)
aud <- aud |>
  dplyr::left_join(het_cap, by = "fam") |>
  dplyr::mutate(family = fam_name[as.character(fam)]) |>
  dplyr::filter(dplyr::coalesce(het <= cap_val, TRUE)) |>
  dplyr::filter((trans == 1 & snow_clim < 145) | (trans %in% 2:3 & snow_clim > 145)) |>
  dplyr::mutate(purpose = c("audit_sage_loss", "audit_willow_loss",
                            "audit_willow_gain")[trans],
                target_n = targets[["audit"]], stratum = purpose)
strata <- dplyr::bind_rows(strata, aud)

# --- spaced, ranked selection -------------------------------------------------
# v1 locations = where the v1 SPECTRA were taken. year_effect_points.csv was
# regenerated (2026-06-09) after the 2026-05-27 extraction and reuses
# point_ids at NEW locations, so it must not be joined to the parquet by id.
v1 <- nanoparquet::read_parquet(
  "data/derived/year_effect_spectra.parquet",
  col_select = c("point_id", "x_utm", "y_utm", "point_type", "doy_band",
                 "snow_free_doy")) |>
  dplyr::distinct(point_id, .keep_all = TRUE)
occ <- new.env(hash = TRUE)
key <- function(gx, gy) paste(gx, gy)
occupy <- function(x, y) {
  k <- key(floor(x / min_spacing), floor(y / min_spacing))
  occ[[k]] <- rbind(occ[[k]], c(x, y))
}
free <- function(x, y, r = min_spacing) {
  gx <- floor(x / min_spacing); gy <- floor(y / min_spacing)
  for (dx in -1:1) for (dy in -1:1) {
    m <- occ[[key(gx + dx, gy + dy)]]
    if (!is.null(m) && any((m[, 1] - x)^2 + (m[, 2] - y)^2 < r^2))
      return(FALSE)
  }
  TRUE
}
for (i in seq_len(nrow(v1))) occupy(v1$x_utm[i], v1$y_utm[i])

# Scarcest strata pick first so common strata can't crowd them out.
avail <- strata |> dplyr::count(stratum, name = "n_avail")
order_strata <- avail |> dplyr::arrange(n_avail) |> dplyr::pull(stratum)
picked <- vector("list", length(order_strata))
for (j in seq_along(order_strata)) {
  s <- strata[strata$stratum == order_strata[j], ]
  s <- s[sample.int(nrow(s)), ]
  want <- s$target_n[1] * oversample
  r_sp <- if (startsWith(s$purpose[1], "audit")) audit_spacing else min_spacing
  keep <- logical(nrow(s)); n <- 0L
  for (i in seq_len(nrow(s))) {
    if (n >= want) break
    if (free(s$x_utm[i], s$y_utm[i], r_sp)) {
      occupy(s$x_utm[i], s$y_utm[i]); keep[i] <- TRUE; n <- n + 1L
    }
  }
  picked[[j]] <- s[keep, ] |> dplyr::mutate(rank = dplyr::row_number())
}
cand <- dplyr::bind_rows(picked)

# --- CV folds, ids, extractor-compatible columns ------------------------------
cand <- cand |> dplyr::mutate(
  block = paste(floor(x_utm / block_m), floor(y_utm / block_m), sep = "_"))
blocks <- sort(unique(c(cand$block,
                        paste(floor(v1$x_utm / block_m), floor(v1$y_utm / block_m), sep = "_"))))
fold_of <- setNames(sample(rep_len(seq_len(n_folds), length(blocks))), blocks)
cand <- cand |>
  dplyr::arrange(purpose, stratum, rank) |>
  dplyr::mutate(
    point_id = 100000L + dplyr::row_number(),
    fold = unname(fold_of[block]),
    domain = domain,
    point_type = ifelse(fam == 9, "non_vegetated", "vegetated"),
    cover_class = family,
    doy_band = as.character(cut(snow_clim, c(-Inf, 130, 155, Inf),
                                labels = c("early", "mid", "late"))),
    snow_free_doy = snow_clim) |>
  dplyr::select(point_id, domain, point_type, cover_class, doy_band,
                snow_free_doy, x_utm, y_utm, purpose, stratum, family,
                cond_bin, stage_bin, rank, target_n, fold, block,
                dq, regional_dq, dev, rel_lai_2018, rel_lai_2025,
                acq_doy_2018, acq_doy_2025, het)
readr::write_csv(cand, cand_path)

cov <- cand |> dplyr::group_by(purpose, stratum, target_n) |>
  dplyr::summarise(candidates = dplyr::n(), .groups = "drop") |>
  dplyr::left_join(avail, by = "stratum")
cat(sprintf("\nWrote %s (%d candidates)\n", cand_path, nrow(cand)))
print(as.data.frame(cov |> dplyr::group_by(purpose) |>
        dplyr::summarise(strata = dplyr::n(),
                         strata_below_target = sum(candidates < target_n),
                         target = sum(target_n),
                         candidates = sum(candidates))))
cat("\nThin strata (< target candidates):\n")
print(as.data.frame(cov |> dplyr::filter(candidates < target_n) |>
                      dplyr::arrange(candidates)), row.names = FALSE)

# --- v1 points to re-extract ---------------------------------------------------
# All of them, both years: the 2018 CRBU mosaic was rebuilt (2026-11-23) with
# corrected georegistration for a subset of flight lines, so v1 2018 spectra
# on those lines are stale.
re <- v1 |> dplyr::mutate(domain = domain, cover_class = point_type,
                          purpose = "v1_reextract")
readr::write_csv(re, file.path(out_dir, "reextract_v1_points.csv"))
cat(sprintf("\nv1 points to re-extract (all with spectra): %d -> %s\n",
            nrow(re), file.path(out_dir, "reextract_v1_points.csv")))

cat("\nNext (1 m screen; HLS stage rasters are reused):\n",
    "  python code/python/extract_acquisition_covariates.py --force-glt \\\n",
    sprintf("    --points %s --points-out %s\n", cand_path, screen_path),
    "then re-run this script for stage 2.\n")
