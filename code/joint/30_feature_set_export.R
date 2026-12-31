# 30_feature_set_export.R — export raw spectra for the I1 feature-set benchmark
# (docs/integration_roadmap.md). Python (code/python/experiments/class_features.py)
# computes unmixing / SMR features from these; 31_feature_set_benchmark.R scores them.
#
# Same training rows as 29_representation_benchmark.R (joint training set with CHM
# + DOY and spectra). Training spectra are as deployed (2018 rows already carry the
# NDVI-stratified correction from meadow/04 and shrub/03); paired-point 2018
# spectra are raw (Python divides by the uniform gain).
#
# Outputs (data/derived/experiments/I1/): train_spectra.csv, paired_spectra.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
})
out <- "data/derived/experiments/I1"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

vs  <- readRDS("data/derived/veg_spectra.rds")
shr <- readRDS("data/derived/shrub_veg_spectra.rds")
jt  <- readRDS("data/derived/joint_training_set.rds")$training |>
  filter(!is.na(canopy_height_m), !is.na(snow_free_doy))
P   <- readRDS("data/derived/year_effect_v2/year_effect_paired.rds")
bcols <- sprintf("rfl_band_%d", P$wls$band_number)

mead <- vs$joined |> select(site_number, Year, all_of(bcols)) |>
  distinct(site_number, Year, .keep_all = TRUE)
shrb <- shr$joined |> select(site_number, Year, all_of(bcols)) |>
  distinct(site_number, Year, .keep_all = TRUE)
tr <- bind_rows(
  jt |> filter(class_type == "meadow") |> inner_join(mead, by = c("site_number", "Year")),
  jt |> filter(class_type == "shrub")  |> inner_join(shrb, by = c("site_number", "Year")))

# domain: 2018 and 2023 campaigns are all CRBU; 2025 / 2026 from the crown layers
dom <- map_dfr(c(2025L, 2026L), function(y) {
  st_read(sprintf("data/derived/crowns_%d.gpkg", y), quiet = TRUE) |>
    st_drop_geometry() |> distinct(site_number, domain) |> mutate(Year = y)
}) |> mutate(site_number = as.numeric(site_number))
tr <- tr |> mutate(site_number = as.numeric(site_number)) |>
  left_join(dom |> distinct(site_number, Year, .keep_all = TRUE), by = c("site_number", "Year")) |>
  mutate(domain = if_else(Year %in% c(2018L, 2023L), "CRBU", domain))
cat(sprintf("Training rows with spectra: %d (%d classes); domain missing: %d\n",
            nrow(tr), n_distinct(tr$final_label), sum(is.na(tr$domain))))
print(table(tr$domain, tr$Year, useNA = "ifany"))

# site location (EPSG:32613): mean crown centroid per site-year (for spatial buffers in I2)
xy <- map_dfr(c(2018L, 2023L, 2025L, 2026L), function(y) {
  g <- st_read(sprintf("data/derived/crowns_%d.gpkg", y), quiet = TRUE) |> st_transform(32613)
  cc <- st_coordinates(st_centroid(st_geometry(g)))
  tibble(site_number = as.numeric(g$site_number), Year = y, x = cc[, 1], y = cc[, 2])
}) |> group_by(site_number, Year) |> summarise(x = mean(x), y = mean(y), .groups = "drop")
tr <- tr |> left_join(xy, by = c("site_number", "Year"))
cat(sprintf("Sites without a location: %d\n", sum(is.na(tr$x))))

meta <- c("site_number", "Year", "final_label", "class_type", "domain", "snow_free_doy", "canopy_height_m",
          "x", "y")
write_csv(tr |> select(all_of(meta), all_of(bcols)), file.path(out, "train_spectra.csv"))

# Reflectance-scale site means for the unmixing features. veg_spectra / shrub_veg_spectra
# hold means of per-pixel L2-normalized spectra (meadow/04, shrub/03), which unmixing cannot
# use. Same pixels (sunlit; 2025 / 2026 shrub sites: Shrub crowns only), plain mean, and NO
# year correction (2018 / gain is applied in Python).
raw_mean <- function(df, year) {
  if ("shade" %in% names(df)) df <- filter(df, shade == 1 | is.na(shade))
  df |> group_by(site_number) |> summarise(across(all_of(bcols), \(v) mean(v, na.rm = TRUE)), .groups = "drop") |>
    mutate(Year = year, site_number = as.numeric(site_number))
}
rd <- function(y) { p <- sprintf("data/derived/spectra_%d.rds", y); if (file.exists(p)) readRDS(p)$spectra else NULL }
px <- map(setNames(c(2018L, 2023L, 2025L, 2026L), c(2018L, 2023L, 2025L, 2026L)), rd)
shrub_px <- function(df) if ("site_type" %in% names(df)) filter(df, site_type == "Shrub") else df
raw_m <- imap_dfr(px, \(df, y) if (is.null(df)) NULL else raw_mean(df, as.integer(y)))
raw_s <- imap_dfr(px, \(df, y) if (is.null(df)) NULL else raw_mean(shrub_px(df), as.integer(y)))
key <- c("site_number", "Year")
trr <- bind_rows(
  tr |> filter(class_type == "meadow") |> select(all_of(meta)) |> inner_join(raw_m, by = key),
  tr |> filter(class_type == "shrub")  |> select(all_of(meta)) |> inner_join(raw_s, by = key))
trr <- trr[match(paste(tr$site_number, tr$Year, tr$class_type), paste(trr$site_number, trr$Year, trr$class_type)), ]
stopifnot(nrow(trr) == nrow(tr), !anyNA(trr$site_number))
cat(sprintf("Reflectance site means: %d rows; median band-60 reflectance %.3f\n",
            nrow(trr), median(trr$rfl_band_60, na.rm = TRUE)))
write_csv(trr, file.path(out, "train_spectra_raw.csv"))

d <- P$d
pm <- tibble(pid = seq_len(nrow(d)), point_id = d$point_id, use = d$use, family_map = d$family_map, x_utm = d$x_utm,
             y_utm = d$y_utm, ndvi25 = d$ndvi25, cosi_2025 = d$cosi_2025, purpose = d$purpose)
m18 <- P$m18; colnames(m18) <- paste0("s18_", seq_len(ncol(m18)))
m25 <- P$m25; colnames(m25) <- paste0("s25_", seq_len(ncol(m25)))
write_csv(bind_cols(pm, as_tibble(m18), as_tibble(m25)), file.path(out, "paired_spectra.csv"))
cat(sprintf("Wrote %s/{train,paired}_spectra.csv (%d paired points)\n", out, nrow(d)))
