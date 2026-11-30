# 27_vegetated_offset_model.R — label-free, phenology-aware 2018->2025 offset.
#
# Step 3 of the phenology-aware harmonization (steps 1-2: 24, 25). Models the
# paired L2-normalized difference Δ(λ) = s2025 − s2018 as a smooth function of
# covariates that do NOT come from the classifier and treat both years
# symmetrically (user decision 2026-11-30: no lifeform labels as inputs —
# conditioning the correction on a mapped class bends it exactly where change
# happened and feeds classifier errors into the change map):
#   amount     mean NDVI over both years (also fixes 04's 2018-only binning)
#   stage      HLS days-since-midGUP and relative LAI on each year's flight day
#   cond       regional Δ peak LAI (500 m focal mean, 24)
#   illum      local solar incidence cos(i), each year
#   structure  mean 2018/2025 HLS peak LAI (30 m) + lidar CHM (3 m max)
# The 2025-map lifeform is used ONLY as a diagnostic of residual bias.
#
# Fit: PCA of Δ on the training fold (K PCs), one GAM per PC score,
# reconstruct. Scored by the same 2 km spatial-block 5-fold CV as 25.
# Pass criteria (step-3 plan):
#   1. lower held-out vegetated RMS than the NDVI-bin correction
#   2. keep the real local signal: at local_change points the slope of
#      corrected ΔNDVI on local−regional Δ peak LAI stays >= 90% of raw
#   3. fewer 2018↔2025 class flips at stable calibration points (RF refit as
#      in 09, applied to both years' point spectra), reported for audits too
#
# Inputs:
#   data/derived/year_effect_v2/year_effect_paired.rds   (24)
#   data/derived/aop_chm_3m/CRBU_chm_max_3m.tif
#   data/derived/joint_training_set.rds, aop_classifier_pca.csv,
#   data/derived/aop_classified/class_lookup.csv
# Outputs (data/derived/year_effect_v2/):
#   veg_offset_cv.csv, veg_offset_by_family.csv, veg_offset_retention.csv,
#   veg_offset_flips.csv, veg_offset_model.rds (selected model, full fit)
#   docs/figures/veg_offset_model.pdf

suppressPackageStartupMessages({
  library(tidyverse)
  library(terra)
  library(mgcv)
  library(ranger)
})
set.seed(42)

v2_dir <- "data/derived/year_effect_v2"
K_pc   <- 12      # PCs of Δ modelled (>99% of Δ variance; residual kept as error)
retain_bar <- 0.90
tau_gate   <- 0.14  # 22_temporal_gating margin

P <- readRDS(file.path(v2_dir, "year_effect_paired.rds"))
d <- P$d; wls <- P$wls; gb <- P$good_band
wl <- wls$wavelength_nm
bi <- function(nm) which.min(abs(wl - nm))
ndvi_of <- function(M) (M[, bi(860)] - M[, bi(660)]) / (M[, bi(860)] + M[, bi(660)])

# --- 1. Label-free covariates ----------------------------------------------
xy <- terra::vect(d[, c("x_utm", "y_utm")], geom = c("x_utm", "y_utm"),
                  crs = "EPSG:32613")
chm <- terra::rast("data/derived/aop_chm_3m/CRBU_chm_max_3m.tif")
d$chm <- terra::extract(chm, terra::project(xy, terra::crs(chm)), ID = FALSE)[[1]]
d <- d |> dplyr::mutate(
  log_chm  = log1p(pmax(dplyr::coalesce(chm, 0), 0)),
  lai_mean = (hls_lai_q95_2018 + hls_lai_q95_2025) / 2,
  # No seasonal LAI range (bare / snow) -> relative LAI undefined; treat as
  # "no phenology left to happen".
  rel18 = dplyr::coalesce(pmin(hls_rel_lai_30m_2018, 1.2), 1),
  rel25 = dplyr::coalesce(pmin(hls_rel_lai_30m_2025, 1.2), 1),
  gup18 = pmin(pmax(hls_days_since_gup_2018, -40), 70),
  gup25 = pmin(pmax(hls_days_since_gup_2025, -40), 70),
  melt_band = cut(snow_clim, c(-Inf, 120, 145, Inf),
                  labels = c("early (<120)", "mid (120-145)", "late (>145)")))
covs <- c("ndvi_avg", "gup18", "gup25", "rel18", "rel25", "regional_dq",
          "cosi_2018", "cosi_2025", "lai_mean", "log_chm")
ok_cov <- stats::complete.cases(d[, covs])

calib <- d$use & ok_cov                      # fit set: veg + bare, stable purposes
veg   <- calib & d$point_type == "vegetated"
bare  <- calib & d$point_type == "non_vegetated"
lc    <- d$qual & ok_cov & d$purpose == "local_change"
aud   <- d$qual & ok_cov & grepl("^audit_", d$purpose)
cat(sprintf("Calibration: %d (veg %d, bare %d); local_change %d; audits %d\n",
            sum(calib), sum(veg), sum(bare), sum(lc), sum(aud)))

Y <- (P$m25 - P$m18)            # all bands; scored on good bands
nb <- ncol(Y)

# Same 2 km blocks / folds as 25 (same seed, same draw order).
blk <- interaction(floor(d$x_utm / 2000), floor(d$y_utm / 2000), drop = TRUE)
fold_of_block <- sample(rep_len(1:5, nlevels(blk)))
d$cv_fold <- fold_of_block[as.integer(blk)]

# --- 2. Models ---------------------------------------------------------------
s5 <- function(v) sprintf("s(%s, k = 5)", v)
rhs <- list(
  M1_amount    = s5("ndvi_avg"),
  M2_stage     = c(s5("ndvi_avg"), s5(c("gup18", "gup25", "rel18", "rel25"))),
  M3_cond      = c(s5("ndvi_avg"), s5(c("gup18", "gup25", "rel18", "rel25")),
                   s5("regional_dq")),
  M4_illum     = c(s5("ndvi_avg"), s5(c("gup18", "gup25", "rel18", "rel25")),
                   s5("regional_dq"), s5(c("cosi_2018", "cosi_2025"))),
  M5_structure = c(s5("ndvi_avg"), s5(c("gup18", "gup25", "rel18", "rel25")),
                   s5("regional_dq"), s5(c("cosi_2018", "cosi_2025")),
                   s5(c("lai_mean", "log_chm"))),
  # Condition and stage effects scale with how much canopy there is
  # (sagebrush's raw NIR offset flips sign across condition quartiles).
  M6_interact  = c(s5("ndvi_avg"), s5(c("gup18", "gup25", "rel18", "rel25")),
                   s5("regional_dq"), s5(c("cosi_2018", "cosi_2025")),
                   s5(c("lai_mean", "log_chm")),
                   "ti(ndvi_avg, regional_dq, k = 4)",
                   "ti(ndvi_avg, rel18, k = 4)", "ti(ndvi_avg, rel25, k = 4)")
)
forms <- purrr::map(rhs, ~ stats::as.formula(paste("y ~", paste(.x, collapse = " + "))))

# Fit: PCA of Δ (good bands) on training rows, GAM per score.
fit_offset <- function(form, rows) {
  Yt <- Y[rows, gb]
  mu <- colMeans(Yt)
  pc <- prcomp(Yt, center = mu, scale. = FALSE, rank. = K_pc)
  dat <- d[rows, covs]
  gams <- lapply(seq_len(K_pc), function(j) {
    dat$y <- pc$x[, j]
    mgcv::gam(form, data = dat, method = "REML")
  })
  list(mu = mu, rot = pc$rotation, gams = gams, form = form)
}
predict_offset <- function(fit, rows) {
  nd <- d[rows, covs]
  S <- vapply(fit$gams, function(g) as.numeric(predict(g, newdata = nd)),
              numeric(length(rows)))
  if (!is.matrix(S)) S <- matrix(S, nrow = length(rows))
  out <- matrix(0, length(rows), nb)           # bad bands: no correction
  out[, gb] <- sweep(S %*% t(fit$rot), 2, fit$mu, "+")
  out
}
# NDVI-bin baselines: production table (2018 NDVI) and a fair refit by mean
# NDVI on the training rows.
bins_cut <- function(x) cut(x, c(-Inf, .2, .4, .6, .8, Inf), right = FALSE)
predict_bins <- function(rows_tr, rows) {
  b_tr <- bins_cut(d$ndvi_avg[rows_tr]); b <- bins_cut(d$ndvi_avg[rows])
  M <- t(vapply(levels(b_tr), function(l) {
    i <- rows_tr[b_tr == l]
    if (length(i)) colMeans(Y[i, , drop = FALSE]) else colMeans(Y[rows_tr, ])
  }, numeric(nb)))
  M[as.integer(b), , drop = FALSE]
}
prod_offset <- P$delta_ndvi      # rows = paired points, as applied by 04

# --- 3. Spatial-block CV (held-out predictions for every calibration row) ---
ic <- which(calib)
cv_cache <- file.path(v2_dir, "veg_offset_cvpred_cache.rds")
key <- list(forms = lapply(forms, deparse), K_pc = K_pc, ic = ic, fold = d$cv_fold[ic])
cached <- if (file.exists(cv_cache)) readRDS(cv_cache) else NULL
if (!is.null(cached) && identical(cached$key, key)) {
  cat("Reusing cached CV predictions\n"); cv_pred <- cached$cv_pred
} else {
cv_pred <- c(list(B_bins = matrix(NA_real_, nrow(d), nb)),
             purrr::map(forms, ~ matrix(NA_real_, nrow(d), nb)))
for (k in 1:5) {
  tr <- ic[d$cv_fold[ic] != k]; te <- ic[d$cv_fold[ic] == k]
  cat(sprintf("fold %d: train %d / test %d\n", k, length(tr), length(te)))
  cv_pred$B_bins[te, ] <- predict_bins(tr, te)
  for (m in names(forms)) {
    f <- fit_offset(forms[[m]], tr)
    cv_pred[[m]][te, ] <- predict_offset(f, te)
  }
}
saveRDS(list(key = key, cv_pred = cv_pred), cv_cache)
}
cv_pred <- c(list(none = matrix(0, nrow(d), nb), B_prod = prod_offset), cv_pred)

score <- function(R) c(rms = sqrt(mean(R^2)), mean_abs_bias = mean(abs(colMeans(R))),
                       nir_bias = mean(R[, wl[gb] >= 800 & wl[gb] <= 900]))
resid_of <- function(m, sel) (Y - cv_pred[[m]])[sel, gb, drop = FALSE]
cv <- purrr::map_dfr(names(cv_pred), function(m) dplyr::bind_rows(
  tibble::tibble(model = m, set = "vegetated", !!!score(resid_of(m, veg))),
  tibble::tibble(model = m, set = "bare",      !!!score(resid_of(m, bare)))))
readr::write_csv(cv, file.path(v2_dir, "veg_offset_cv.csv"))
cat("\nSpatial-block CV, held-out residual (L2 units, good bands):\n")
print(as.data.frame(cv), digits = 4)

# Residual bias by 2025-map lifeform and melt band (diagnostic only).
nirw <- wl >= 800 & wl <= 900
by_fam <- purrr::map_dfr(names(cv_pred), function(m) {
  R <- Y - cv_pred[[m]]
  d |> dplyr::mutate(nir_res = rowMeans(R[, nirw]),
                     rms = sqrt(rowMeans(R[, gb]^2))) |>
    dplyr::filter(.env$calib) |>
    dplyr::mutate(family = dplyr::coalesce(family_map, "unmapped")) |>
    dplyr::group_by(family, melt_band) |>
    dplyr::summarise(n = dplyr::n(), nir_bias = mean(nir_res),
                     rms = sqrt(mean(rms^2)), .groups = "drop") |>
    dplyr::mutate(model = m)
})
readr::write_csv(by_fam, file.path(v2_dir, "veg_offset_by_family.csv"))
fam_tbl <- by_fam |> dplyr::filter(model %in% c("none", "B_prod", "B_bins", "M6_interact", "M4_illum")) |>
  dplyr::group_by(model, family) |>
  dplyr::summarise(nir_bias = weighted.mean(nir_bias, n), n = sum(n), .groups = "drop") |>
  tidyr::pivot_wider(names_from = model, values_from = nir_bias)
cat("\nHeld-out NIR (800-900 nm) bias by 2025-map lifeform (diagnostic):\n")
print(as.data.frame(fam_tbl), digits = 3)

# --- 4. Full fits; local-change retention -------------------------------------
cat("\nFull fits ...\n")
full <- purrr::map(forms, ~ fit_offset(.x, ic))
pred_full <- function(m, rows) {
  if (m == "none") return(matrix(0, length(rows), nb))
  if (m == "B_prod") return(prod_offset[rows, , drop = FALSE])
  if (m == "B_bins") return(predict_bins(ic, rows))
  predict_offset(full[[m]], rows)
}
corrected_dndvi <- function(m, rows, use_cv = FALSE) {
  off <- if (use_cv) cv_pred[[m]][rows, , drop = FALSE] else pred_full(m, rows)
  ndvi_of(P$m25[rows, , drop = FALSE]) - ndvi_of(P$m18[rows, , drop = FALSE] + off)
}
il <- which(lc)
retention <- purrr::map_dfr(names(cv_pred), function(m) {
  dn_lc <- corrected_dndvi(m, il)
  dn_cv <- corrected_dndvi(m, which(veg), use_cv = TRUE)
  tibble::tibble(
    model = m,
    slope_local_change = unname(coef(lm(dn_lc ~ d$dev_dq[il]))[2]),
    gap_greener_minus_browner = mean(dn_lc[d$dev_dq[il] > 0]) -
                                mean(dn_lc[d$dev_dq[il] < 0]),
    slope_calib_veg = unname(coef(lm(dn_cv ~ d$dev_dq[veg]))[2]))
}) |>
  dplyr::mutate(retention = slope_local_change / slope_local_change[model == "none"],
                gap_retention = gap_greener_minus_browner /
                                gap_greener_minus_browner[model == "none"])
readr::write_csv(retention, file.path(v2_dir, "veg_offset_retention.csv"))
cat(sprintf("\nLocal-change retention (n = %d local_change points):\n", length(il)))
print(as.data.frame(retention), digits = 3)

# --- 5. Class flips (RF refit as in 09) -----------------------------------------
js <- readRDS("data/derived/joint_training_set.rds")
features_22 <- c(sprintf("spec_PC%02d", 1:20), "snow_free_doy", "canopy_height_m")
train <- js$training |> dplyr::filter(!is.na(snow_free_doy), !is.na(canopy_height_m))
rf <- ranger::ranger(x = as.matrix(train[, features_22]),
                     y = factor(train$final_label), num.trees = 1000,
                     classification = TRUE, probability = TRUE, seed = 42)
pca <- readr::read_csv("data/derived/aop_classifier_pca.csv", show_col_types = FALSE)
# aop_classifier_pca.csv stores wavelengths at 4 significant digits (1005 ->
# "1000"), so nearest-wavelength matching duplicates bands above 1000 nm.
# Rebuild the 348-band set with 05_preprocess_features.R's exact water mask.
pca_band <- which(!((wl >= 1340 & wl <= 1450) | (wl >= 1800 & wl <= 1950) |
                    wl > 2400))
stopifnot(length(pca_band) == nrow(pca),
          max(abs(signif(wl[pca_band], 4) - pca$wavelength_nm)) < 1)
rot <- as.matrix(pca[, sprintf("PC%02d", 1:20)])
classify <- function(M, rows) {
  X <- sweep(M[, pca_band, drop = FALSE], 2, pca$center, "-") %*% rot
  colnames(X) <- sprintf("spec_PC%02d", 1:20)
  X <- cbind(X, snow_free_doy = d$snow_clim[rows],
             canopy_height_m = dplyr::coalesce(d$chm[rows], 0))
  predict(rf, X[, features_22, drop = FALSE])$predictions
}
lookup <- readr::read_csv("data/derived/aop_classified/class_lookup.csv",
                          show_col_types = FALSE)
sage_grp <- c("Artemisia tridentata", "MD01", "MD13", "MD18", "MD03", "MD05")
fam_of <- function(lbl) dplyr::case_when(          # = 26's class -> family
  lbl %in% c(sage_grp, "Purshia tridentata") ~ "sagebrush",
  lbl %in% c("Salix other", "Salix wolfii", "Alnus incana", "Betula glandulosa",
             "Cornus sericea", "Lonicera involucrata",
             "Dasiphora fruticosa")          ~ "riparian_shrub",
  grepl("^[MSA]W\\d", lbl)                   ~ "wet_meadow",
  grepl("^[MSA]D\\d", lbl)                   ~ "dry_meadow",
  grepl("^[MSA]M\\d", lbl)                   ~ "mesic_meadow",
  TRUE                                       ~ "other_shrub")

ia <- which(calib | lc | aud)
p25 <- classify(P$m25[ia, , drop = FALSE], ia)
cls_lv <- colnames(p25)
c25 <- cls_lv[max.col(p25, ties.method = "first")]
fit_ok <- d$purpose[ia] == "fit" & !is.na(d$family_map[ia])
cat(sprintf("\nSanity: RF(2025 point spectra) family == 2025 map family at fit points: %.2f\n",
            mean(fam_of(c25[fit_ok]) == d$family_map[ia][fit_ok])))
grp <- dplyr::case_when(veg[ia] ~ "calib_veg (stable)", bare[ia] ~ "calib_bare (stable)",
                        TRUE ~ d$purpose[ia])
flips <- purrr::map_dfr(c("none", "B_prod", "B_bins", names(forms)), function(m) {
  off <- matrix(0, length(ia), nb)
  is_cal <- calib[ia]
  off[is_cal, ] <- if (m %in% names(cv_pred)) cv_pred[[m]][ia[is_cal], , drop = FALSE] else 0
  if (any(!is_cal)) off[!is_cal, ] <- pred_full(m, ia[!is_cal])
  p18 <- classify(P$m18[ia, , drop = FALSE] + off, ia)
  c18 <- cls_lv[max.col(p18, ties.method = "first")]
  # 22's gate: keep the 2025 class unless 2018's argmax beats it by tau.
  p18_of25 <- p18[cbind(seq_along(ia), match(c25, cls_lv))]
  gated <- ifelse(apply(p18, 1, max) - p18_of25 > tau_gate, c18, c25)
  tibble::tibble(model = m, group = grp, class_flip = c18 != c25,
                 family_flip = fam_of(c18) != fam_of(c25),
                 gated_flip = gated != c25,
                 sage_loss = fam_of(c18) == "sagebrush" & fam_of(c25) != "sagebrush")
}) |>
  dplyr::group_by(model, group) |>
  dplyr::summarise(n = dplyr::n(), class_flip = mean(class_flip),
                   family_flip = mean(family_flip), gated_flip = mean(gated_flip),
                   sage_loss = mean(sage_loss), .groups = "drop")
readr::write_csv(flips, file.path(v2_dir, "veg_offset_flips.csv"))
cat("\nClass flips 2018(corrected) vs 2025 (held-out offsets at calibration points):\n")
print(as.data.frame(flips), digits = 3)

# --- 6. Selection + save ---------------------------------------------------------
cand <- cv |> dplyr::filter(set == "vegetated", model %in% names(forms)) |>
  dplyr::left_join(retention |> dplyr::select(model, retention), by = "model")
pass <- cand |> dplyr::filter(retention >= retain_bar)
best <- if (nrow(pass)) pass$model[which.min(pass$rms)] else cand$model[which.min(cand$rms)]
ref_rms <- cv$rms[cv$model == "B_prod" & cv$set == "vegetated"]
cat(sprintf("\nSelected: %s (veg RMS %.5f vs production %.5f; retention %.2f)%s\n",
            best, cand$rms[cand$model == best], ref_rms,
            cand$retention[cand$model == best],
            if (nrow(pass)) "" else "  ** no model met the retention bar **"))
saveRDS(list(model = best, fit = full[[best]], covariates = covs, K_pc = K_pc,
             good_band = gb, wavelength_nm = wl,
             recipe = "Δ̂ added to the L2-normalized 2018 spectrum; covariates per 27 §1"),
        file.path(v2_dir, "veg_offset_model.rds"))

# --- 7. Figures -------------------------------------------------------------------
lab <- c(none = "none", B_prod = "NDVI bins (production)", B_bins = "NDVI bins (mean NDVI, refit)",
         M1_amount = "M1 amount", M2_stage = "M2 + stage", M3_cond = "M3 + condition",
         M4_illum = "M4 + cos i", M5_structure = "M5 + structure", M6_interact = "M6 + interactions")
mres <- purrr::map_dfr(c("none", "B_prod", best), function(m) {
  R <- Y - cv_pred[[m]]
  purrr::map_dfr(levels(d$melt_band), function(b) {
    s <- veg & d$melt_band == b
    tibble::tibble(wavelength_nm = wl, resid = ifelse(gb, colMeans(R[s, , drop = FALSE]), NA),
                   melt_band = b, model = lab[m])
  })
})
grDevices::cairo_pdf("docs/figures/veg_offset_model.pdf", width = 11, height = 7, onefile = TRUE)
print(ggplot(cv |> dplyr::mutate(model = factor(lab[model], lab)),
             aes(model, rms, fill = set)) +
        geom_col(position = "dodge") +
        coord_cartesian(ylim = c(0.8, 1.02) * range(cv$rms)) +
        labs(x = NULL, y = "held-out RMS (L2 units)",
             title = "Label-free 2018→2025 offset: spatial-block CV",
             subtitle = sprintf("calibration points (veg %d, bare %d); selected: %s",
                                sum(veg), sum(bare), lab[best])) +
        theme_minimal(base_size = 10) +
        theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top"))
print(ggplot(mres, aes(wavelength_nm, resid, colour = model)) +
        geom_hline(yintercept = 0, colour = "grey60") + geom_line(na.rm = TRUE) +
        facet_wrap(~melt_band, ncol = 1) +
        labs(y = "mean held-out residual (2025 − corrected 2018)",
             title = "Vegetated calibration points: residual offset by melt band") +
        theme_minimal(base_size = 10) + theme(legend.position = "top"))
print(ggplot(flips |> dplyr::filter(model %in% c("none", "B_prod", "B_bins", best)) |>
               dplyr::mutate(model = factor(lab[model], lab)),
             aes(group, family_flip, fill = model)) +
        geom_col(position = "dodge") +
        labs(x = NULL, y = "share of points changing lifeform family (ungated)",
             title = "Class flips 2018 (corrected) vs 2025",
             subtitle = "Stable calibration points: lower is better. Audits/local_change: real change expected.") +
        theme_minimal(base_size = 10) +
        theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top"))
grDevices::dev.off()
cat("Wrote docs/figures/veg_offset_model.pdf\n")
