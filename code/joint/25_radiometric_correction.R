# 25_radiometric_correction.R — acquisition-aware radiometric term of the
# 2018->2025 harmonization, fit on invariant (sunlit, snow-free, bare) targets.
#
# Step 2 of the phenology-aware harmonization. Splits the year difference
#   Δ(λ) = R(λ; flight day, view geometry, illumination) + P(λ; stage) + change
# and estimates R ONLY from targets with no phenology, so it can't absorb
# vegetation signal. Candidate models, per band on the L2-normalized
# difference (same space as the production correction):
#   M0 global mean                     (≈ script 13's non-veg baseline)
#   M1 + flight day (2018) + flight day (2025)
#   M2 + signed backscatter VZA (2018, 2025), natural splines
#   M3 + local solar incidence cos(i) (2018, 2025)
# Scored by 5-fold spatial-block CV (2 km blocks) on held-out bare targets,
# and transferred to vegetated pairs: a real radiometric term should shrink
# the vegetated residual too (it can't be phenology there because it was fit
# on bare ground).
#
# Inputs:
#   data/derived/year_effect_v2/year_effect_paired.rds   (24_acquisition_diagnostics.R)
# Outputs (data/derived/year_effect_v2/):
#   radiometric_model.rds          (selected model, for step 3)
#   radiometric_cv.csv
#   radiometric_day_effects.csv    (per-band day effect spectra)
#   docs/figures/radiometric_correction.pdf

suppressPackageStartupMessages({
  library(tidyverse)
  library(splines)
})
set.seed(42)

v2_dir <- "data/derived/year_effect_v2"
P <- readRDS(file.path(v2_dir, "year_effect_paired.rds"))
d <- P$d; wls <- P$wls; gb <- P$good_band
Y_all <- (P$m25 - P$m18)[, gb]
wl <- wls$wavelength_nm[gb]

min_day_n <- 15L   # flight days with fewer bare targets pool into "other"

inv <- with(d, use & point_type == "non_vegetated" &
              ndvi18 < 0.20 & ndvi25 < 0.20)
veg <- with(d, use & point_type == "vegetated")
cat(sprintf("Invariant (bare, sunlit, snow-free, NDVI<0.2 both yrs): %d\n", sum(inv)))
cat(sprintf("Vegetated (transfer test): %d\n", sum(veg)))

pool_days <- function(f, keep) {
  f <- as.character(f)
  f[!(f %in% keep)] <- "other"
  f
}
keep18 <- names(which(table(d$day_2018[inv]) >= min_day_n))
keep25 <- names(which(table(d$day_2025[inv]) >= min_day_n))
d$fd18 <- factor(pool_days(d$day_2018, keep18))
d$fd25 <- factor(pool_days(d$day_2025, keep25))
cat("\nBare targets per flight day:\n")
print(table(`2018` = d$fd18[inv])); print(table(`2025` = d$fd25[inv]))

# Fixed spline bases (boundary knots from the fitting + transfer sets) so CV
# folds, the vegetated transfer and later application share one design.
bk <- function(x) range(x[inv | veg], na.rm = TRUE)
BK <- list(bs18 = bk(d$bs_vza_2018), bs25 = bk(d$bs_vza_2025),
           ci18 = bk(d$cosi_2018),   ci25 = bk(d$cosi_2025))
nsb <- function(x, df, b) ns(pmin(pmax(x, b[1]), b[2]), df = df, Boundary.knots = b)
forms <- list(
  M0 = ~ 1,
  M1 = ~ fd18 + fd25,
  M2 = ~ fd18 + fd25 + nsb(bs_vza_2018, 3, BK$bs18) + nsb(bs_vza_2025, 3, BK$bs25),
  M3 = ~ fd18 + fd25 + nsb(bs_vza_2018, 3, BK$bs18) + nsb(bs_vza_2025, 3, BK$bs25) +
         nsb(cosi_2018, 2, BK$ci18) + nsb(cosi_2025, 2, BK$ci25)
)
design <- function(f, rows) {
  mf <- model.frame(f, data = d, na.action = na.pass)
  X <- model.matrix(f, mf)
  X[rows, , drop = FALSE]
}

# Multivariate least squares with a light ridge (unpenalized intercept) —
# keeps sparse day levels from blowing up a band.
fit_mlm <- function(X, Y, lambda = 1) {
  pen <- diag(lambda, ncol(X)); pen[1, 1] <- 0
  solve(crossprod(X) + pen, crossprod(X, Y))
}

# Spatial blocks for CV.
blk <- interaction(floor(d$x_utm / 2000), floor(d$y_utm / 2000), drop = TRUE)
fold_of_block <- sample(rep_len(1:5, nlevels(blk)))
d$fold <- fold_of_block[as.integer(blk)]

score <- function(R) c(rms = sqrt(mean(R^2)),
                       mean_abs_bias = mean(abs(colMeans(R))))

cv <- purrr::map_dfr(names(forms), function(m) {
  Xa <- design(forms[[m]], seq_len(nrow(d)))
  res_inv <- matrix(NA_real_, sum(inv), ncol(Y_all))
  res_veg <- matrix(NA_real_, sum(veg), ncol(Y_all))
  ii <- which(inv); vv <- which(veg)
  for (k in 1:5) {
    tr <- ii[d$fold[ii] != k]
    B <- fit_mlm(Xa[tr, , drop = FALSE], Y_all[tr, ])
    te <- d$fold[ii] == k
    res_inv[te, ] <- Y_all[ii[te], ] - Xa[ii[te], , drop = FALSE] %*% B
    tv <- d$fold[vv] == k
    res_veg[tv, ] <- Y_all[vv[tv], ] - Xa[vv[tv], , drop = FALSE] %*% B
  }
  dplyr::bind_rows(
    tibble::tibble(model = m, set = "bare (held-out)", !!!score(res_inv)),
    tibble::tibble(model = m, set = "vegetated (transfer)", !!!score(res_veg)))
})
# Reference: no correction at all.
cv <- dplyr::bind_rows(
  tibble::tibble(model = "none", set = "bare (held-out)", !!!score(Y_all[inv, ])),
  tibble::tibble(model = "none", set = "vegetated (transfer)", !!!score(Y_all[veg, ])),
  cv)
cat("\nSpatial-block CV (L2-normalized units, good bands):\n")
print(as.data.frame(cv), digits = 4)
readr::write_csv(cv, file.path(v2_dir, "radiometric_cv.csv"))

# --- Final fit (all invariant targets) ------------------------------------
fits <- purrr::map(forms, function(f) {
  X <- design(f, which(inv)); fit_mlm(X, Y_all[inv, ])
})
best <- cv |> dplyr::filter(set == "bare (held-out)", model != "none") |>
  dplyr::slice_min(rms, n = 1) |> dplyr::pull(model)
cat(sprintf("\nSelected (lowest held-out bare RMS): %s\n", best))

saveRDS(list(model = best, formula = forms[[best]], coef = fits[[best]],
             all_coef = fits, bands = wls$band_number[gb],
             wavelength_nm = wl, day_levels = list(`2018` = levels(d$fd18),
                                                   `2025` = levels(d$fd25)),
             boundary_knots = BK,
             space = "L2-normalized reflectance difference, 2025 - 2018",
             n_invariant = sum(inv)),
        file.path(v2_dir, "radiometric_model.rds"))

# Day-effect spectra from M1 (relative to each year's reference day).
B1 <- fits$M1
day_eff <- tibble::as_tibble(t(B1[-1, , drop = FALSE]), .name_repair = "minimal") |>
  dplyr::mutate(wavelength_nm = wl) |>
  tidyr::pivot_longer(-wavelength_nm, names_to = "term", values_to = "effect") |>
  dplyr::mutate(year = ifelse(grepl("^fd18", term), "2018", "2025"),
                day = sub("^fd(18|25)", "", term),
                # Δ = 2025 − 2018, so a 2018 day effect enters with sign −1:
                # report as that day's own radiometric offset.
                effect_on_year = ifelse(year == "2018", -effect, effect))
readr::write_csv(day_eff, file.path(v2_dir, "radiometric_day_effects.csv"))

# View-geometry effect spectra from M2 at ±12° backscatter, other terms fixed.
geom_curve <- function(var) {
  B <- fits$M2
  grid <- d[rep(which(inv)[1], 3), ]
  grid$bs_vza_2018 <- 0; grid$bs_vza_2025 <- 0
  grid[[var]] <- c(-12, 0, 12)
  X <- model.matrix(forms$M2, model.frame(forms$M2, data = rbind(d, grid),
                                          na.action = na.pass))
  X <- X[(nrow(d) + 1):(nrow(d) + 3), , drop = FALSE]
  pr <- X %*% B
  tibble::tibble(wavelength_nm = wl, fwd = pr[1, ] - pr[2, ],
                 back = pr[3, ] - pr[2, ], var = var)
}
geo <- dplyr::bind_rows(geom_curve("bs_vza_2018"), geom_curve("bs_vza_2025")) |>
  tidyr::pivot_longer(c(fwd, back), names_to = "side", values_to = "effect")

dir.create("docs/figures", showWarnings = FALSE)
grDevices::cairo_pdf("docs/figures/radiometric_correction.pdf",
                     width = 11, height = 7, onefile = TRUE)
print(ggplot(cv, aes(model, rms, fill = model)) + geom_col() +
        facet_wrap(~set, scales = "free_y") +
        labs(y = "held-out RMS (L2 units)", x = NULL,
             title = "Radiometric models, spatial-block CV",
             subtitle = "Fit on bare targets only; vegetated = transfer test") +
        theme_minimal(base_size = 10) + theme(legend.position = "none"))
print(ggplot(day_eff, aes(wavelength_nm, effect_on_year, colour = day)) +
        geom_hline(yintercept = 0, colour = "grey60") + geom_line() +
        facet_wrap(~year, ncol = 1) +
        labs(y = "offset vs reference day (L2 units)",
             title = "Flight-day radiometric offsets (M1, bare targets)") +
        theme_minimal(base_size = 10))
print(ggplot(geo, aes(wavelength_nm, effect, colour = side)) +
        geom_hline(yintercept = 0, colour = "grey60") + geom_line() +
        facet_wrap(~var, ncol = 1) +
        labs(y = "Δ prediction vs nadir (L2 units)",
             title = "View-geometry effect at ±12° in the solar principal plane (M2)") +
        theme_minimal(base_size = 10))
grDevices::dev.off()
cat("Wrote docs/figures/radiometric_correction.pdf\n")
