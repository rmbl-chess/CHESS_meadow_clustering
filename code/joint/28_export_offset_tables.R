# 28_export_offset_tables.R — export the step-3 offset model (27) as lookup
# tables in classifier-PC space, for wall-to-wall application in Python
# (code/python/apply_offset_model.py) without R/mgcv on the Hub.
#
# The offset is linear in the spectrum, so on the classifier basis
#   PC_corrected(2018) = PC_raw(2018) + Δ̂[pca bands] %*% R
# and Δ̂[good bands] = mu + S %*% t(rot), S = per-PC GAM predictions. Every
# GAM term is a sum of smooths, so ΔPC = c0 + Σ_terms T_term(x), with each
# term tabulated on a fine grid (1-D) or lattice (2-D ti) and already pushed
# through t(rot[pca bands, ]) %*% R. GAM terms are centred, so a term whose
# input is missing contributes 0 (its training-average effect).
#
# Inputs:
#   data/derived/year_effect_v2/veg_offset_model.rds, year_effect_paired.rds  (24, 27)
#   data/derived/aop_classifier_pca.csv (with band_number)
# Outputs (committed, read by apply_offset_model.py):
#   data/derived/year_effect_v2/veg_offset_tables.json
#   data/derived/year_effect_v2/veg_offset_tables_check.csv  (self-test rows)

suppressPackageStartupMessages({
  library(tidyverse)
  library(mgcv)
  library(jsonlite)
})
set.seed(42)

v2_dir <- "data/derived/year_effect_v2"
G1 <- 401L   # 1-D grid points
G2 <- 41L    # per axis, 2-D lattices

M  <- readRDS(file.path(v2_dir, "veg_offset_model.rds"))
fit <- M$fit; gb <- M$good_band; nb <- length(gb)
pca <- readr::read_csv("data/derived/aop_classifier_pca.csv", show_col_types = FALSE)
stopifnot("band_number" %in% names(pca))
pb <- pca$band_number
R  <- as.matrix(pca[, sprintf("PC%02d", 1:20)])

rot_full <- matrix(0, nb, ncol(fit$rot)); rot_full[gb, ] <- fit$rot
mu_full  <- numeric(nb);                  mu_full[gb]   <- fit$mu
Q <- t(rot_full[pb, , drop = FALSE]) %*% R          # (K x 20): GAM scores -> ΔPC

g1 <- fit$gams[[1]]
train <- g1$model                                     # covariates as fitted
term_labels <- vapply(g1$smooth, function(s) s$label, "")
term_vars   <- lapply(g1$smooth, function(s) s$term)
intercepts  <- vapply(fit$gams, function(g) unname(coef(g)[1]), 0)
c0 <- as.numeric(mu_full[pb] %*% R + intercepts %*% Q)

base_row <- as.data.frame(lapply(train[, M$covariates], median))
term_pred <- function(nd, lab) {
  # K columns: each GAM's contribution of term `lab` at rows of nd
  vapply(fit$gams, function(g) predict(g, newdata = nd, type = "terms")[, lab],
         numeric(nrow(nd)))
}
rng <- function(v) range(train[[v]])

terms <- purrr::map(seq_along(term_labels), function(i) {
  vars <- term_vars[[i]]; lab <- term_labels[[i]]
  if (length(vars) == 1) {
    grid <- seq(rng(vars)[1], rng(vars)[2], length.out = G1)
    nd <- base_row[rep(1, G1), , drop = FALSE]; nd[[vars]] <- grid
    vals <- term_pred(nd, lab) %*% Q                  # G1 x 20
    list(type = "1d", label = lab, var = vars, grid = grid, values = unname(vals))
  } else {
    ga <- seq(rng(vars[1])[1], rng(vars[1])[2], length.out = G2)
    gbb <- seq(rng(vars[2])[1], rng(vars[2])[2], length.out = G2)
    nd <- base_row[rep(1, G2 * G2), , drop = FALSE]
    nd[[vars[1]]] <- rep(ga, times = G2)               # a varies fastest
    nd[[vars[2]]] <- rep(gbb, each = G2)
    vals <- term_pred(nd, lab) %*% Q                  # (G2*G2) x 20
    arr <- array(vals, c(G2, G2, 20))                 # [ia, ib, pc]
    list(type = "2d", label = lab, vars = vars, grid_a = ga, grid_b = gbb,
         values = unname(arr))
  }
})

# --- validation: table interpolation vs exact GAM predictions -------------
interp1 <- function(t, x) {
  x <- pmin(pmax(x, min(t$grid)), max(t$grid))
  apply(t$values, 2, function(col) stats::approx(t$grid, col, xout = x)$y)
}
interp2 <- function(t, a, b) {
  a <- pmin(pmax(a, min(t$grid_a)), max(t$grid_a))
  b <- pmin(pmax(b, min(t$grid_b)), max(t$grid_b))
  fa <- (a - t$grid_a[1]) / diff(t$grid_a[1:2]); fb <- (b - t$grid_b[1]) / diff(t$grid_b[1:2])
  ia <- pmin(floor(fa), G2 - 2); ib <- pmin(floor(fb), G2 - 2)
  wa <- fa - ia; wb <- fb - ib
  out <- matrix(0, length(a), 20)
  for (k in 1:20) {
    v <- t$values[, , k]
    out[, k] <- (1 - wa) * (1 - wb) * v[cbind(ia + 1, ib + 1)] +
      wa * (1 - wb) * v[cbind(ia + 2, ib + 1)] +
      (1 - wa) * wb * v[cbind(ia + 1, ib + 2)] + wa * wb * v[cbind(ia + 2, ib + 2)]
  }
  out
}
table_dpc <- function(X) {
  out <- matrix(c0, nrow(X), 20, byrow = TRUE)
  for (t in terms) out <- out + if (t$type == "1d") interp1(t, X[[t$var]]) else
    interp2(t, X[[t$vars[1]]], X[[t$vars[2]]])
  out
}
X <- train[, M$covariates]
S <- vapply(fit$gams, function(g) as.numeric(predict(g, newdata = X)), numeric(nrow(X)))
exact <- (sweep(S %*% t(fit$rot), 2, fit$mu, "+"))
ex_full <- matrix(0, nrow(X), nb); ex_full[, gb] <- exact
dpc_exact <- ex_full[, pb] %*% R
dpc_tab <- table_dpc(X)
err <- dpc_tab - dpc_exact
rel <- apply(err, 2, sd) / apply(dpc_exact, 2, sd)
cat(sprintf("Table vs exact ΔPC at %d training points: max |err| %.2e; relative SD per PC: max %.4f, median %.4f\n",
            nrow(X), max(abs(err)), max(rel), median(rel)))
cat("ΔPC SD per PC (exact):\n"); print(signif(apply(dpc_exact, 2, sd), 3))
stopifnot(max(rel) < 0.01)

# --- write ----------------------------------------------------------------
out <- list(
  model = M$model,
  created = as.character(Sys.Date()),
  description = paste("ΔPC lookup tables for the 2018->2025 offset (27).",
                      "PC_corrected_2018 = PC_raw_2018 + c0 + sum of terms;",
                      "1d: linear interpolation over grid (clamped);",
                      "2d: bilinear over grid_a x grid_b (clamped), values[ia][ib][pc];",
                      "a term whose input is missing contributes 0."),
  covariates = M$covariates,
  covariate_rules = list(
    ndvi_avg  = "mean of 2018 and 2025 NDVI (860/660 nm) of the L2-normalized 3 m spectrum",
    gup18     = "clamp(acq_doy_2018 - HLS midGUP_2018, -40, 70)",
    gup25     = "clamp(acq_doy_2025 - HLS midGUP_2025, -40, 70)",
    rel18     = "min(HLS rel_lai_2018 (30 m), 1.2); missing -> 1",
    rel25     = "min(HLS rel_lai_2025 (30 m), 1.2); missing -> 1",
    regional_dq = "500 m circular focal mean of (lai_q95_2025 - lai_q95_2018) over 30 m cells with max(q95) > 0.3",
    cosi_2018 = "cos(sza)cos(slope) + sin(sza)sin(slope)cos(saz - aspect); sun at line start time; SDP R5D013/R5D006",
    cosi_2025 = "as cosi_2018 for 2025",
    lai_mean  = "(lai_q95_2018 + lai_q95_2025) / 2, HLS 30 m",
    log_chm   = "log1p(max(CHM 3 m max, 0)); missing CHM -> 0"),
  pca_band_numbers = pb,
  c0 = c0,
  terms = terms)
jsonlite::write_json(out, file.path(v2_dir, "veg_offset_tables.json"),
                     digits = 8, auto_unbox = TRUE)
chk <- sample(nrow(X), 500)
readr::write_csv(dplyr::bind_cols(X[chk, ], as.data.frame(setNames(
  as.data.frame(dpc_exact[chk, ]), sprintf("dPC%02d", 1:20)))),
  file.path(v2_dir, "veg_offset_tables_check.csv"))
cat(sprintf("Wrote %s (%.1f MB) + check CSV\n", file.path(v2_dir, "veg_offset_tables.json"),
            file.size(file.path(v2_dir, "veg_offset_tables.json")) / 1e6))
