# 29_representation_benchmark.R — prototype benchmark of spectral
# representations (PCA vs MNF, two fit sets) on data already on disk.
#
# Every representation is a linear map of the L2-normalized spectrum on the
# 348 classifier bands (same inclusive water mask as meadow/05). Scored on:
#   1. class separability: RF CV (k comps + snow-free DOY + CHM, as deployed),
#      stratified 5-fold, 3 fold seeds; overall accuracy + macro recall
#   2. floristic fidelity: Spearman r between z-scaled component distance and
#      species Hellinger distance (meadow training sites)
#   3. year noise: E||z25 - z18||^2 / E||z_i - z_j||^2 at paired v2 points with
#      calib & qual (raw 2018, no correction) — bare and vegetated separately
#   4. illumination: mean partial R^2 of cos i in lm(z ~ family + ndvi + cos i)
#      (2025 spectra at the same points)
#
# MNF noise covariance here is the SPECTRAL-difference estimate (residual of
# each band from the mean of its two neighbours, pooled over all spectra).
# It also counts fine real spectral structure as noise; the spatial
# shift-difference estimate from 1 m pixels needs a Hub extraction.
#
# Inputs: veg_spectra.rds, shrub_veg_spectra.rds, joint_training_set.rds,
#         composition_species.rds, year_effect_v2/year_effect_paired.rds
# Outputs: data/derived/representation_benchmark.csv,
#          data/derived/representation_benchmark_rf.csv,
#          docs/figures/representation_benchmark.pdf

suppressPackageStartupMessages({
  library(tidyverse)
  library(ranger)
})
set.seed(42)

K_SET   <- c(12L, 20L, 30L)
N_TREES <- 500L

# --- spectra -----------------------------------------------------------------
vs  <- readRDS("data/derived/veg_spectra.rds")
shr <- readRDS("data/derived/shrub_veg_spectra.rds")
jt  <- readRDS("data/derived/joint_training_set.rds")$training |>
  filter(!is.na(canopy_height_m), !is.na(snow_free_doy))
P   <- readRDS("data/derived/year_effect_v2/year_effect_paired.rds")

wl <- P$wls$wavelength_nm
pb <- which(!((wl >= 1340 & wl <= 1450) | (wl >= 1800 & wl <= 1950) | wl > 2400))
stopifnot(length(pb) == 348)
bcols <- sprintf("rfl_band_%d", P$wls$band_number)

l2 <- function(M) M / sqrt(rowSums(M^2))
spec_of <- function(df) l2(as.matrix(df[, bcols]))

mead <- vs$joined |> select(site_number, Year, all_of(bcols)) |>
  distinct(site_number, Year, .keep_all = TRUE)
shrb <- shr$joined |> select(site_number, Year, all_of(bcols)) |>
  distinct(site_number, Year, .keep_all = TRUE)
tr <- bind_rows(
  jt |> filter(class_type == "meadow") |> inner_join(mead, by = c("site_number", "Year")),
  jt |> filter(class_type == "shrub")  |> inner_join(shrb, by = c("site_number", "Year")))
cat(sprintf("Training rows with spectra: %d of %d (%d classes)\n",
            nrow(tr), nrow(jt), n_distinct(tr$final_label)))
Xtr <- spec_of(tr)[, pb]

d   <- P$d
m18 <- l2(P$m18)[, pb]; m25 <- l2(P$m25)[, pb]
ok_pair <- d$use & is.finite(rowSums(m18)) & is.finite(rowSums(m25))
cat(sprintf("Paired points used: %d (bare %d)\n", sum(ok_pair),
            sum(ok_pair & d$family_map %in% "bare")))

# fit sets: production (2025 meadow training) vs landscape (2025 paired points)
fit_sets <- list(
  prod = l2(as.matrix(mead[mead$Year == 2025L, bcols]))[, pb],
  land = m25[ok_pair & d$purpose %in% c("fit", "invariant", "v1_reextract"), ])

# --- noise covariance (spectral differences, pooled) ------------------------
contig <- which(diff(pb) == 1)
mid <- intersect(contig + 1L, contig)          # positions with both neighbours contiguous
spectral_resid <- function(M) {
  R <- matrix(0, nrow(M), ncol(M))
  R[, mid] <- M[, mid] - (M[, mid - 1L] + M[, mid + 1L]) / 2
  R[, -mid] <- NA
  R
}
pool <- rbind(Xtr, m18[ok_pair, ], m25[ok_pair, ])
Rn <- spectral_resid(pool)
# fill edge bands with the nearest interior band's residual SD (diagonal only)
Sn <- cov(Rn[, mid])
SN <- diag(apply(Rn[, mid], 2, var)[sapply(seq_along(pb), \(j) which.min(abs(mid - j)))])
SN[mid, mid] <- Sn
cat(sprintf("Noise cov from %d spectra; noise SD (median over bands) %.2e\n",
            nrow(pool), median(sqrt(diag(SN)))))

# --- year-difference "noise" (2 km blocks; train folds only) ---------------
# MNF_year treats the 2018->2025 difference at calibration points as the
# noise to suppress. Year-noise metrics below use only the held-out blocks.
blk <- paste(floor(d$x_utm / 2000), floor(d$y_utm / 2000))
set.seed(7)
ub <- unique(blk); bfold <- setNames(sample(rep_len(1:5, length(ub))), ub)[blk]
held <- bfold %in% c(4, 5)
SY <- cov((m25 - m18)[ok_pair & !held, ])
cat(sprintf("Year-noise cov from %d train-block pairs; %d held-out pairs\n",
            sum(ok_pair & !held), sum(ok_pair & held)))

# --- representations --------------------------------------------------------
fit_pca <- function(X) {
  p <- prcomp(X, center = TRUE, scale. = FALSE)
  list(mu = p$center, W = p$rotation)
}
fit_mnf <- function(X, SN, ridge = 1e-2) {
  SNr <- SN + ridge * mean(diag(SN)) * diag(nrow(SN))
  e <- eigen(SNr, symmetric = TRUE)
  Wh <- e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors)   # SN^-1/2
  mu <- colMeans(X)
  Ss <- cov(X)
  g <- eigen(Wh %*% Ss %*% Wh, symmetric = TRUE)
  list(mu = mu, W = Wh %*% g$vectors, snr = g$values)
}
reps <- list()
for (fs in names(fit_sets)) {
  reps[[paste0("PCA_", fs)]] <- fit_pca(fit_sets[[fs]])
  for (rg in c(1e-3, 1e-2, 1e-1))
    reps[[sprintf("MNF_%s_r%g", fs, rg)]] <- fit_mnf(fit_sets[[fs]], SN, rg)
  reps[[paste0("MNFyear_", fs)]] <- fit_mnf(fit_sets[[fs]], SY, 1e-2)
  reps[[paste0("MNFmix_", fs)]]  <- fit_mnf(fit_sets[[fs]], SN / sum(diag(SN)) + SY / sum(diag(SY)), 1e-2)
}
project <- function(r, X, k) sweep(X, 2, r$mu) %*% r$W[, seq_len(k)]

# --- 1. RF separability ------------------------------------------------------
y <- factor(tr$final_label)
fold_of <- function(seed) {
  set.seed(seed); f <- integer(length(y))
  for (l in levels(y)) { i <- which(y == l); f[i] <- ((sample(seq_along(i)) - 1L) %% 5L) + 1L }
  f
}
folds <- lapply(c(42, 43, 44), fold_of)
rf_cv <- function(F) {
  map_dfr(seq_along(folds), function(s) {
    fd <- folds[[s]]; pred <- factor(rep(NA, length(y)), levels = levels(y))
    for (f in 1:5) {
      m <- ranger(x = F[fd != f, , drop = FALSE], y = y[fd != f], num.trees = N_TREES,
                  seed = 100 * s + f, num.threads = 8)
      pred[fd == f] <- predict(m, F[fd == f, , drop = FALSE])$predictions
    }
    tibble(seed = s, acc = mean(pred == y),
           macro_recall = mean(tapply(pred == y, y, mean)))
  })
}
anc <- as.matrix(tr[, c("snow_free_doy", "canopy_height_m")])
rf_rows <- list()
for (nm in names(reps)) for (k in K_SET) {
  F <- cbind(project(reps[[nm]], Xtr, k), anc)
  rf_rows[[length(rf_rows) + 1]] <- rf_cv(F) |> mutate(rep = nm, k = k)
  cat(sprintf("  RF %-16s k=%2d  acc %.3f\n", nm, k, mean(tail(rf_rows, 1)[[1]]$acc)))
}
# references: production 28 features as in 02; and all 348 bands
ref_prod <- as.matrix(tr[, c(sprintf("spec_PC%02d", 1:20), "ndvi", "ndwi", "pri",
                             "red_edge_slope", "cai", "ndli")])
rf_rows[[length(rf_rows) + 1]] <- rf_cv(cbind(ref_prod, anc)) |>
  mutate(rep = "deployed_28feat", k = 20L)
rf_rows[[length(rf_rows) + 1]] <- rf_cv(cbind(Xtr, anc)) |> mutate(rep = "bands_348", k = 348L)
rf <- bind_rows(rf_rows)

# --- 2-4. floristic / year noise / illumination -----------------------------
cs <- readRDS("data/derived/composition_species.rds")
hel <- cs$hellinger
mi <- tr |> mutate(i = row_number()) |> filter(class_type == "meadow") |>
  inner_join(hel, by = c("site_number", "Year"))
Hd <- dist(as.matrix(mi[, cs$feature_cols]))

zscale <- function(Z, ref) sweep(sweep(Z, 2, colMeans(ref)), 2, apply(ref, 2, sd), "/")
pair_bare <- ok_pair & held & d$family_map %in% "bare"
pair_veg  <- ok_pair & held & !(d$family_map %in% c("bare", NA))
fam <- factor(d$family_map[ok_pair])
nd  <- d$ndvi25[ok_pair]; ci <- d$cosi_2025[ok_pair]
okc <- is.finite(ci) & !is.na(fam)

metrics <- list()
for (nm in names(reps)) for (k in K_SET) {
  r <- reps[[nm]]
  Zt <- project(r, Xtr, k)
  Z18 <- project(r, m18, k); Z25 <- project(r, m25, k)
  ref <- Z25[ok_pair, , drop = FALSE]
  zt <- zscale(Zt, ref); z18 <- zscale(Z18, ref); z25 <- zscale(Z25, ref)
  flor <- cor(as.vector(dist(zt[mi$i, ])), as.vector(Hd), method = "spearman")
  between <- mean(as.vector(dist(z25[sample(which(ok_pair), 1500), ]))^2)
  yn <- function(sel) mean(rowSums((z25[sel, ] - z18[sel, ])^2)) / between
  pr2 <- sapply(seq_len(k), function(j) {
    zz <- z25[ok_pair, j][okc]
    full <- lm(zz ~ fam[okc] + nd[okc] + ci[okc]); red <- lm(zz ~ fam[okc] + nd[okc])
    1 - sum(resid(full)^2) / sum(resid(red)^2)
  })
  metrics[[length(metrics) + 1]] <- tibble(
    rep = nm, k = k, floristic_r = flor,
    year_noise_bare = yn(pair_bare), year_noise_veg = yn(pair_veg),
    cosi_partial_r2 = mean(pr2))
}
met <- bind_rows(metrics)

summ <- rf |> group_by(rep, k) |>
  summarise(acc_se = sd(acc) / sqrt(n()), acc = mean(acc),
            macro_recall = mean(macro_recall), .groups = "drop") |>
  left_join(met, by = c("rep", "k")) |>
  arrange(k, desc(acc))
write_csv(rf, "data/derived/representation_benchmark_rf.csv")
write_csv(summ, "data/derived/representation_benchmark.csv")
options(width = 160)
print(as.data.frame(summ |> mutate(across(where(is.double), \(x) signif(x, 3)))))

# --- figure -------------------------------------------------------------------
long <- summ |> filter(!is.na(floristic_r)) |>
  select(rep, k, acc, floristic_r, year_noise_bare, year_noise_veg, cosi_partial_r2) |>
  pivot_longer(-c(rep, k)) |>
  mutate(family = sub("_.*", "", rep), fit = ifelse(grepl("_prod", rep), "prod", "land"))
g <- ggplot(long, aes(k, value, colour = rep)) + geom_line() + geom_point() +
  facet_wrap(~name, scales = "free_y") + theme_bw(10) +
  labs(title = "Spectral representation benchmark (prototype)",
       subtitle = "acc/floristic_r: higher better; year_noise/cosi: lower better",
       x = "components (k)", y = NULL)
ggsave("docs/figures/representation_benchmark.pdf", g, width = 11, height = 6.5)
cat("Wrote data/derived/representation_benchmark{,_rf}.csv + docs/figures/representation_benchmark.pdf\n")
