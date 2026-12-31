# 31_feature_set_benchmark.R — I1 (docs/integration_roadmap.md): do unmixing / SMR
# features beat L2-normalized PCs for the classifier?
#
# Feature sets (each + snow-free DOY + CHM, as deployed):
#   pca20        L2-normalized PCA (fit: 2025 meadow training), k = 20 — the 29 "PCA_prod"
#   deployed28   spec_PC01-20 + 6 indices from the joint training set (production)
#   mix          bundle fractions (gv dryland npv soil shade rmse) + SVD S V D rms
#   smr*         PCs of the SMR residual (P: training fit; L: landscape fit; nP: normalized residual)
#   idx          8 indices (6 deployed + linear CAI / clay depths)
# Metrics (as 29): RF CV accuracy / macro recall (stratified 5-fold x 3 seeds), plus meadow
# accuracy and shrub macro recall; floristic r (meadow, vs Hellinger); year noise at held-out
# paired points (bare / veg); illumination partial R2; plus the 2018 vs 2025 predicted-class flip
# share at the paired points (unweighted RF on all training rows; DOY fixed at the training median,
# CHM 10 m for tree families else 0). 2018 points are divided by the uniform gain for EVERY set.
#
# Inputs: data/derived/experiments/I1/features_{train,p18,p25}.csv (class_features.py),
#         I1/{train,paired}_spectra.csv (30), composition_species.rds, gain CSV
# Outputs: data/derived/experiments/I1/feature_set_benchmark{,_rf}.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(ranger)
})
D <- "data/derived/experiments/I1"
N_TREES <- 500L

ft  <- read_csv(file.path(D, "features_train.csv"), show_col_types = FALSE)
f18 <- read_csv(file.path(D, "features_p18.csv"), show_col_types = FALSE)
f25 <- read_csv(file.path(D, "features_p25.csv"), show_col_types = FALSE)
ts  <- read_csv(file.path(D, "train_spectra.csv"), show_col_types = FALSE)
ps  <- read_csv(file.path(D, "paired_spectra.csv"), show_col_types = FALSE)
jt  <- readRDS("data/derived/joint_training_set.rds")$training |>
  mutate(site_number = as.numeric(site_number))
stopifnot(all(ft$site_number == ts$site_number), all(f25$pid == ps$pid))

# --- L2-normalized PCA baseline (as 29) ---------------------------------------
P  <- readRDS("data/derived/year_effect_v2/year_effect_paired.rds")
wl <- P$wls$wavelength_nm
pb <- which(!((wl >= 1340 & wl <= 1450) | (wl >= 1800 & wl <= 1950) | wl > 2400))
g  <- read_csv("data/derived/endmembers/endmember_gain_CRBU_2018.csv", show_col_types = FALSE) |>
  arrange(band_number) |> pull(gain)
l2 <- function(M) M / sqrt(rowSums(M^2))
nb <- length(wl)
Xt  <- l2(as.matrix(ts[, sprintf("rfl_band_%d", seq_len(nb))]))[, pb]
X18 <- l2(sweep(as.matrix(ps[, sprintf("s18_%d", seq_len(nb))]), 2, g, "/"))[, pb]
X25 <- l2(as.matrix(ps[, sprintf("s25_%d", seq_len(nb))]))[, pb]
fit <- ts$Year == 2025 & ts$class_type == "meadow"
pc <- prcomp(Xt[fit, ], center = TRUE, scale. = FALSE)
proj <- function(X) { Z <- sweep(X, 2, pc$center) %*% pc$rotation[, 1:20]; colnames(Z) <- sprintf("pca_%02d", 1:20); Z }
ft  <- bind_cols(ft, as_tibble(proj(Xt)))
f18 <- bind_cols(f18, as_tibble(proj(X18)))
f25 <- bind_cols(f25, as_tibble(proj(X25)))
dep <- jt |> select(site_number, Year, starts_with("spec_PC"), ndvi, ndwi, pri, red_edge_slope, cai, ndli) |>
  rename_with(\(x) paste0("dep_", x), -c(site_number, Year))
ft <- ft |> left_join(dep, by = c("site_number", "Year"))
stopifnot(!anyNA(ft$dep_spec_PC01))

cols <- function(prefix, k = NULL) {
  v <- grep(paste0("^", prefix), names(ft), value = TRUE)
  if (!is.null(k)) v <- v[seq_len(k)]
  v
}
mix <- c(cols("bundle_"), cols("svd_"))
idx <- cols("idx_")
sets <- list(
  pca20        = cols("pca_"),
  deployed28   = cols("dep_"),
  dep_pc20     = cols("dep_spec_PC"),
  pca20_depidx = c(cols("pca_"), setdiff(cols("dep_"), cols("dep_spec_PC"))),
  pca20_idx    = c(cols("pca_"), idx),
  mix          = mix,
  smrP20       = cols("smrP_", 20),
  mix_smrP10   = c(mix, cols("smrP_", 10)),
  mix_smrP20   = c(mix, cols("smrP_", 20)),
  mix_smrL20   = c(mix, cols("smrL_", 20)),
  mix_smrnP20  = c(mix, cols("smrnP_", 20)),
  mix_smrP20_idx = c(mix, cols("smrP_", 20), idx),
  pca20_mix    = c(cols("pca_"), mix),
  pca20_mix_idx = c(cols("pca_"), mix, idx)
)

# --- 1. RF CV -------------------------------------------------------------------
y <- factor(ft$final_label)
fold_of <- function(seed) {
  set.seed(seed); f <- integer(length(y))
  for (l in levels(y)) { i <- which(y == l); f[i] <- ((sample(seq_along(i)) - 1L) %% 5L) + 1L }
  f
}
folds <- lapply(c(42, 43, 44), fold_of)
anc <- as.matrix(ft[, c("snow_free_doy", "canopy_height_m")])
is_m <- ft$class_type == "meadow"
rf_cv <- function(F) {
  map_dfr(seq_along(folds), function(s) {
    fd <- folds[[s]]; pred <- factor(rep(NA, length(y)), levels = levels(y))
    for (f in 1:5) {
      m <- ranger(x = F[fd != f, , drop = FALSE], y = y[fd != f], num.trees = N_TREES,
                  seed = 100 * s + f, num.threads = 8)
      pred[fd == f] <- predict(m, F[fd == f, , drop = FALSE])$predictions
    }
    ok <- pred == y
    tibble(seed = s, acc = mean(ok), macro_recall = mean(tapply(ok, y, mean)),
           meadow_acc = mean(ok[is_m]),
           shrub_macro_recall = mean(tapply(ok[!is_m], droplevels(y[!is_m]), mean)))
  })
}

# --- 2-5. floristic, year noise, illumination, flips -------------------------------
cs  <- readRDS("data/derived/composition_species.rds")
mi  <- ft |> mutate(i = row_number()) |> filter(class_type == "meadow") |>
  inner_join(cs$hellinger |> mutate(site_number = as.numeric(site_number)), by = c("site_number", "Year"))
Hd  <- dist(as.matrix(mi[, cs$feature_cols]))
d   <- P$d
ok_pair <- d$use & is.finite(rowSums(X18)) & is.finite(rowSums(X25))
blk <- paste(floor(d$x_utm / 2000), floor(d$y_utm / 2000))
set.seed(7)
ub <- unique(blk); bfold <- setNames(sample(rep_len(1:5, length(ub))), ub)[blk]
held <- bfold %in% c(4, 5)                       # same held-out blocks as 29
pair_bare <- ok_pair & held & d$family_map %in% "bare"
pair_veg  <- ok_pair & held & !(d$family_map %in% c("bare", NA))
fam <- factor(d$family_map[ok_pair]); nd <- d$ndvi25[ok_pair]; ci <- d$cosi_2025[ok_pair]
okc <- is.finite(ci) & !is.na(fam)
zscale <- function(Z, ref) sweep(sweep(Z, 2, colMeans(ref)), 2, apply(ref, 2, sd), "/")
tree_pt <- d$family_map %in% c("conifer", "deciduous_tree")
anc_pt  <- cbind(snow_free_doy = median(ft$snow_free_doy), canopy_height_m = ifelse(tree_pt, 10, 0))

rows <- list(); rf_all <- list()
set.seed(11)
smp <- sample(which(ok_pair), 1500)
for (nm in names(sets)) {
  v <- sets[[nm]]
  F <- cbind(as.matrix(ft[, v]), anc)
  cv <- rf_cv(F) |> mutate(set = nm)
  rf_all[[nm]] <- cv
  r <- tibble(set = nm, n_feat = length(v) + 2L,
              acc = mean(cv$acc), acc_se = sd(cv$acc) / sqrt(3), macro_recall = mean(cv$macro_recall),
              meadow_acc = mean(cv$meadow_acc), shrub_macro_recall = mean(cv$shrub_macro_recall))
  if (all(v %in% names(f25))) {
    Zt <- as.matrix(ft[, v]); Z18 <- as.matrix(f18[, v]); Z25 <- as.matrix(f25[, v])
    ref <- Z25[ok_pair, , drop = FALSE]
    zt <- zscale(Zt, ref); z18 <- zscale(Z18, ref); z25 <- zscale(Z25, ref)
    between <- mean(as.vector(dist(z25[smp, ]))^2)
    yn <- function(sel) mean(rowSums((z25[sel, ] - z18[sel, ])^2)) / between
    pr2 <- sapply(seq_along(v), function(j) {
      zz <- z25[ok_pair, j][okc]
      1 - sum(resid(lm(zz ~ fam[okc] + nd[okc] + ci[okc]))^2) / sum(resid(lm(zz ~ fam[okc] + nd[okc]))^2)
    })
    m <- ranger(x = F, y = y, num.trees = N_TREES, seed = 1, num.threads = 8)
    p18 <- predict(m, cbind(Z18[ok_pair, ], anc_pt[ok_pair, ]))$predictions
    p25 <- predict(m, cbind(Z25[ok_pair, ], anc_pt[ok_pair, ]))$predictions
    flip <- p18 != p25; fb <- d$family_map[ok_pair] %in% "bare"
    r <- r |> mutate(floristic_r = cor(as.vector(dist(zt[mi$i, ])), as.vector(Hd), method = "spearman"),
                     year_noise_bare = yn(pair_bare), year_noise_veg = yn(pair_veg),
                     cosi_partial_r2 = mean(pr2),
                     flip_bare = mean(flip[fb]), flip_veg = mean(flip[!fb]))
  }
  rows[[nm]] <- r
  cat(sprintf("  %-15s acc %.3f  meadow %.3f  shrub-mr %.3f  flip_veg %s\n", nm, r$acc, r$meadow_acc,
              r$shrub_macro_recall, if (is.null(r$flip_veg)) "-" else sprintf("%.3f", r$flip_veg)))
}
summ <- bind_rows(rows)
write_csv(bind_rows(rf_all), file.path(D, "feature_set_benchmark_rf.csv"))
write_csv(summ, file.path(D, "feature_set_benchmark.csv"))
options(width = 200)
print(as.data.frame(summ |> mutate(across(where(is.double), \(x) signif(x, 3)))))
