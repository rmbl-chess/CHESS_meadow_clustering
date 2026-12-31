#!/usr/bin/env python
"""
dryland_cover_model.py — supervised dryland-shrub cover model (objective 2;
docs/unmixing_plan.md, "2026 supplemental plots as a dryland benchmark").
Forced-endmember unmixing compresses sage cover (slope ~0.3 on the 2026
plots), so this predicts the cover share directly from the AOP spectrum of a
cell / plot plus terrain.

Samples (cover share of the non-shadow surface: dryland shrub / all cover):
  cells_A   Task A drone cells, 3x3 m, 25 points (all strata except the locked
            `random` and `dryland_chm`)
  cells_D   Task D dryland cells, 3x3 m, 25 points
  plots25   2025 meadow plots (field cover composition; plot-pixel mean)
  plots26   2026 supplemental plots (field cover composition; plot-pixel mean)
Split: drone cells and 2025 plots by benchmark_site_split.csv (site);
2026 plots by benchmark_plots_2026_split.csv (500 m blocks). `train` uses dev
only; `score` (locked) is refused until the obj-2 thresholds are frozen.

Features: 12 PCs of the brightness-normalized spectrum (PCA fitted on the
training samples), log brightness, NDVI, CAI, NDLI, red-edge slope, SWIR
ratios (1650/2200, 2100/2200), and terrain from the 2025 lidar DTM
(elevation, slope, northness, eastness from a 5 x 5 m window). No CHM: lidar
misses short shrubs.

Model: random forest regression; cross-validation holds out whole groups
(site for cells and 2025 plots, block for 2026 plots).

  python code/python/dryland_cover_model.py train
  python code/python/dryland_cover_model.py score     # locked; after freezing
"""

from __future__ import annotations

import argparse
import json
import logging
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prune_endmember_candidates import LIB_RANGE, band_mask, fill_bands  # noqa: E402

logger = logging.getLogger("dryland_cover_model")

REF = Path("data/small_reference")
DR = Path("data/derived/drone_review")
OUT = Path("data/derived/dryland_model")
DTM = "https://rmbl-chess-data.s3.us-east-2.amazonaws.com/AOP/lidar/CHESS25_{d}_DTM_1m_{v}.tif"
LIDAR_VERSION = {"CRBU": "v3", "ALMO": "v2", "UPTA": "v2"}
DRY = {"Artemisia_tridentata", "Artemisia_cana"}
DRY_GENERA = {"Chrysothamnus", "Ericameria", "Purshia"}
LOCKED_A = ("random", "dryland_chm")


# ---------------------------------------------------------------- samples

def wavelengths() -> np.ndarray:
    return pd.read_csv("data/derived/endmembers/endmember_spectra_2025_wavelengths.csv").wavelength_nm.to_numpy()


def field_dryland(year: int) -> pd.DataFrame:
    c = pd.read_csv("data/derived/cover_combined.csv")
    c = c[c.Year == year]
    sp = [x for x in c.columns if x.endswith("_cover")]
    dry = [x for x in sp if x[:-6] in DRY or x.split("_")[0] in DRY_GENERA]
    return pd.DataFrame(dict(site_number=c.site_number, y=c[dry].sum(axis=1) / c[sp].sum(axis=1)))


def samples(wl: np.ndarray) -> tuple[pd.DataFrame, np.ndarray]:
    nb = len(wl)
    c1 = [f"rfl1_band_{i + 1}" for i in range(nb)]
    rc = [f"rfl_band_{i + 1}" for i in range(nb)]
    site_split = pd.read_csv(REF / "benchmark_site_split.csv")
    s_of_site = dict(zip(site_split.site, site_split.split))
    s_of_area = dict(zip(site_split.sampling_area, site_split.split))
    a2site = dict(zip(site_split.sampling_area, site_split.site))
    parts = []

    def sunlit_share(d):
        sl = (d.drone_gv_sunlit + d.drone_dryland_shrub_sunlit + d.drone_npv_sunlit + d.drone_soil_sunlit
              + d.drone_rock_sunlit)
        return d.drone_dryland_shrub_sunlit / sl

    A = pd.read_parquet(DR / "drone_aop_spectra_2025.parquet")
    A = A[A.kind == "cell"].groupby(["key", "domain"])[c1].mean().reset_index()
    ca = pd.read_csv(DR / "drone_cells_2025.csv")
    ca = ca[ca.n_points.eq(25) & ~ca.stratum.isin(LOCKED_A)].merge(A, left_on="cell_id", right_on="key",
                                                                     suffixes=("_c", ""))
    parts.append(pd.DataFrame(dict(source="cells_A", id=ca.cell_id, domain=ca.domain, x=ca.x, y_utm=ca.y,
                                   group=ca.site, split=ca.site.map(s_of_site), y=sunlit_share(ca)))
                 .join(ca[c1].set_axis(rc, axis=1)))
    Dsp = pd.read_parquet(DR / "drone_dryland_spectra_2025.parquet").groupby(["key", "domain"])[c1].mean().reset_index()
    cd = pd.read_csv(DR / "drone_dryland_cells_2025.csv")
    cd = cd[cd.n_points.eq(25)].merge(Dsp, left_on="dry_id", right_on="key", suffixes=("_c", ""))
    parts.append(pd.DataFrame(dict(source="cells_D", id=cd.dry_id, domain=cd.domain, x=cd.x, y_utm=cd.y,
                                   group=cd.site, split=cd.split, y=sunlit_share(cd)))
                 .join(cd[c1].set_axis(rc, axis=1)))
    for year, f in ((2025, "site_extraction_spectra_2025 (1).csv"), (2026, "site_extraction_spectra_2026_06_29.csv")):
        s = pd.read_csv(Path("data/raw/ESS-DIVE-Spectra") / f,
                        usecols=["site_number", "domain", "sampling_area", "site_type", "x_utm", "y_utm"] + rc)
        if year == 2025:
            s = s[s.site_type == "Meadow"]
        npx = s.groupby("site_number").size()
        s = s[s.site_number.isin(npx[npx <= 6].index)]          # 1 m2 plots; drop large polygons
        P = s.groupby(["site_number", "domain"]).agg(
            area=("sampling_area", "first"), x=("x_utm", "mean"), y_utm=("y_utm", "mean"),
            **{b: (b, "mean") for b in rc}).reset_index().merge(field_dryland(year), on="site_number")
        if year == 2025:
            P["group"], P["split"] = P.area.map(a2site), P.area.map(s_of_area)
        else:
            b = pd.read_csv(REF / "benchmark_plots_2026_split.csv")[["site_number", "block", "split"]]
            P = P.merge(b, on="site_number")
            P["group"] = "blk_" + P.block
        parts.append(P.assign(source=f"plots{str(year)[2:]}", id=P.site_number.astype(str))[
            ["source", "id", "domain", "x", "y_utm", "group", "split", "y"] + rc])
    S = pd.concat(parts, ignore_index=True)
    S = S[S.y.notna() & S.split.notna()].reset_index(drop=True)
    X = S[rc].to_numpy(float)
    return S.drop(columns=rc), X


def terrain(S: pd.DataFrame) -> pd.DataFrame:
    """Elevation, slope (deg), northness, eastness from a 5 x 5 m DTM window per sample."""
    import rasterio
    from rasterio.windows import Window
    out = np.full((len(S), 4), np.nan)
    for dom, g in S.groupby("domain"):
        with rasterio.open("/vsicurl/" + DTM.format(d=dom, v=LIDAR_VERSION[dom])) as r:
            for i, x, y in zip(g.index, g.x, g.y_utm):
                row, col = r.index(x, y)
                a = r.read(1, window=Window(col - 2, row - 2, 5, 5), boundless=True, fill_value=np.nan)
                if not np.isfinite(a).all():
                    continue
                dzdy, dzdx = np.gradient(a, r.res[1], r.res[0])
                gx, gy = dzdx.mean(), -dzdy.mean()            # rows increase southward
                sl = np.degrees(np.arctan(np.hypot(gx, gy)))
                asp = np.arctan2(-gx, -gy)                    # downslope direction, 0 = north
                out[i] = [a[2, 2], sl, np.cos(asp), np.sin(asp)]
    return pd.DataFrame(out, columns=["elev", "slope", "northness", "eastness"], index=S.index)


def spectral_features(X: np.ndarray, wl: np.ndarray, mask: np.ndarray) -> pd.DataFrame:
    def b(nm):
        return X[:, int(np.argmin(np.abs(wl - nm)))]
    nd = lambda p, q: (p - q) / (p + q + 1e-9)  # noqa: E731
    Xm = X[:, mask]
    return pd.DataFrame(dict(
        log_bright=np.log(np.linalg.norm(Xm, axis=1) + 1e-9), ndvi=nd(b(860), b(660)),
        cai=0.5 * (b(2000) + b(2200)) - b(2100), ndli=nd(np.log(1 / b(1754)), np.log(1 / b(1680))),
        red_edge=(b(740) - b(700)) / 40, swir_1650_2200=b(1650) / b(2200), swir_2100_2200=b(2100) / b(2200),
        vis_nir=b(560) / b(860)))


class Model:
    def __init__(self, n_pc: int = 12, seed: int = 0):
        self.n_pc, self.seed = n_pc, seed

    def _shape(self, X):
        Xm = X[:, self.mask]
        return Xm / np.linalg.norm(Xm, axis=1, keepdims=True)

    def fit(self, X, F, y, wl, mask):
        from sklearn.decomposition import PCA
        from sklearn.ensemble import RandomForestRegressor
        self.wl, self.mask = wl, mask
        self.pca = PCA(self.n_pc, random_state=self.seed).fit(self._shape(X))
        Z = self._design(X, F)
        self.rf = RandomForestRegressor(n_estimators=600, min_samples_leaf=3, max_features=0.5,
                                        random_state=self.seed, n_jobs=-1).fit(Z, y)
        self.columns = list(Z.columns)
        return self

    def _design(self, X, F):
        P = pd.DataFrame(self.pca.transform(self._shape(X)), columns=[f"pc{i + 1}" for i in range(self.n_pc)],
                         index=F.index)
        return pd.concat([P, spectral_features(X, self.wl, self.mask).set_index(F.index), F], axis=1)

    def predict(self, X, F):
        return np.clip(self.rf.predict(self._design(X, F)), 0, 1)


def metrics(pred: np.ndarray, y: np.ndarray) -> dict:
    from scipy.stats import theilslopes
    pos, none = y > 0.2, y == 0
    return dict(n=len(y), bias=float(np.mean(pred - y)), mae=float(np.mean(np.abs(pred - y))),
                r=float(np.corrcoef(pred, y)[0, 1]), slope=float(theilslopes(pred, y)[0]),
                n_gt20=int(pos.sum()), detect_gt20=float((pred[pos] > 0.10).mean()) if pos.any() else np.nan,
                n_none=int(none.sum()), none_mean=float(pred[none].mean()) if none.any() else np.nan,
                none_gt010=float((pred[none] > 0.10).mean()) if none.any() else np.nan)


def load(a):
    wl = wavelengths()
    S, X = samples(wl)
    S = pd.concat([S, terrain(S)], axis=1)
    mask = band_mask(wl, LIB_RANGE) & ~fill_bands(X) & np.isfinite(X).all(0)
    ok = np.isfinite(X[:, mask]).all(1) & S[["elev", "slope"]].notna().all(1).to_numpy()
    if (~ok).any():
        logger.info("dropped %d samples with missing spectra or terrain", int((~ok).sum()))
    return wl, S[ok].reset_index(drop=True), X[ok], mask


UNMIX_FEATURES = ["u_gv", "u_npv", "u_soil", "u_shade", "svd_s", "svd_v", "svd_d"]


def unmix_features(S: pd.DataFrame, X: np.ndarray, wl: np.ndarray) -> pd.DataFrame:
    """Round-2 covariates: round-1 unmixing fractions (below-canopy settings, no dryland member) and local SVD
    fractions of each sample's mean spectrum."""
    import unmix_scorecard as U
    A = U.Unmixer(pd.read_csv(U.EM / "endmember_library_2025.csv", low_memory=False), wl, 100.0, False)
    n = len(X)
    F = A.run(X, S.domain.to_numpy(), np.zeros(n), np.zeros(n, bool))
    L = pd.read_csv("data/derived/experiments/E12/svd_local_ems_2025.csv")
    E = L[L.draw.eq("all")].set_index("em").loc[list("SVD"), [f"b{i + 1:03d}" for i in range(len(wl))]].to_numpy(float)
    m = band_mask(wl, LIB_RANGE) & np.isfinite(E).all(0)
    V, _ = U.svd_invert(E, np.nan_to_num(X), m)
    return pd.DataFrame(dict(u_gv=F.gv, u_npv=F.npv, u_soil=F.soil, u_shade=F.shade,
                             svd_s=V[:, 0], svd_v=V[:, 1], svd_d=V[:, 2]), index=S.index)


def train(a: argparse.Namespace) -> int:
    wl, S, X, mask = load(a)
    tf = ["elev", "slope", "northness", "eastness"] if not a.no_terrain else []
    if (a.unmix_features or a.tag) and not a.tag.startswith("_r"):
        raise SystemExit("experimental models need --tag _r<round>... so the frozen model is not overwritten")
    if a.unmix_features:
        S = pd.concat([S, unmix_features(S, X, wl)], axis=1)
        tf = tf + UNMIX_FEATURES
    logger.info("samples (dev / test): %s", S.groupby(["source", "split"]).size().unstack(fill_value=0).to_dict())
    d = S.split.eq("dev").to_numpy()
    Sd, Xd = S[d].reset_index(drop=True), X[d]
    pred = np.full(len(Sd), np.nan)
    for g in Sd.group.unique():
        te = Sd.group.eq(g).to_numpy()
        m = Model(a.n_pc, a.seed).fit(Xd[~te], Sd.loc[~te, tf], Sd.y[~te].to_numpy(), wl, mask)
        pred[te] = m.predict(Xd[te], Sd.loc[te, tf])
    Sd["pred"] = pred
    rows = [dict(source="all dev", **metrics(pred, Sd.y.to_numpy()))]
    for src, g in Sd.groupby("source"):
        rows.append(dict(source=src, **metrics(g.pred.to_numpy(), g.y.to_numpy())))
    R = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    logger.info("leave-one-group-out on dev (%d groups; terrain %s):\n%s", Sd.group.nunique(),
                "on" if tf else "off", R.round(3).to_string(index=False))
    final = Model(a.n_pc, a.seed).fit(Xd, Sd[tf], Sd.y.to_numpy(), wl, mask)
    imp = pd.Series(final.rf.feature_importances_, index=final.columns).sort_values(ascending=False)
    logger.info("top features: %s", imp.head(10).round(3).to_dict())
    OUT.mkdir(parents=True, exist_ok=True)
    tag = ("" if not a.no_terrain else "_noterrain") + a.tag
    with open(OUT / f"dryland_cover_rf{tag}.pkl", "wb") as f:
        pickle.dump(dict(model=final, terrain=tf), f)
    Sd.to_csv(OUT / f"dryland_cv_dev{tag}.csv", index=False)
    R.to_csv(OUT / f"dryland_cv_dev_metrics{tag}.csv", index=False)
    return 0


def score(a: argparse.Namespace) -> int:
    T = pd.read_csv(REF / "scorecard_thresholds.csv")
    t2 = T[T.objective.astype(str) == "2"]
    if t2.empty or not t2.frozen.astype(bool).all():
        raise SystemExit("locked dryland sets are scored only after the objective-2 thresholds are frozen")
    wl, S, X, mask = load(a)
    tag = "_noterrain" if a.no_terrain else ""
    with open(OUT / f"dryland_cover_rf{tag}.pkl", "rb") as f:
        M = pickle.load(f)
    t = S.split.eq("test").to_numpy()
    St = S[t].reset_index(drop=True)
    St["pred"] = M["model"].predict(X[t], St[M["terrain"]])
    rows = [dict(source="all test", **metrics(St.pred.to_numpy(), St.y.to_numpy()))]
    for src, g in St.groupby("source"):
        rows.append(dict(source=src, **metrics(g.pred.to_numpy(), g.y.to_numpy())))
    logger.info("LOCKED test:\n%s", pd.DataFrame(rows).round(3).to_string(index=False))
    St.to_csv(OUT / f"dryland_locked_test{tag}.csv", index=False)
    (OUT / f"dryland_locked_test_metrics{tag}.json").write_text(json.dumps(rows, indent=1))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cmd", choices=["train", "score"])
    p.add_argument("--n-pc", type=int, default=12)
    p.add_argument("--no-terrain", action="store_true")
    p.add_argument("--unmix-features", action="store_true", help="Add round-1 unmixing + local SVD fractions.")
    p.add_argument("--tag", default="", help="Suffix for output files (keeps the frozen model intact).")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
    return {"train": train, "score": score}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
