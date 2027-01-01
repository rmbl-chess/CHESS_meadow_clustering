#!/usr/bin/env python
"""
unmix_scorecard.py — score an endmember library against every objective at once
(docs/unmixing_plan.md, "Metrics, thresholds and benchmarks").

  --sets dev     (default) development sets only: tune on these.
  --sets locked  locked test sets; refused unless every threshold in
                 data/small_reference/scorecard_thresholds.csv is frozen.

Unmixing (the stage-5 design, prototype): per domain, bundle NNLS with an
implicit zero shade; members = the general bundle (stratum_only False), plus
the canopy members (stratum canopy: wood, wood_crown) where CHM >= 2 m, plus the
dryland_shrub row inside the dryland stratum (2025 class maps, classes whose
training plots average >= 10% dryland shrub). Fractions are shade-normalized
class sums: gv (dryland_shrub reported separately), npv, soil.
Derived: herbaceous GV = gv outside the dryland stratum where CHM < 0.5 m;
dead canopy = npv where CHM >= 2 m.

Benchmarks (ids as in the plan):
  obj1  B1 (2025 meadow plots; dev = the 11 dev sites, locked = the 7 test sites):
        plot-mean pixel fractions vs field grass + forb cover share of live + NPV
        + bare cover; plots with > 10% other woody cover are skipped.
        B3a / B3b drone cells (targeted = dev, random = locked): sunlit GV.
  obj2  B1 plots and drone dryland cells: dryland detection (> 20% field cover,
        predicted > 0.10) and false presence (0% field cover).
  obj3  B6 dead crowns (usable, conifers): crown-weighted mean dead share,
        recall at 0.3. B6n live tree crowns (2025 site extraction): false dead.
  obj4  B8 CRBU stable ground: 2018 (divided by the gain, 2018 library) vs 2025;
        median and p95 |delta| per fraction, bare and conifer.
  obj5  SVD (provisional EMs: library medians of soil_open+soil_bare, herb,
        water): misfit, fractions outside [-0.05, 1.05].
  guard Task C stratified pixels (dev only): NPV bias; pure-material recall.

Each run appends long-format rows to data/small_reference/unmix_scorecard_log.csv
(time, git commit, library, set, objective, metric, domain, n, value, target,
minimum, pass).

  python code/python/unmix_scorecard.py
  python code/python/unmix_scorecard.py --library data/derived/endmembers/endmember_library_2025.csv
"""

from __future__ import annotations

import argparse
import hashlib
import logging
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prune_endmember_candidates import LIB_RANGE, band_mask, fill_bands  # noqa: E402

logger = logging.getLogger("unmix_scorecard")

EM = Path("data/derived/endmembers")
DR = Path("data/derived/drone_review")
BM = Path("data/derived/benchmarks")
REF = Path("data/small_reference")
CHM = Path("/Users/ian/Library/CloudStorage/GoogleDrive-ibreckhe@gmail.com/My Drive/BreckheimerLab2025/"
           "Projects/CHESS/Data/AOP_mosaics/NEON_delivered")
CHM_FILES = {"ALMO": "CHESS25_ALMO_CHM_1m_v1.tif", "CRBU": "CHESS25_CRBU_CHM_1m_v2.tif",
             "UPTA": "CHESS25_UPTA_CHM_1m_v1.tif"}
SITE_SPECTRA = Path("data/raw/ESS-DIVE-Spectra/site_extraction_spectra_2025 (1).csv")
DRYLAND = {"Artemisia_tridentata", "Artemisia_cana", "Chrysothamnus", "Ericameria", "Purshia"}
WOODY = {"Amelanchier", "Arctostaphylos", "Dasiphora", "Juniperus", "Mahonia", "Populus", "Prunus", "Ribes",
         "Rosa", "Rubus", "Salix", "Sambucus", "Symphoricarpos", "Tetradymia", "Vaccinium",
         "Other_Deciduous_Shrub", "Opuntia", "Yucca"}
CANOPY_M, HERB_M = 2.0, 0.5
CLASSES = ("gv", "npv", "soil")
# Linear SWIR2 absorption depths, appended as weighted rows to the NNLS system so the fit has
# to honour the cellulose (NPV) and Al-OH clay (soil) features. Linear in reflectance, so
# linear mixing still holds. (shoulder_lo, centre, shoulder_hi) in nm.
FEATURES = {"cai": (2031, 2101, 2211), "clay": (2120, 2200, 2270)}


def feature_matrix(wl: np.ndarray) -> np.ndarray:
    """(n_features, n_bands) weights: depth = mean(shoulders) - centre."""
    W = np.zeros((len(FEATURES), len(wl)))
    for r, (lo, c, hi) in enumerate(FEATURES.values()):
        W[r, np.argmin(abs(wl - lo))] += 0.5
        W[r, np.argmin(abs(wl - hi))] += 0.5
        W[r, np.argmin(abs(wl - c))] -= 1.0
    return W


def snow_water(X: np.ndarray, wl: np.ndarray) -> np.ndarray:
    """Snow (NDSI > 0.4) or open water (NDWI > 0): not GV / NPV / soil, so not stable ground."""
    b = {w: int(np.argmin(abs(wl - w))) for w in (560, 860, 1650)}
    g, n, s = X[:, b[560]], X[:, b[860]], X[:, b[1650]]
    with np.errstate(divide="ignore", invalid="ignore"):
        return ((g - s) / (g + s) > 0.4) | ((g - n) / (g + n) > 0)


# ---------------------------------------------------------------- unmixing

class Unmixer:
    def __init__(self, lib: pd.DataFrame, wl: np.ndarray, feat_w: float = 0.0, feat_canopy: bool = True):
        self.bc = [f"b{i + 1:03d}" for i in range(len(wl))]
        self.F = feature_matrix(wl) * feat_w if feat_w > 0 else None
        self.feat_canopy = feat_canopy          # False: feature rows only below canopy (CHM < CANOPY_M)
        lib = lib[lib["class"].isin(CLASSES)].copy()
        lib["stratum"] = lib.get("stratum", pd.Series("", index=lib.index)).fillna("")
        lib.loc[lib.subclass.eq("dryland_shrub"), "stratum"] = "dryland_shrub"
        self.lib = lib
        E = lib[self.bc].to_numpy(float)
        self.mask = band_mask(wl, LIB_RANGE) & np.isfinite(E).all(0) & ~fill_bands(E)   # NEON fill: -0.01
        self.cache = {}

    def members(self, dom: str, canopy: bool, dryland: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        k = (dom, canopy, dryland)
        if k not in self.cache:
            L = self.lib[self.lib.domain.isin([dom, "all"])]
            use = L.stratum.eq("") | (canopy & L.stratum.eq("canopy")) | (dryland & L.stratum.eq("dryland_shrub"))
            L = L[use]
            E = L[self.bc].to_numpy(float)
            A = E.T[self.mask]
            if self.F is not None and (self.feat_canopy or not canopy):
                A = np.vstack([A, self.F @ np.nan_to_num(E.T)])
            self.cache[k] = (A, L["class"].to_numpy(), L.subclass.eq("dryland_shrub").to_numpy(),
                             L.stratum.eq("canopy").to_numpy())
        return self.cache[k]

    def run(self, X: np.ndarray, dom: np.ndarray, chm: np.ndarray, dry: np.ndarray) -> pd.DataFrame:
        out = np.full((len(X), 7), np.nan)
        Xm = X[:, self.mask]
        nm = Xm.shape[1]
        if self.F is not None:
            Xm = np.hstack([Xm, np.nan_to_num(X) @ self.F.T])
        for i in range(len(X)):
            if not np.isfinite(Xm[i]).all():
                continue
            A, cl, ds, cs = self.members(dom[i], bool(chm[i] >= CANOPY_M), bool(dry[i]))
            x = Xm[i, :A.shape[0]]                 # drops the feature rows where the members have none
            w, _ = nnls(A, x)
            r = np.linalg.norm(A[:nm] @ w - x[:nm])
            t = w.sum()
            if t <= 0:
                continue
            out[i] = [w[(cl == "gv") & ~ds].sum() / t, w[ds].sum() / t, w[cl == "npv"].sum() / t,
                      w[cl == "soil"].sum() / t, 1 - t, r / np.sqrt(nm), w[(cl == "npv") & cs].sum() / t]
        return pd.DataFrame(out, columns=["gv", "dryland", "npv", "soil", "shade", "rmse", "npv_canopy"])


def chm_at(dom: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    import rasterio
    out = np.full(len(x), np.nan)
    for d in np.unique(dom):
        k = dom == d
        with rasterio.open(CHM / CHM_FILES[d]) as r:
            v = np.array([s[0] for s in r.sample(zip(x[k], y[k]))], float)
            v[(v < -1) | (v > 80)] = np.nan
        out[k] = v
    return out


def dryland_at(dom: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    import build_drone_review as B
    ds = B.dryland_classes()
    out = np.zeros(len(x), bool)
    for d in np.unique(dom):
        k = dom == d
        out[k] = np.isin(B.map_class(d, x[k], y[k]), list(ds))
    return out


# ---------------------------------------------------------------- metrics

def stats(pred: pd.Series, truth: pd.Series) -> dict:
    ok = pred.notna() & truth.notna()
    p, t = pred[ok].to_numpy(float), truth[ok].to_numpy(float)
    if len(p) < 3:
        return dict(n=len(p))
    from scipy.stats import theilslopes
    return dict(n=len(p), bias=float(np.mean(p - t)), mae=float(np.mean(np.abs(p - t))),
                r=float(np.corrcoef(p, t)[0, 1]) if np.std(p) > 0 and np.std(t) > 0 else np.nan,
                slope=float(theilslopes(p, t)[0]) if np.std(t) > 0 else np.nan)


class Log:
    def __init__(self, a):
        self.rows, self.a = [], a

    def add(self, obj: str, metric: str, value, domain: str = "all", n=None):
        self.rows.append(dict(objective=obj, metric=metric, domain=domain, n=n,
                              value=None if value is None or (isinstance(value, float) and np.isnan(value))
                              else round(float(value), 4)))

    def addstats(self, obj: str, prefix: str, s: dict, domain: str = "all"):
        for k in ("bias", "mae", "r", "slope"):
            if k in s:
                self.add(obj, f"{prefix}_{k}", s[k], domain, s["n"])


# ---------------------------------------------------------------- benchmarks

def plot_truth(year: int = 2025) -> pd.DataFrame:
    c = pd.read_csv("data/derived/cover_combined.csv")
    c = c[c.Year == year]
    sp = [x for x in c.columns if x.endswith("_cover")]
    name = {x: x[:-6] for x in sp}
    gen = {x: name[x].split("_")[0] for x in sp}
    dry = [x for x in sp if name[x] in DRYLAND or gen[x] in DRYLAND]
    woody = [x for x in sp if (gen[x] in WOODY or name[x] in WOODY) and x not in dry]
    nonveg = [x for x in ("NPV_cover", "Bare_cover", "Other_Moss_Lichen_cover") if x in sp]
    herb = [x for x in sp if x not in dry + woody + nonveg and gen[x] != "Artemisia"
            or name[x] in ("Artemisia_frigida", "Artemisia_dracunculus", "Artemisia_campestris")]
    tot = c[sp].sum(axis=1)
    get = lambda k: c[k] / tot if k in c else 0.0  # noqa: E731
    return pd.DataFrame(dict(site_number=c.site_number, herb=c[herb].sum(axis=1) / tot,
                             dryland=c[dry].sum(axis=1) / tot, woody=c[woody].sum(axis=1) / tot,
                             npv=get("NPV_cover"), bare=get("Bare_cover")))


PLOT_FILES = {2023: "site_extraction_spectra_2023.csv", 2025: "site_extraction_spectra_2025 (1).csv",
              2026: "site_extraction_spectra_2026_06_29.csv"}


def plot_split(d: pd.DataFrame, year: int) -> pd.Series:
    """2025: by site (benchmark_site_split); 2023: all locked (B2); 2026: by 500 m block."""
    if year == 2025:
        sites = pd.read_csv(REF / "benchmark_site_split.csv")
        return d.sampling_area.map(dict(zip(sites.sampling_area, sites.split)))
    if year == 2023:
        return pd.Series("test", index=d.index)
    b = pd.read_csv(REF / "benchmark_plots_2026_split.csv")
    return d.site_number.map(dict(zip(b.site_number, b.split)))


def dryland_plot_cover(split: str) -> dict:
    """Supervised dryland cover per dev plot, keyed (year, site_number): leave-one-group-out predictions."""
    S = pd.read_csv("data/derived/dryland_model/dryland_cv_dev.csv")
    S = S[S.source.isin(["plots25", "plots26"])]
    return {(2000 + int(src[-2:]), int(float(i))): p for src, i, p in zip(S.source, S.id, S.pred)}


def load_dryland_model() -> dict:
    """The frozen dryland model; it was pickled from the script, so Model is looked up on __main__."""
    import pickle

    import dryland_cover_model as DM
    setattr(sys.modules["__main__"], "Model", DM.Model)
    with open(Path("data/derived/dryland_model/dryland_cover_rf.pkl"), "rb") as f:
        return pickle.load(f)


def dryland_plot_predict(m: pd.DataFrame, rc: list[str]) -> dict:
    """Locked: the frozen dryland model on plot-mean spectra (as its plot samples are built), any year."""
    import dryland_cover_model as DM
    P = m.groupby(["site_number", "domain"]).agg(x=("x_utm", "mean"), y_utm=("y_utm", "mean"),
                                                 **{b: (b, "mean") for b in rc}).reset_index()
    T = DM.terrain(P)
    M = load_dryland_model()
    X = P[rc].to_numpy(float)
    ok = np.isfinite(X[:, M["model"].mask]).all(1) & T.notna().all(1).to_numpy()
    pred = np.full(len(P), np.nan)
    pred[ok] = M["model"].predict(X[ok], T[ok][M["terrain"]])
    return dict(zip(P.site_number.astype(int), pred))


def score_plots(U, wl, a, log: Log, split: str):
    rc = [f"rfl_band_{i + 1}" for i in range(len(wl))]
    allP = []
    if a.herb_dry == "model":                  # round 1, E11: herb = GV - c * D instead of the class-map stratum
        Dp = dryland_plot_cover(split) if split == "dev" else {}
        c_dry = pd.read_csv(a.dry_coef).c_dryland.iloc[0]
    for year, f in PLOT_FILES.items():
        d = pd.read_csv(Path("data/raw/ESS-DIVE-Spectra") / f,
                        usecols=["site_number", "domain", "sampling_area", "site_type", "x_utm", "y_utm"] + rc)
        if year == 2025:
            d = d[d.site_type == "Meadow"]
        npx = d.groupby("site_number").size()
        d = d[d.site_number.isin(npx[npx <= 6].index) | (year == 2025)]   # 1 m2 plots; 2025 footprints kept
        d["split"] = plot_split(d, year)
        m = d[d.split == split].reset_index(drop=True)
        if m.empty:
            continue
        if a.herb_dry == "model" and split != "dev":
            Dp.update({(year, k): v for k, v in dryland_plot_predict(m, rc).items()})
        chm = chm_at(m.domain.to_numpy(), m.x_utm.to_numpy(), m.y_utm.to_numpy())
        if a.herb_dry == "model":
            dry = np.zeros(len(m), bool)
        else:
            dry = dryland_at(m.domain.to_numpy(), m.x_utm.to_numpy(), m.y_utm.to_numpy())
        F = U.run(m[rc].to_numpy(float), m.domain.to_numpy(), chm, dry)
        m = pd.concat([m[["site_number", "domain"]], F, pd.Series(dry, name="dry_stratum"),
                       pd.Series(chm, name="chm")], axis=1)
        m["herb"] = np.where(~m.dry_stratum & (m.chm < HERB_M), m.gv, np.nan)
        if a.herb_dry == "model":
            D = m.site_number.map(lambda k: Dp.get((year, int(k)), np.nan))
            D = D.where(D.isna() | (D >= a.dry_min), 0.0)           # below the detection level: absent
            m["herb"] = np.clip(m.herb - c_dry * D, 0, None)
            m.loc[D.isna(), "herb"] = np.nan
        P = m.groupby(["site_number", "domain"]).agg(gv=("gv", "mean"), herb=("herb", "mean"),
                                                    dryland=("dryland", "mean"), npv=("npv", "mean"),
                                                    soil=("soil", "mean")).reset_index()
        P = P.merge(plot_truth(year).rename(columns=lambda c: c if c == "site_number" else "t_" + c),
                    on="site_number").assign(year=year)
        logger.info("plots %d (%s): %d plots, %d pixels", year, split, len(P), len(m))
        H = P[P.t_woody <= 0.10]
        log.addstats("1", f"plots{year % 100}_herb", stats(H.herb, H.t_herb))
        hi, none = P[P.t_dryland > 0.20], P[P.t_dryland == 0]        # unmixing dryland: diagnostic only
        log.add("2", f"unmix_plots{year % 100}_detect_gt20", (hi.dryland > 0.10).mean() if len(hi) else np.nan,
                n=len(hi))
        log.add("2", f"unmix_plots{year % 100}_none_gt010", (none.dryland > 0.10).mean() if len(none) else np.nan,
                n=len(none))
        allP.append(P)
    P = pd.concat(allP, ignore_index=True)
    H = P[P.t_woody <= 0.10]
    log.addstats("1", "plots_herb", stats(H.herb, H.t_herb))                # pooled: thresholds apply here
    for dom, g in H.groupby("domain"):
        log.addstats("1", "plots_herb", stats(g.herb, g.t_herb), dom)
    log.addstats("guard", "plots_npv", stats(P.npv, P.t_npv))
    return P


def score_dryland_model(log: Log, a, split: str):
    """Objective 2: the supervised dryland cover model (dryland_cover_model.py). dev = its
    leave-one-group-out predictions; locked = the frozen model on the test samples."""
    D = Path("data/derived/dryland_model")
    if split == "dev":
        S = pd.read_csv(D / "dryland_cv_dev.csv")
    else:
        import argparse as _ap

        import dryland_cover_model as DM
        wl, S, X, mask = DM.load(_ap.Namespace())
        M = load_dryland_model()
        t = S.split.eq("test").to_numpy()
        S = S[t].reset_index(drop=True)
        S["pred"] = M["model"].predict(X[t], S[M["terrain"]])
    from scipy.stats import theilslopes
    s = stats(S.pred, S.y)
    log.addstats("2", "drymodel_sample", s)
    pos, none = S[S.y > 0.2], S[S.y == 0]
    log.add("2", "drymodel_detect_gt20", (pos.pred > 0.10).mean(), n=len(pos))
    log.add("2", "drymodel_none_gt010", (none.pred > 0.10).mean(), n=len(none))
    G = S.groupby("group").agg(n=("y", "size"), y=("y", "mean"), p=("pred", "mean"))
    G = G[G.n >= 4]
    if len(G) >= 3:
        log.add("2", "drymodel_group_r", np.corrcoef(G.p, G.y)[0, 1], n=len(G))
        log.add("2", "drymodel_group_slope", theilslopes(G.p, G.y)[0], n=len(G))
        log.add("2", "drymodel_group_mae", (G.p - G.y).abs().mean(), n=len(G))
    for src, g in S.groupby("source"):
        log.addstats("2", f"drymodel_{src}", stats(g.pred, g.y))


def score_cells(U, wl, a, log: Log, split: str):
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    sp = pd.read_parquet(DR / "drone_aop_spectra_2025.parquet")
    sp = sp[sp.kind == "cell"]
    c = pd.read_csv(DR / "drone_cells_2025.csv")
    c = c[c.n_points.eq(25)]
    c = c[c.stratum.eq("random")] if split == "locked" else c[~c.stratum.isin(["random", "dryland_chm"])]
    sp = sp[sp.key.isin(c.cell_id)].reset_index(drop=True)
    chm = chm_at(sp.domain.to_numpy(), sp.x.to_numpy(), sp.y.to_numpy())
    dry = dryland_at(sp.domain.to_numpy(), sp.x.to_numpy(), sp.y.to_numpy())
    F = U.run(sp[cols].to_numpy(float), sp.domain.to_numpy(), chm, dry)
    F["key"], F["domain"] = sp.key, sp.domain
    G = F.groupby(["key", "domain"])[["gv", "dryland", "npv", "soil"]].mean().reset_index()
    G = G.merge(c, left_on="key", right_on="cell_id", suffixes=("", "_c"))
    sl = (G.drone_gv_sunlit + G.drone_dryland_shrub_sunlit + G.drone_npv_sunlit + G.drone_soil_sunlit
          + G.drone_rock_sunlit)
    nd = G.stratum.ne("dryland_chm") & ~G.stratum.str.startswith("dryland")
    log.addstats("1", "cells_gv", stats((G.gv + G.dryland)[nd], (G.drone_gv_sunlit / sl)[nd]))
    log.addstats("guard", "cells_npv", stats(G.npv[nd], (G.drone_npv_sunlit / sl)[nd]))
    log.addstats("guard", "cells_soil", stats(G.soil[nd], ((G.drone_soil_sunlit + G.drone_rock_sunlit) / sl)[nd]))
    dc = G[G.stratum.str.startswith("dryland")]
    if len(dc):
        log.addstats("2", "cells_dryland", stats(dc.dryland, dc.drone_dryland_shrub_sunlit / sl[dc.index]))
    logger.info("drone cells (%s): %d", split, len(G))


def score_crowns(U, wl, a, log: Log, split: str):
    dead = "npv_canopy" if a.dead == "canopy_npv" else "npv"
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    d = pd.read_parquet(BM / "dead_crown_pixels_2025.parquet")
    d = d[d.usable_crown & d.split.eq(split) & d.species.ne("POTR")].reset_index(drop=True)
    chm = chm_at(d.domain.to_numpy(), d.x_utm.to_numpy(), d.y_utm.to_numpy())
    F = U.run(d[cols].to_numpy(float), d.domain.to_numpy(), np.maximum(chm, CANOPY_M),
              np.zeros(len(d), bool))
    d = pd.concat([d[["domain", "site", "crown_fid", "species", "cover"]], F], axis=1)
    cw = d.groupby(["domain", "site", "crown_fid", "species"]).apply(
        lambda g: np.average(g[dead], weights=g.cover), include_groups=False).rename("dead").reset_index()
    log.add("3", "crowns_recall_dead_ge03", (cw.dead >= 0.3).mean(), n=len(cw))
    log.add("3", "crowns_mean_dead", cw.dead.mean(), n=len(cw))
    for sp, g in cw.groupby("species"):
        log.add("3", "crowns_recall_dead_ge03", (g.dead >= 0.3).mean(), f"species:{sp}", len(g))
    for dom, g in cw.groupby("domain"):
        log.add("3", "crowns_recall_dead_ge03", (g.dead >= 0.3).mean(), dom, len(g))
    # live tree crowns
    rc = [f"rfl_band_{i + 1}" for i in range(len(wl))]
    t = pd.read_csv(SITE_SPECTRA, usecols=["site_number", "domain", "sampling_area", "site_type", "x_utm",
                                           "y_utm"] + rc)
    sites = pd.read_csv(REF / "benchmark_site_split.csv")
    t = t[(t.site_type == "Tree") & t.sampling_area.map(dict(zip(sites.sampling_area, sites.split))).eq(split)]
    t = t.reset_index(drop=True)
    chm = chm_at(t.domain.to_numpy(), t.x_utm.to_numpy(), t.y_utm.to_numpy())
    F = U.run(t[rc].to_numpy(float), t.domain.to_numpy(), chm, np.zeros(len(t), bool))
    t = pd.concat([t[["site_number", "domain"]], F, pd.Series(chm, name="chm")], axis=1)
    t = t[t.chm >= CANOPY_M]
    lc = t.groupby("site_number")[dead].mean()
    log.add("3", "live_crowns_mean_dead", lc.mean(), n=len(lc))
    log.add("3", "live_pixels_share_dead_gt03", (t[dead] > 0.3).mean(), n=len(t))
    logger.info("crowns (%s): %d dead (conifer, usable), %d live crowns", split, len(cw), len(lc))


def score_stable(log: Log, wl, a, split: str):
    S = pd.read_parquet(BM / "stable_ground_CRBU.parquet")
    S = S[S.split.eq("test" if split == "locked" else "dev")].reset_index(drop=True)
    nb = len(wl)
    g = pd.read_csv(EM / "endmember_gain_CRBU_2018.csv").sort_values("band_number").gain.to_numpy(float)
    if len(g) != nb:
        raise SystemExit(f"gain has {len(g)} bands, expected {nb}")
    X25 = S[[f"s25_{i + 1}" for i in range(nb)]].to_numpy(float, copy=True)
    X18 = S[[f"s18_{i + 1}" for i in range(nb)]].to_numpy(float, copy=True) / g
    sw = snow_water(X25, wl) | snow_water(X18, wl)
    logger.info("stable ground: %d of %d pixels snow / water in a year, dropped", sw.sum(), len(S))
    S, X25, X18 = S[~sw].reset_index(drop=True), X25[~sw], X18[~sw]
    dom = np.full(len(S), "CRBU")
    chm = np.where(S.kind.eq("conifer"), 10.0, 0.0)
    dry = np.zeros(len(S), bool)
    U25 = Unmixer(pd.read_csv(a.library, low_memory=False), wl, a.feat_w, a.feat_canopy)
    U18 = U25 if a.lib18 == "same" else Unmixer(pd.read_csv(a.library_2018, low_memory=False), wl, a.feat_w, a.feat_canopy)
    F25, F18 = U25.run(X25, dom, chm, dry), U18.run(X18, dom, chm, dry)
    for kind in ("bare", "conifer"):
        k = S.kind.eq(kind).to_numpy()
        for c in ("gv", "npv", "soil"):
            dlt = (F18[c] - F25[c])[k].dropna()
            log.add("4", f"stable_{kind}_{c}_median_delta", dlt.median(), "CRBU", len(dlt))
            log.add("4", f"stable_{kind}_{c}_mean_delta", dlt.mean(), "CRBU", len(dlt))
            log.add("4", f"stable_{kind}_{c}_p95_abs_delta", dlt.abs().quantile(0.95), "CRBU", len(dlt))
    logger.info("stable ground (%s): %s", split, S.kind.value_counts().to_dict())
    score_stable_support(log, wl, a, S, g, U25, U18)
    # known change: 2025 dead crowns (CRBU), most of them live in 2018
    k = S.kind.eq("conifer").to_numpy()
    dead = "npv_canopy" if a.dead == "canopy_npv" else "npv"
    mdc = (F18[dead] - F25[dead])[k].abs().quantile(0.95)
    d25 = pd.read_parquet(BM / "dead_crown_pixels_2025.parquet")
    d25 = d25[(d25.domain == "CRBU") & d25.usable_crown & d25.species.ne("POTR")
              & d25.split.eq("test" if split == "locked" else "dev")]
    d18 = pd.read_parquet(BM / "dead_crown_pixels_2018_CRBU.parquet").set_index("point_id")
    d25 = d25[d25.point_id.isin(d18.index)].reset_index(drop=True)
    c1 = [f"rfl1_band_{i + 1}" for i in range(nb)]
    Y25 = d25[c1].to_numpy(float)
    Y18 = d18.loc[d25.point_id, c1].to_numpy(float) / g
    ones = np.full(len(d25), 10.0)
    G25 = U25.run(Y25, np.full(len(d25), "CRBU"), ones, np.zeros(len(d25), bool))
    G18 = U18.run(Y18, np.full(len(d25), "CRBU"), ones, np.zeros(len(d25), bool))
    d25["dd"] = (G25[dead] - G18[dead]).to_numpy()
    cw = d25.groupby(["site", "crown_fid"]).apply(lambda q: np.average(q.dd, weights=q.cover),
                                                   include_groups=False)
    log.add("4", "known_change_crowns_dead_increase_gt_mdc", (cw > mdc).mean(), "CRBU", len(cw))
    log.add("4", "known_change_crowns_no_decrease", (cw >= -mdc).mean(), "CRBU", len(cw))
    log.add("4", "known_change_mdc_used", mdc, "CRBU", int(k.sum()))


def svd_invert(E: np.ndarray, X: np.ndarray, mask: np.ndarray, w: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """Unit-sum least squares (signed, not clipped): fractions and RMS misfit."""
    A = np.vstack([E[:, mask].T, np.full((1, len(E)), w)])
    B = np.hstack([X[:, mask], np.full((len(X), 1), w)])
    F = np.linalg.lstsq(A, B.T, rcond=None)[0].T
    return F, np.sqrt(((X[:, mask] - F @ E[:, mask]) ** 2).mean(1))


def score_stable_support(log: Log, wl, a, S: pd.DataFrame, g: np.ndarray, U25, U18):
    """Change at explicit supports from the 9 raw 1 m pixels per stable point (build_benchmarks stable9):
    1 m = the centre pixel; 3x3 = mean of the nine unmixed 1 m fractions (user request 2026-12-31). The legacy
    metrics above mix supports (bare: unmixed 3 x 3 mean spectra; conifer: single pixels)."""
    fs = {y: sorted((BM / f"stable_ground_CRBU_3x3_{y}").glob("part*.parquet")) for y in (2018, 2025)}
    if not fs[2018] or not fs[2025]:
        logger.info("no 3x3 stable-ground extraction; support metrics skipped")
        return
    nb = len(wl)
    bc = [f"b{i + 1}" for i in range(nb)]
    P = {y: pd.concat([pd.read_parquet(f) for f in fs[y]]).set_index(["point_id", "pix"]) for y in fs}
    ids = [p for p in S.point_id if (p, 4) in P[2025].index and (p, 4) in P[2018].index]
    idx = pd.MultiIndex.from_product([ids, range(9)], names=["point_id", "pix"])
    X25 = P[2025].reindex(idx)[bc].to_numpy(float)
    X18 = P[2018].reindex(idx)[bc].to_numpy(float) / g
    kind = S.set_index("point_id").loc[ids, "kind"].to_numpy().repeat(9)
    n = len(X25)
    chm = np.where(kind == "conifer", 10.0, 0.0)
    F25 = U25.run(X25, np.full(n, "CRBU"), chm, np.zeros(n, bool))
    F18 = U18.run(X18, np.full(n, "CRBU"), chm, np.zeros(n, bool))
    dead = "npv_canopy" if a.dead == "canopy_npv" else "npv"
    D = (F18[["gv", "npv", "soil", dead]] - F25[["gv", "npv", "soil", dead]]).assign(
        point_id=np.repeat(ids, 9), pix=np.tile(np.arange(9), len(ids)), kind=kind)
    D = D.loc[:, ~D.columns.duplicated()]
    for k in ("bare", "conifer"):
        q = D[D.kind == k]
        for c in ("gv", "npv", "soil"):
            one = q[q.pix == 4][c].dropna()
            blk = q.groupby("point_id")[c].mean().dropna()
            log.add("4", f"stable_{k}_{c}_p95_abs_delta_1m", one.abs().quantile(0.95), "CRBU", len(one))
            log.add("4", f"stable_{k}_{c}_p95_abs_delta_3x3", blk.abs().quantile(0.95), "CRBU", len(blk))
            log.add("4", f"stable_{k}_{c}_mean_delta_3x3", blk.mean(), "CRBU", len(blk))
    # SMR residual: cross-year residual difference vs the within-year difference to the adjacent pixel
    f = Path("data/derived/experiments/E12/svd_local_ems_2025.csv")
    if f.exists():
        L = pd.read_csv(f)
        E = L[L.draw.eq("all")].set_index("em").loc[list("SVD"), [f"b{i + 1:03d}" for i in range(nb)]].to_numpy(float)
        m = band_mask(wl, LIB_RANGE) & np.isfinite(E).all(0)

        def resid(X):
            F, _ = svd_invert(E, np.nan_to_num(X), m)
            return X[:, m] - F @ E[:, m]
        bare = kind[::9] == "bare"
        c25, c18 = X25[4::9][bare], X18[4::9][bare]
        e25 = X25[5::9][bare]                                   # the pixel east of the centre, same flight
        ok = np.isfinite(c25[:, m]).all(1) & np.isfinite(c18[:, m]).all(1) & np.isfinite(e25[:, m]).all(1)
        r25 = resid(c25[ok])
        ry = np.linalg.norm(resid(c18[ok]) - r25, axis=1)
        rn = np.linalg.norm(resid(e25[ok]) - r25, axis=1)
        log.add("5", "svd_residual_bare_crossyear_le_neighbour_share", (ry <= rn).mean(), "CRBU", int(ok.sum()))
        log.add("5", "svd_residual_bare_crossyear_over_neighbour_median", np.median(ry) / np.median(rn), "CRBU",
                int(ok.sum()))


def score_svd(log: Log, wl, a, lib: pd.DataFrame):
    """SVD on the dev drone substrate pixels: provisional (library-median) EMs, and local apex EMs if built."""
    bc = [f"b{i + 1:03d}" for i in range(len(wl))]
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    med = lambda subs: np.median(lib[lib.subclass.isin(subs)][bc].to_numpy(float), axis=0)  # noqa: E731
    E = np.array([med(["soil_open", "soil_bare"]), med(["herb"]), med(["water"])])
    X = pd.read_parquet(DR / "drone_substrate_spectra_2025.parquet")[cols].to_numpy(float)
    mask = band_mask(wl, LIB_RANGE) & np.isfinite(E).all(0) & np.isfinite(X).all(0)
    F, rms = svd_invert(E, X, mask)
    log.add("5", "svd_provisional_misfit_median", np.median(rms), n=len(rms))
    log.add("5", "svd_provisional_share_misfit_lt003", (rms < 0.03).mean(), n=len(rms))
    log.add("5", "svd_provisional_share_out_of_range", ((F < -0.05) | (F > 1.05)).any(1).mean(), n=len(F))
    f = Path("data/derived/experiments/E12/svd_local_ems_2025.csv")
    if not f.exists():
        return
    L = pd.read_csv(f)
    Eall = L[L.draw.eq("all")].set_index("em").loc[list("SVD"), bc].to_numpy(float)
    m2 = mask & np.isfinite(Eall).all(0)
    F, rms = svd_invert(Eall, X, m2)
    log.add("5", "svd_local_misfit_median", np.median(rms), n=len(rms))
    log.add("5", "svd_local_share_misfit_lt003", (rms < 0.03).mean(), n=len(rms))
    log.add("5", "svd_local_share_out_of_range", ((F < -0.05) | (F > 1.05)).any(1).mean(), n=len(F))
    rs = []
    for d, g in L[L.draw.ne("all")].groupby("draw"):           # EM sensitivity (Small & Sousa 2024)
        Fb, _ = svd_invert(g.set_index("em").loc[list("SVD"), bc].to_numpy(float), X, m2)
        rs.append(min(np.corrcoef(F[:, k], Fb[:, k])[0, 1] for k in range(3)))
    if rs:
        log.add("5", "svd_local_em_sensitivity_min_r", min(rs), n=len(rs))


def score_taskc(U, wl, log: Log):
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    sp = pd.read_parquet(DR / "drone_substrate_spectra_2025.parquet")
    c = pd.read_csv(DR / "drone_substrate_2025.csv")
    c = c[c.n_points == 16]
    sl = 1 - c.drone_shadow - c.drone_other
    c = c.assign(t_npv=(c.drone_litter + c.drone_wood) / sl, t_soil=(c.drone_soil + c.drone_rock + c.drone_lichen) / sl,
                 soil_s=c.drone_soil / sl, rock_s=c.drone_rock / sl)
    c = c.merge(sp[["key"] + cols], left_on="sub_id", right_on="key").reset_index(drop=True)
    W = feature_matrix(wl)[0]
    cai = np.nan_to_num(c[cols].to_numpy(float)) @ W
    chm = chm_at(c.domain.to_numpy(), c.x.to_numpy(), c.y.to_numpy())
    dry = dryland_at(c.domain.to_numpy(), c.x.to_numpy(), c.y.to_numpy())
    F = U.run(c[cols].to_numpy(float), c.domain.to_numpy(), chm, dry)
    c = pd.concat([c.drop(columns=cols), F], axis=1)
    s = c[~c.stratum.str.startswith("cand")]
    log.addstats("guard", "taskc_npv", stats(s.npv, s.t_npv))
    pure = np.select([c.t_npv >= 0.8, c.soil_s >= 0.8, c.rock_s >= 0.8], ["npv", "soil", "rock"], "")
    # Rock cells whose AOP spectrum carries a cellulose feature are lichen-covered rock (user decision
    # 2026-12-31): CAI above the midpoint between the rock members' maximum and the lichen_rock members' minimum.
    bc = [f"b{i + 1:03d}" for i in range(len(wl))]
    L = U.lib
    cai_cut = (np.nanmax(np.nan_to_num(L[L.subclass.eq("rock")][bc].to_numpy(float)) @ W)
               + np.nanmin(np.nan_to_num(L[L.subclass.eq("lichen_rock")][bc].to_numpy(float)) @ W)) / 2
    pure = np.where((pure == "rock") & (cai > cai_cut), "lichen_rock", pure)
    log.add("guard", "taskc_rock_cai_cut", cai_cut)
    c[pure == "lichen_rock"][["sub_id", "domain", "site"]].assign(cai=cai[pure == "lichen_rock"]).to_csv(
        REF / "taskc_lichen_covered_rock.csv", index=False)
    for k, col in (("npv", "npv"), ("soil", "soil"), ("rock", "soil"), ("lichen_rock", "soil")):
        m = pure == k
        log.add("guard", f"pure_{k}_own_class_share", c[col][m].mean(), n=int(m.sum()))


# ---------------------------------------------------------------- main

def thresholds() -> pd.DataFrame:
    f = REF / "scorecard_thresholds.csv"
    return pd.read_csv(f) if f.exists() else pd.DataFrame(columns=["metric", "domain", "target", "minimum",
                                                                   "direction", "frozen"])


def judge(row, T: pd.DataFrame):
    t = T[(T.metric == row.metric) & (T.domain.fillna("all") == row.domain)]
    if t.empty or row.value is None or pd.isna(row.value):
        return pd.Series([np.nan, np.nan, ""])
    t = t.iloc[0]
    if t.direction == "range":                               # minimum written "lo;hi"
        lo, hi = (float(v) for v in str(t.minimum).split(";"))
        ok = lo <= row.value <= hi
    elif t.direction == "abs_le":
        ok = abs(row.value) <= float(t.minimum)
    elif t.direction == "le":
        ok = row.value <= float(t.minimum)
    else:
        ok = row.value >= float(t.minimum)
    return pd.Series([t.target, t.minimum, "pass" if ok else "FAIL"])


def run(a: argparse.Namespace) -> int:
    T = thresholds()
    if a.sets == "locked" and (T.empty or not T.frozen.astype(bool).all()):
        raise SystemExit("locked sets are scored only after scorecard_thresholds.csv is frozen")
    wl = pd.read_csv(EM / "endmember_spectra_2025_wavelengths.csv").wavelength_nm.to_numpy()
    lib = pd.read_csv(a.library, low_memory=False)
    U = Unmixer(lib, wl, a.feat_w, a.feat_canopy)
    log = Log(a)
    split = "test" if a.sets == "locked" else "dev"
    t0 = time.time()
    score_plots(U, wl, a, log, split)
    score_cells(U, wl, a, log, "locked" if a.sets == "locked" else "dev")
    score_crowns(U, wl, a, log, split)
    score_stable(log, wl, a, a.sets)
    score_dryland_model(log, a, split)
    if a.sets == "dev":
        score_svd(log, wl, a, lib)
        score_taskc(U, wl, log)
    R = pd.DataFrame(log.rows)
    R[["target", "minimum", "pass"]] = R.apply(judge, axis=1, T=T)
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "code/python"], capture_output=True, text=True).stdout
    R.insert(0, "time", time.strftime("%Y-%m-%dT%H:%M"))
    R.insert(1, "commit", commit + ("+dirty" if dirty.strip() else ""))
    R.insert(2, "library", f"{a.library.name}:{hashlib.md5(a.library.read_bytes()).hexdigest()[:8]}")
    R.insert(3, "set", a.sets)
    R.insert(4, "label", a.label)
    f = REF / "unmix_scorecard_log.csv"
    R.insert(5, "options", f"feat_w={a.feat_w};feat_canopy={a.feat_canopy};lib18={a.lib18};dead={a.dead};herb_dry={a.herb_dry};dry_min={a.dry_min}")
    if a.out:                                          # parallel sweeps: write here, append to the log after
        R.to_csv(a.out, index=False)
    elif not a.no_log:
        R.to_csv(f, mode="a", header=not f.exists(), index=False)
    pd.set_option("display.width", 200)
    logger.info("scorecard (%s, %.1f min) -> %s\n%s", a.sets, (time.time() - t0) / 60, f,
                R[["objective", "metric", "domain", "n", "value", "target", "minimum", "pass"]].to_string(index=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--library", type=Path, default=EM / "endmember_library_2025.csv")
    p.add_argument("--library-2018", type=Path, default=EM / "endmember_library_2018.csv")
    p.add_argument("--sets", choices=["dev", "locked"], default="dev")
    p.add_argument("--feat-w", type=float, default=100.0,
                   help="Weight of the SWIR2 absorption-depth rows (cellulose, clay); 0 = off.")
    p.add_argument("--feat-canopy", action="store_true",
                   help="Also use the feature rows in canopy (CHM >= 2 m); off by default (round 1, E05).")
    p.add_argument("--lib18", choices=["linked", "same"], default="same",
                   help="2018 unmixing library: the linked 2018 library, or the 2025 library (2018 / gain).")
    p.add_argument("--no-log", action="store_true", help="Print only; do not append to the log.")
    p.add_argument("--dead", choices=["npv", "canopy_npv"], default="canopy_npv",
                   help="Dead canopy = all NPV in canopy pixels, or only the canopy-stratum NPV members.")
    p.add_argument("--herb-dry", choices=["stratum", "model"], default="model",
                   help="Objective 1: drop class-map dryland-stratum pixels, or subtract c * supervised dryland cover.")
    p.add_argument("--dry-min", type=float, default=0.0,
                   help="Dryland cover below this is treated as absent in herb = GV - c * D.")
    p.add_argument("--dry-coef", type=Path, default=Path("data/derived/experiments/E11/dryland_gv_coef.csv"))
    p.add_argument("--out", type=Path, help="Write this run's rows here instead of appending to the log.")
    p.add_argument("--label", default="", help="Free text for the log (what changed).")
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
