#!/usr/bin/env python
"""
build_drone_review.py — drone (Mavic 3M RGB + CHM, 2025) labelling for the
unmixing validation and the substrate / dryland-shrub endmembers
(docs/unmixing_plan.md, "Drone labelling").

  prepare  per drone site: register the drone mosaic to the 2025 AOP 1 m grid
           and summarise the drone at 1 m on that grid
             sites/<site>.npz   AOP RGB + NDVI, footprint mask, drone green /
                                shadow fractions, CHM p90 and shrub-height
                                fraction, all on the AOP grid
             sites.csv          per-site shift (drone = AOP + offset) and fit
  sample   the two designs, from the site summaries
             cells.csv          Task A: 3x3 m AOP-aligned cells for point
                                intercept (5x5 points, 0.6 m spacing)
             pixels.csv         Task B: 1 m AOP pixels of bare substrate / NPV
  sample-dry         drys.csv     Task D: 3x3 m cells for dryland-shrub point
                                  intercept (as Task A) at the sites with dryland
                                  evidence, stratified by AOP index-space distance
                                  to dev-site sage / bitterbrush crown pixels x drone
                                  green; half at test sites. Lidar CHM only screens
                                  out forest (3x3 max < 2 m); it never selects shrubs,
                                  which lidar and drone CHM both miss when short.
  sample-sub         subs.csv     Task C: 1 m AOP pixels for point-intercept
                                  substrate fractions (4x4 points, 0.25 m),
                                  stratified by AOP CAI x drone green, plus the
                                  NPV / soil library candidates inside the
                                  footprints (own command, so A and B stay put)
  build    chips (RGB and CHM, 5x5 m at 1 cm per pixel, registered) + page
             index.html, data.js, chips/
  apply    exported label CSVs -> results
             drone_cells_<Y>.csv   per-cell point fractions (+ field cover for
                                   plot-centred cells)
             drone_pixels_<Y>.csv  per-pixel substrate / NPV labels
             drone_substrate_<Y>.csv  Task C per-pixel point fractions
             drone_dryland_cells_<Y>.csv  Task D per-cell point fractions

Registration: drone RGB is box-averaged onto the AOP 1 m grid at a range of
sub-metre shifts (0.25 m steps to +-4 m, then 0.125 m); the shift with the
highest correlation of brightness and excess-green (2G-R-B)/(R+G+B) between
drone and AOP true colour wins. The offset is applied to every drone read, so
chips line up with the AOP pixels they validate. CHM and RGB come from the same
photogrammetry and share it.

Drone summaries are prescreen heuristics, not labels: green = excess green >
0.05 at 12.5 cm, shadow = brightness < 0.35 x site median, shrub height =
0.15-2 m.

  python code/python/build_drone_review.py prepare --workers 4
  python code/python/build_drone_review.py sample
  python code/python/build_drone_review.py sample-sub
  python code/python/build_drone_review.py build
  python code/python/build_drone_review.py apply drone_labels_*.csv

Required packages: rasterio shapely icechunk xarray numpy pandas scipy pillow
"""

from __future__ import annotations

import argparse
import glob
import json
import logging
import shutil
import sqlite3
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_year_effect_spectra import open_aop_store  # noqa: E402

logger = logging.getLogger("build_drone_review")

UAS = Path("/Users/ian/Library/CloudStorage/GoogleDrive-ibreckhe@gmail.com/My Drive/"
           "BreckheimerLab2025/Projects/CHESS/Data/UAS_Mosaics")
TEMPLATE = Path(__file__).resolve().parent / "review" / "drone_review.html"
Q = 8                    # drone sub-cells per AOP metre for summaries (12.5 cm)
QREG = 4                 # registration grid (25 cm)
MAX_SHIFT_M = 4.0
MARGIN = 6               # metres of AOP read beyond the footprint bounds
CHIP_HALF = 2.5          # chip half-width (m): 3 m cell / 1 m pixel + context
CHIP_PX = 500            # chip size: 1 cm per pixel
POINT_OFFSETS = (-1.2, -0.6, 0.0, 0.6, 1.2)
GREEN_EXG = 0.05
SHADOW_REL = 0.35
SHRUB_H = (0.15, 2.0)
DRYLAND_TAXA = ["Artemisia tridentata", "Artemisia cana", "Chrysothamnus viscidiflorus",
                "Chrysothamnus depressus", "Ericameria nauseosa", "Purshia tridentata"]
CELL_LABELS = {"1": "gv", "2": "dryland_shrub", "3": "npv", "4": "soil", "5": "rock",
               "6": "shadow", "7": "other"}
QA_EXTRA_STRATA = ("plot_npv", "plot_low", "dryland_plot_hi", "dryland_plot_lo", "plot_soil")
SUB_OFFSETS = (-0.375, -0.125, 0.125, 0.375)        # Task C: 4x4 points in the 1 m pixel
SUB_LABELS = {"1": "gv", "2": "litter", "3": "wood", "4": "soil", "5": "rock", "6": "lichen",
              "7": "shadow", "8": "other"}
# Task C strata: AOP CAI (soil-like < -0.005 < ambiguous < 0.01 < NPV-like < 0.03 < strong NPV)
# x drone green at 12.5 cm (< 0.1 bare, 0.1-0.35 partly green)
SUB_CAI = (-np.inf, -0.005, 0.01, 0.03, np.inf)
SUB_GREEN = (0.0, 0.1, 0.35)
# Task D (2026-12-30): sites with dryland evidence (2025 plots, crowns or Task A cells)
DRY_SITES = {"dev": ["AlmontSouth", "SpringCreek", "UpperUpper", "SlideRockRoad", "TaylorRiverRoadLower",
                     "TrailCreek"],
             "test": ["AlmontNorth", "GothicTownsiteDryMeadow", "OneMileUpper"]}
DRY_INDICES = ["ndvi", "evi2", "ndwi", "pri", "ndli", "cai", "red_edge_slope", "l2_norm"]
DRY_GENERA = ("Artemisia", "Chrysothamnus", "Ericameria", "Purshia")
DRY_HERBACEOUS = ("frigida", "dracunculus", "campestris")
INDICES_URL = ("https://rmbl-chess-data.s3.us-east-2.amazonaws.com/AOP/spectrometer/derived/"
               "indices_v1/{d}_{y}_indices_v1.tif")
PIXEL_LABELS = {"1": "soil_dark", "2": "soil_mid", "3": "soil_light", "4": "gravel_talus",
                "5": "rock_outcrop", "6": "litter", "7": "wood", "8": "mixed", "0": "reject"}


# ---------------------------------------------------------------- inputs

def footprint(site: str):
    import shapely
    f = UAS / "masks" / f"{site}_UAS_mask.gpkg"
    con = sqlite3.connect(f"file:{f}?mode=ro", uri=True)
    try:
        t, col, srs = con.execute("select table_name, column_name, srs_id "
                                  "from gpkg_geometry_columns").fetchone()
        blobs = [r[0] for r in con.execute(f'select "{col}" from "{t}"')]
    finally:
        con.close()
    if srs != 32613:
        raise ValueError(f"{f}: srs {srs}, expected 32613")
    env = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}
    return shapely.union_all([shapely.from_wkb(bytes(b[8 + env[(b[3] >> 1) & 7]:])) for b in blobs])


def drone_file(site: str, kind: str) -> Path:
    tag = {"rgb": "rgb", "chm": "CHM"}[kind]
    hits = glob.glob(str(UAS / kind.upper() / f"{site}_*_{tag}.tif"))
    if len(hits) != 1:
        raise FileNotFoundError(f"{site} {kind}: {hits}")
    return Path(hits[0])


def sites() -> list[str]:
    return sorted(Path(p).name.replace("_UAS_mask.gpkg", "")
                  for p in glob.glob(str(UAS / "masks" / "*_UAS_mask.gpkg")))


def site_domain(site_poly, x: pd.DataFrame) -> str | None:
    import shapely
    inside = shapely.contains_xy(site_poly, x.x_utm.to_numpy(), x.y_utm.to_numpy())
    return x.domain[inside].mode().iat[0] if inside.any() else None


def read_drone(path: Path, x0: float, ytop: float, w_m: int, h_m: int, q: int,
               offset: tuple[float, float] = (0.0, 0.0), resampling="average") -> np.ndarray:
    """Drone raster on the box [x0, x0 + w_m] x [ytop - h_m, ytop] (AOP coordinates),
    q cells per metre, shifted by the registration offset."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.windows import from_bounds
    ox, oy = offset
    with rasterio.open(path) as r:
        win = from_bounds(x0 + ox, ytop - h_m + oy, x0 + w_m + ox, ytop + oy, r.transform)
        a = r.read(window=win, out_shape=(r.count, h_m * q, w_m * q), boundless=True,
                   fill_value=r.nodata if r.nodata is not None else 0,
                   resampling=getattr(Resampling, resampling))
    if a.shape[0] == 4:                       # RGBA mosaics: alpha = valid, RGB = 0 elsewhere
        a = np.where(a[3] > 0, a[:3], 0).astype(a.dtype)
    return a


# ---------------------------------------------------------------- prepare

def exg(rgb: np.ndarray) -> np.ndarray:
    rgb = rgb.astype(np.float32)
    s = rgb.sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(s > 0, (2 * rgb[1] - rgb[0] - rgb[2]) / s, np.nan)


def block(a: np.ndarray, q: int) -> np.ndarray:
    """(..., H*q, W*q) -> (..., H, W, q*q)"""
    *lead, hq, wq = a.shape
    h, w = hq // q, wq // q
    return a.reshape(*lead, h, q, w, q).swapaxes(-3, -2).reshape(*lead, h, w, q * q)


def register(aop_rgb: np.ndarray, drone: np.ndarray, valid: np.ndarray, q: int,
             steps: range, base: tuple[int, int] = (0, 0)) -> tuple[np.ndarray, tuple[int, int]]:
    """Correlation of AOP vs shifted+averaged drone features over a grid of shifts
    (in drone sub-cells). drone: (3, H*q + 2M, W*q + 2M), padded by M = max |step|."""
    _, H, W = aop_rgb.shape
    s = np.nansum(aop_rgb, 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        fa = [s, (2 * aop_rgb[1] - aop_rgb[0] - aop_rgb[2]) / s]
    M = (drone.shape[1] - H * q) // 2
    sc = np.full((len(steps), len(steps)), np.nan)
    for a_, di in enumerate(steps):
        for b_, dj in enumerate(steps):
            i0, j0 = M + base[0] + di, M + base[1] + dj
            sub = drone[:, i0:i0 + H * q, j0:j0 + W * q]
            v = valid[i0:i0 + H * q, j0:j0 + W * q].reshape(H, q, W, q).all((1, 3))
            d = sub.reshape(3, H, q, W, q).mean((2, 4))
            ds_ = d.sum(0)
            with np.errstate(invalid="ignore", divide="ignore"):
                fd = [ds_, (2 * d[1] - d[0] - d[2]) / ds_]
            ok = v & np.isfinite(fa[0]) & np.isfinite(fa[1]) & np.isfinite(fd[1]) & (s > 0)
            if ok.sum() < 500:
                continue
            sc[a_, b_] = np.mean([np.corrcoef(x[ok], y[ok])[0, 1] for x, y in zip(fa, fd)])
    i, j = np.unravel_index(np.nanargmax(sc), sc.shape)
    return sc, (steps[i] + base[0], steps[j] + base[1])


def prepare_site(site: str, domain: str, out: Path, year: int) -> dict:
    import shapely
    t0 = time.time()
    poly = footprint(site)
    bx0, by0, bx1, by1 = poly.bounds
    x0, x1 = np.floor(bx0) - MARGIN, np.ceil(bx1) + MARGIN
    y0, y1 = np.floor(by0) - MARGIN, np.ceil(by1) + MARGIN
    ds = open_aop_store(domain, year)
    wl = ds.wavelength.values
    bi = [int(np.argmin(np.abs(wl - w))) for w in (640, 550, 460, 860)]
    sub = ds.reflectance.isel(wavelength=bi).sel(northing=slice(y1, y0), easting=slice(x0, x1))
    A = np.asarray(sub.transpose("wavelength", "northing", "easting").values, np.float32)
    A[A <= -9000] = np.nan
    E, N = sub.easting.values, sub.northing.values
    H, W = len(N), len(E)
    ex0, ny0 = float(E[0]) - 0.5, float(N[0]) + 0.5          # AOP grid edges
    t_aop = time.time() - t0

    # registration at 25 cm, coarse then fine at 12.5 cm
    M = int(MAX_SHIFT_M * QREG)
    rgb_path = drone_file(site, "rgb")
    Dreg = read_drone(rgb_path, ex0 - M / QREG, ny0 + M / QREG, W + 2 * M // QREG,
                      H + 2 * M // QREG, QREG).astype(np.float32)
    vreg = Dreg.sum(0) > 0
    sc, (di, dj) = register(A[:3], Dreg, vreg, QREG, range(-M, M + 1))
    r0 = sc[M, M]
    rbest = np.nanmax(sc)
    edge = abs(di) == M or abs(dj) == M
    # sharpness: best minus the mean score 1 m away
    ring = [sc[i, j] for i in range(sc.shape[0]) for j in range(sc.shape[1])
            if abs(np.hypot(i - (di + M), j - (dj + M)) - QREG) < 0.5]
    off = (dj / QREG, -di / QREG)                     # drone = AOP + (east, north)
    del Dreg
    Mf = 4
    Dq = read_drone(rgb_path, ex0 + off[0] - Mf / Q, ny0 + off[1] + Mf / Q, W + 1, H + 1, Q)
    Dq = Dq[:, :H * Q + 2 * Mf, :W * Q + 2 * Mf].astype(np.float32)
    scf, (fi, fj) = register(A[:3], Dq, Dq.sum(0) > 0, Q, range(-1, 2))
    off = (off[0] + fj / Q, off[1] - fi / Q)
    t_reg = time.time() - t0 - t_aop

    # drone summaries on the AOP grid, at the final offset
    D = read_drone(rgb_path, ex0, ny0, W, H, Q, off)
    chm = read_drone(drone_file(site, "chm"), ex0, ny0, W, H, Q, off)[0].astype(np.float32)
    chm[(chm < -5) | (chm > 80)] = np.nan
    valid = D.sum(0) > 0
    g = exg(D)
    br = D.astype(np.float32).mean(0)
    med = np.nanmedian(br[valid])
    green = (g > GREEN_EXG) & valid
    shadow = (br < SHADOW_REL * med) & valid
    vb = block(valid, Q)
    nvalid = vb.sum(-1)
    with np.errstate(invalid="ignore", divide="ignore"):
        green_frac = block(green, Q).sum(-1) / nvalid
        shadow_frac = block(shadow, Q).sum(-1) / nvalid
        shrub_frac = block((chm >= SHRUB_H[0]) & (chm <= SHRUB_H[1]), Q).sum(-1) / nvalid
    chm_p90 = np.nanpercentile(block(np.where(valid, chm, np.nan), Q), 90, axis=-1)
    drone_valid = nvalid / (Q * Q)
    xx, yy = np.meshgrid(E, N)
    inside = shapely.contains_xy(poly, xx, yy)
    with np.errstate(invalid="ignore", divide="ignore"):
        ndvi = (A[3] - A[0]) / (A[3] + A[0])
    np.savez_compressed(out / "sites" / f"{site}.npz", easting=E, northing=N,
                        aop_rgb=A[:3].astype(np.float16), ndvi=ndvi.astype(np.float16),
                        inside=inside, drone_valid=drone_valid.astype(np.float16),
                        green_frac=green_frac.astype(np.float16),
                        shadow_frac=shadow_frac.astype(np.float16),
                        shrub_frac=shrub_frac.astype(np.float16),
                        chm_p90=chm_p90.astype(np.float16))
    res = dict(site=site, domain=domain, offset_e=round(off[0], 3), offset_n=round(off[1], 3),
               r_zero=round(float(r0), 3), r_best=round(float(rbest), 3),
               peak_minus_1m=round(float(rbest - np.nanmean(ring)), 3), at_search_edge=edge,
               n_inside=int(inside.sum()), aop_s=round(t_aop), reg_s=round(t_reg),
               total_s=round(time.time() - t0),
               rgb=rgb_path.name, chm=drone_file(site, "chm").name)
    logger.info("%-24s offset E %+.2f N %+.2f m, r %.2f -> %.2f (peak - 1 m ring %.2f)%s, %ds",
                site, off[0], off[1], r0, rbest, res["peak_minus_1m"],
                "  AT SEARCH EDGE" if edge else "", res["total_s"])
    return res


def prepare(a: argparse.Namespace) -> int:
    out = a.out
    (out / "sites").mkdir(parents=True, exist_ok=True)
    x = plot_table()
    todo = []
    for s in a.sites or sites():
        if (out / "sites" / f"{s}.npz").exists() and not a.redo:
            continue
        d = site_domain(footprint(s), x)
        if d is None:
            logger.warning("%s: no 2025 plots inside; skipped", s)
            continue
        todo.append((s, d))
    logger.info("%d sites to prepare", len(todo))
    prev = pd.read_csv(out / "sites.csv") if (out / "sites.csv").exists() else pd.DataFrame()
    rows = []
    with ThreadPoolExecutor(a.workers) as ex:
        futs = {ex.submit(prepare_site, s, d, out, a.year): s for s, d in todo}
        for f, s in futs.items():
            try:
                rows.append(f.result())
            except Exception as e:  # noqa: BLE001
                logger.error("%s failed: %r", s, e)
    if rows:
        new = pd.DataFrame(rows)
        allr = pd.concat([prev[~prev.site.isin(new.site)] if len(prev) else prev, new])
        allr.sort_values("site").to_csv(out / "sites.csv", index=False)
    return 0


# ---------------------------------------------------------------- sample

def plot_table() -> pd.DataFrame:
    """2025 meadow plot / shrub crown centres (mean of their AOP pixel centres) + field cover."""
    x = pd.read_csv("data/raw/ESS-DIVE-Spectra/site_extraction_spectra_2025 (1).csv",
                    usecols=["site_number", "domain", "site_type", "x_utm", "y_utm"])
    x = x.groupby(["site_number", "site_type", "domain"])[["x_utm", "y_utm"]].mean().reset_index()
    cv = pd.read_csv("data/raw/ESS-DIVE-Vegetation-Field-2025/chess_meadow_cover_cleaned.csv")
    o = cv[cv.Cover_Type == "Other Cover Types"].pivot_table(
        index="Site_Number", columns="Cover_Class_Name", values="Cover_Percent", aggfunc="sum")
    o.columns = [c.strip() for c in o.columns]
    site = pd.read_csv("data/raw/ESS-DIVE-Vegetation-Field-2025/chess_meadow_site_cleaned.csv")
    f = pd.DataFrame({"field_gv": site.groupby("Site_Number").Vegetation_Cover.mean(),
                      "field_npv": o.get("Non-Photosynthetic Vegetation"),
                      "field_soil": o.get("Nonvegetated Dirt"),
                      "field_rock": o.get("Nonvegetated Rock")})
    cv["taxon"] = cv.Cover_Class_Name.str.split("-", n=1).str[1].str.strip()
    f["field_dryland_shrub"] = cv[cv.taxon.isin(DRYLAND_TAXA)].groupby("Site_Number").Cover_Percent.sum()
    x = x.merge(f, left_on="site_number", right_index=True, how="left")
    x.loc[x.site_type == "Meadow", ["field_npv", "field_soil", "field_rock", "field_dryland_shrub"]] = \
        x.loc[x.site_type == "Meadow", ["field_npv", "field_soil", "field_rock",
                                        "field_dryland_shrub"]].fillna(0)
    return x


def dryland_classes() -> set[int]:
    tl = pd.read_csv("data/derived/class_taxon_lists.csv")
    share = tl[tl.taxon.isin(DRYLAND_TAXA)].groupby("final_label").mean_cover_pct.sum()
    lk = pd.read_csv("data/derived/aop_classified/class_lookup_labeled.csv")
    lk["ds"] = lk.final_label.map(share).fillna(0)
    lk.loc[lk.final_label.isin(DRYLAND_TAXA), "ds"] = 100
    return set(lk.value[lk.ds >= 10].astype(int))


def map_class(domain: str, xs: np.ndarray, ys: np.ndarray) -> np.ndarray:
    import rasterio
    from rasterio.windows import from_bounds
    with rasterio.open(f"data/derived/aop_classified/{domain}_class_3m_v1.tif") as r:
        win = from_bounds(xs.min() - 5, ys.min() - 5, xs.max() + 5, ys.max() + 5, r.transform)
        win = win.round_offsets().round_lengths()
        a = r.read(1, window=win, boundless=True, fill_value=r.nodata or 0)
        t = r.window_transform(win)
    col = np.floor((xs - t.c) / t.a).astype(int)
    row = np.floor((ys - t.f) / t.e).astype(int)
    ok = (row >= 0) & (row < a.shape[0]) & (col >= 0) & (col < a.shape[1])
    out = np.full(len(xs), -1)
    out[ok] = a[row[ok], col[ok]]
    return out


def load_sites(out: Path) -> dict:
    info = pd.read_csv(out / "sites.csv").set_index("site")
    z = {}
    for s in info.index:
        d = dict(np.load(out / "sites" / f"{s}.npz"))
        d = {k: (v.astype(np.float32) if v.dtype == np.float16 else v) for k, v in d.items()}
        d["domain"] = info.domain[s]
        z[s] = d
    return z


def window_stats(d: dict) -> dict:
    """Per AOP pixel: 3x3 means for cells; 5x5 'all valid' for chips."""
    from scipy.ndimage import minimum_filter, uniform_filter
    ok = d["inside"] & (d["drone_valid"] > 0.99) & np.isfinite(d["ndvi"])
    okf = ok.astype(np.float32)
    w = {"ok5": minimum_filter(okf, 5, mode="constant") > 0,
         "ok1": ok}
    for k in ("green_frac", "shadow_frac", "shrub_frac", "ndvi"):
        w[k + "3"] = uniform_filter(np.nan_to_num(d[k]), 3, mode="constant")
    # drone CHM ground is not reliably 0 (meadows read 0.3-0.7 m at some sites):
    # use height above the local ground (9x9 m minimum of the 1 m p90)
    chm = np.nan_to_num(d["chm_p90"], nan=99)
    rel = chm - minimum_filter(chm, 9, mode="nearest")
    w["rel1"] = rel
    w["rel3"] = -minimum_filter(-rel, 3, mode="constant")
    return w


def cell_shrub_cover(site: str, x: float, y: float, off: tuple[float, float]) -> float:
    """Share of the 3x3 m cell standing > 0.25 m above the cell's own ground
    (10th percentile of the 12.5 cm CHM): a dryland-shrub cover proxy that does
    not depend on the CHM's absolute ground level."""
    try:
        c = read_drone(drone_file(site, "chm"), x - 1.5, y + 1.5, 3, 3, Q, off)[0].astype(np.float32)
    except Exception:  # noqa: BLE001  corrupt CHM tiles
        return np.nan
    c[(c < -5) | (c > 80)] = np.nan
    if np.isnan(c).mean() > 0.2:
        return np.nan
    return float(np.nanmean(c > np.nanpercentile(c, 10) + 0.25))


def pick_spaced(cand: pd.DataFrame, n: int, min_dist: float, taken: list, rng) -> pd.DataFrame:
    """Random order, greedy minimum spacing (also from already-taken points)."""
    out = []
    pts = [tuple(p) for p in taken]
    cand = cand.sample(n=min(len(cand), 50 * n + 50), random_state=rng)   # thin, then space
    for r in cand.itertuples():
        if len(out) >= n:
            break
        if all((r.x - px) ** 2 + (r.y - py) ** 2 >= min_dist ** 2 for px, py in pts):
            out.append(r.Index)
            pts.append((r.x, r.y))
    taken.extend((cand.loc[i, "x"], cand.loc[i, "y"]) for i in out)
    return cand.loc[out]


def pixel_pool(z: dict) -> pd.DataFrame:
    """Every AOP pixel whose 5x5 m chip is fully inside a footprint with drone cover."""
    pix = []
    for s, d in z.items():
        w = window_stats(d)
        E, N = d["easting"], d["northing"]
        ii, jj = np.nonzero(w["ok5"])
        t = pd.DataFrame(dict(site=s, domain=d["domain"], x=E[jj], y=N[ii],
                              ndvi=d["ndvi"][ii, jj], green1=d["green_frac"][ii, jj],
                              shadow1=d["shadow_frac"][ii, jj],
                              vis=np.nanmean(d["aop_rgb"][:, ii, jj], 0),
                              green3=w["green_frac3"][ii, jj], shadow3=w["shadow_frac3"][ii, jj],
                              ndvi3=w["ndvi3"][ii, jj], rel1=w["rel1"][ii, jj],
                              rel3=w["rel3"][ii, jj]))
        pix.append(t)
    P = pd.concat(pix, ignore_index=True)
    logger.info("%d candidate AOP pixels (5x5 m fully inside a footprint with drone cover)", len(P))
    return P


def sample(a: argparse.Namespace) -> int:
    out = a.out
    z = load_sites(out)
    rng = np.random.RandomState(a.seed)
    ds_classes = dryland_classes()
    P = pixel_pool(z)
    P["mapcls"] = -1
    for dom, g in P.groupby("domain"):
        P.loc[g.index, "mapcls"] = map_class(dom, g.x.to_numpy(), g.y.to_numpy())
    P["dryland_map"] = P.mapcls.isin(ds_classes)

    # ---- Task A cells
    taken: list = []
    cells = []
    plots = plot_table()
    plots = plots[plots.site_type == "Meadow"].copy()
    plots["x"] = np.floor(plots.x_utm) + 0.5
    plots["y"] = np.floor(plots.y_utm) + 0.5
    plots = plots.merge(P[["site", "x", "y"]].drop_duplicates(["x", "y"]), on=["x", "y"], how="inner")
    soil_rock = plots.field_soil + plots.field_rock
    for name, sel, n in [("plot_soil", soil_rock >= 20, a.n_plot_soil),
                         ("plot_npv", (plots.field_npv >= 25) & (soil_rock < 20), a.n_plot_npv),
                         ("plot_low", (soil_rock + plots.field_npv) <= 15, a.n_plot_low)]:
        c = plots[sel].copy()
        # spread across drone sites: shuffle, then take round-robin by site
        c = c.sample(frac=1, random_state=rng)
        c["rr"] = c.groupby("site").cumcount()
        c = c.sort_values("rr")
        got = pick_spaced(c, n, 6, taken, rng)
        cells.append(got.assign(stratum=name))
    cells = [c.drop(columns=["rr"]) for c in cells]
    plots = plots[~plots.site_number.isin(pd.concat(cells).site_number)]

    meadow_mixed = P[(P.ndvi3.between(0.3, 0.7)) & (P.rel3 < 0.5) & (1 - P.green3 - P.shadow3).between(0.3, 0.8)]
    cells.append(pick_spaced(meadow_mixed, a.n_mixed, 6, taken, rng).assign(stratum="mixed_meadow"))
    dry = P[P.dryland_map & (P.rel3 < 2.5)]
    if len(dry):
        # shrub cover measured per candidate cell from the 12.5 cm CHM (a thinned pool)
        info = pd.read_csv(out / "sites.csv").set_index("site")
        dry = dry.sample(n=min(len(dry), a.n_dryland_pool), random_state=rng).copy()
        dry["shrub3"] = [cell_shrub_cover(r.site, r.x, r.y, (info.offset_e[r.site], info.offset_n[r.site]))
                         for r in dry.itertuples()]
        dry = dry[dry.shrub3.notna()]
        # the CHM smooths small shrubs away (top-third median ~0.10), so the cover
        # gradient comes from field plots; CHM picks the shrubbiest off-plot cells
        ds = plots.field_dryland_shrub
        n3 = a.n_dryland // 3
        for name, sel in [("dryland_plot_hi", ds >= 20), ("dryland_plot_lo", ds.between(1, 19.9))]:
            c = plots[sel].sample(frac=1, random_state=rng)
            cells.append(pick_spaced(c, n3, 6, taken, rng).assign(stratum=name))
        top = dry[dry.shrub3 >= dry.shrub3.quantile(0.8)]
        cells.append(pick_spaced(top, a.n_dryland - 2 * n3, 6, taken, rng).assign(stratum="dryland_chm"))
    C = pd.concat(cells, ignore_index=True)
    # random cells: fill sites with the fewest cells first, at least --min-per-site each
    nrand = a.n_random
    rand = []
    while True:
        cnt = pd.concat([C] + rand).groupby("site").size().reindex(list(z), fill_value=0)
        if nrand <= 0 and cnt.min() >= a.min_per_site:
            break
        s = cnt.idxmin()
        got = pick_spaced(P[P.site == s], 1, 6, taken, rng)
        if len(got) == 0:
            break
        rand.append(got.assign(stratum="random"))
        nrand -= 1
    C = pd.concat([C] + rand, ignore_index=True)
    C = C.merge(P[["site", "x", "y", "domain", "green3", "shadow3", "ndvi3", "rel3",
                   "dryland_map"]].drop_duplicates(["site", "x", "y"]), on=["site", "x", "y"],
                how="left", suffixes=("_drop", ""))
    C = C[[c for c in C.columns if not c.endswith("_drop")]]
    C["cell_id"] = [f"C{i:03d}" for i in range(1, len(C) + 1)]
    keep = ["cell_id", "site", "domain", "stratum", "x", "y", "site_number", "field_gv",
            "field_npv", "field_soil", "field_rock", "field_dryland_shrub", "green3", "shadow3",
            "shrub3", "ndvi3", "rel3", "dryland_map"]
    C = C[[k for k in keep if k in C.columns]]
    C.to_csv(out / "cells.csv", index=False)
    logger.info("cells: %d\n%s\nper site: %s", len(C), C.stratum.value_counts().to_string(),
                C.site.value_counts().to_dict())

    # ---- Task B pixels: bare / dead, any brightness (no stage-1 soil rules)
    pool = P[(P.ndvi < 0.4) & (P.green1 < 0.1) & (P.rel1 < 0.3) & (P.shadow1 < 0.3)].copy()
    pool["vis_q"] = pd.qcut(pool.vis.rank(method="first"), 5, labels=False) + 1
    taken_p: list = []
    picks = []
    for (dom, q), g in pool.groupby(["domain", "vis_q"]):
        picks.append(pick_spaced(g, a.n_pixels // 15, 3, taken_p, rng))
    X = pd.concat(picks, ignore_index=True)
    X["pixel_id"] = [f"P{i:03d}" for i in range(1, len(X) + 1)]
    X = X[["pixel_id", "site", "domain", "vis_q", "x", "y", "ndvi", "vis", "green1", "shadow1",
           "rel1"]]
    X.to_csv(out / "pixels.csv", index=False)
    logger.info("pixel pool %d -> %d picked\n%s", len(pool), len(X),
                X.groupby(["domain", "vis_q"]).size().unstack().to_string())
    return 0


def aop_index(P: pd.DataFrame, name: str, year: int) -> np.ndarray:
    """One indices_v1 band at the pool pixels, one window read per site."""
    import rasterio
    from rasterio.windows import from_bounds
    v = np.full(len(P), np.nan, np.float32)
    for (dom, s), g in P.groupby(["domain", "site"]):
        with rasterio.open("/vsicurl/" + INDICES_URL.format(d=dom, y=year)) as src:
            b = src.descriptions.index(name) + 1
            x0, x1, y0, y1 = g.x.min() - 0.5, g.x.max() + 0.5, g.y.min() - 0.5, g.y.max() + 0.5
            win = from_bounds(x0, y0, x1, y1, src.transform).round_offsets().round_lengths()
            arr = src.read(b, window=win, masked=True, boundless=True).astype(np.float32).filled(np.nan)
            arr *= src.scales[b - 1]
            t = src.window_transform(win)
        c = np.floor((g.x.to_numpy() - t.c) / t.a).astype(int)
        r = np.floor((g.y.to_numpy() - t.f) / t.e).astype(int)
        ok = (r >= 0) & (r < arr.shape[0]) & (c >= 0) & (c < arr.shape[1])
        vals = np.full(len(g), np.nan, np.float32)
        vals[ok] = arr[r[ok], c[ok]]
        v[P.index.get_indexer(g.index)] = vals
    return v


def aop_indices(P: pd.DataFrame, names: list[str], year: int, mean3: bool) -> np.ndarray:
    """indices_v1 bands at P (columns domain, site, x, y); one window read per site and
    band; mean3 = 3x3 mean (nan-aware) around each pixel."""
    import rasterio
    from rasterio.windows import from_bounds
    from scipy.ndimage import uniform_filter
    out = np.full((len(P), len(names)), np.nan, np.float32)
    for (dom, s), g in P.groupby(["domain", "site"]):
        with rasterio.open("/vsicurl/" + INDICES_URL.format(d=dom, y=year)) as src:
            x0, x1, y0, y1 = g.x.min() - 2, g.x.max() + 2, g.y.min() - 2, g.y.max() + 2
            win = from_bounds(x0, y0, x1, y1, src.transform).round_offsets().round_lengths()
            t = src.window_transform(win)
            c = np.floor((g.x.to_numpy() - t.c) / t.a).astype(int)
            r = np.floor((g.y.to_numpy() - t.f) / t.e).astype(int)
            for j, nm in enumerate(names):
                b = src.descriptions.index(nm) + 1
                arr = src.read(b, window=win, masked=True, boundless=True).astype(np.float32).filled(np.nan)
                arr *= src.scales[b - 1]
                if mean3:
                    ok = np.isfinite(arr)
                    num = uniform_filter(np.where(ok, arr, 0), 3, mode="constant")
                    den = uniform_filter(ok.astype(np.float32), 3, mode="constant")
                    arr = np.where(den > 0, num / np.maximum(den, 1e-6), np.nan)
                out[P.index.get_indexer(g.index), j] = arr[r, c]
    return out


LIDAR_CHM = {"ALMO": "CHESS25_ALMO_CHM_1m_v1.tif", "CRBU": "CHESS25_CRBU_CHM_1m_v2.tif",
             "UPTA": "CHESS25_UPTA_CHM_1m_v1.tif"}
LIDAR_DIR = UAS.parent / "AOP_mosaics" / "NEON_delivered"


def chm_max3(P: pd.DataFrame) -> np.ndarray:
    """Max of the 2025 lidar CHM (1 m) over the 3x3 cell around each pixel. Lidar misses
    short shrubs, so this only screens out tall canopy; it never gates on shrubs."""
    import rasterio
    from rasterio.windows import from_bounds
    from scipy.ndimage import maximum_filter
    out = np.full(len(P), np.nan, np.float32)
    for (dom, s), g in P.groupby(["domain", "site"]):
        with rasterio.open(LIDAR_DIR / LIDAR_CHM[dom]) as src:
            win = from_bounds(g.x.min() - 2, g.y.min() - 2, g.x.max() + 2, g.y.max() + 2,
                              src.transform).round_offsets().round_lengths()
            a = src.read(1, window=win, boundless=True, fill_value=np.nan).astype(np.float32)
            t = src.window_transform(win)
        a[(a < -1) | (a > 80)] = np.nan
        m = maximum_filter(np.nan_to_num(a, nan=99.0), 3, mode="nearest")    # nodata counts as tall
        c = np.floor((g.x.to_numpy() - t.c) / t.a).astype(int)
        r = np.floor((g.y.to_numpy() - t.f) / t.e).astype(int)
        out[P.index.get_indexer(g.index)] = m[r, c]
    return out


def dry_reference(year: int) -> pd.DataFrame:
    """Pixels of the 2025 dryland-shrub crowns at dev sites (ESS-DIVE site extraction)."""
    sr = pd.read_csv("data/derived/shrub_records.csv")
    sr = sr[(sr.Year == year) & sr.genus.isin(DRY_GENERA) & ~sr.species.isin(DRY_HERBACEOUS)]
    sp = pd.read_csv(f"data/raw/ESS-DIVE-Spectra/site_extraction_spectra_{year} (1).csv",
                     usecols=["site_number", "domain", "sampling_area", "site_type", "x_utm", "y_utm"])
    sp = sp[(sp.site_type == "Shrub") & sp.site_number.isin(sr.site_number)]
    split = pd.read_csv("data/small_reference/benchmark_site_split.csv")
    sp["site"] = sp.sampling_area.map(dict(zip(split.sampling_area, split.site)))
    sp = sp[sp.site.isin(DRY_SITES["dev"])]
    return sp.rename(columns={"x_utm": "x", "y_utm": "y"})[["domain", "site", "site_number", "x", "y"]] \
        .reset_index(drop=True)


def sample_dry(a: argparse.Namespace) -> int:
    """Task D: dryland-shrub cells. Strata = AOP index-space distance to dev-site dryland
    crown pixels (tertiles of the pool) x drone green (3x3), per split, spread across sites."""
    out = a.out
    z = load_sites(out)
    z = {s: d for s, d in z.items() if s in DRY_SITES["dev"] + DRY_SITES["test"]}
    rng = np.random.RandomState(a.seed + 11)
    P = pixel_pool(z)
    pool = P[(P.shadow3 < 0.3) & P.ndvi3.between(a.ndvi_min, a.ndvi_max)].reset_index(drop=True)
    pool["chm_max3"] = chm_max3(pool)
    n0 = len(pool)
    pool = pool[pool.chm_max3 < a.chm_max].reset_index(drop=True)          # no forest canopy in the cell
    logger.info("Task D: lidar CHM 3x3 max < %.1f m keeps %d of %d pool pixels", a.chm_max, len(pool), n0)
    ref = dry_reference(a.year)
    R = aop_indices(ref, DRY_INDICES, a.year, mean3=False)
    R = R[np.isfinite(R).all(1)]
    X = aop_indices(pool, DRY_INDICES, a.year, mean3=True)
    ok = np.isfinite(X).all(1)
    pool, X = pool[ok].reset_index(drop=True), X[ok]
    mu, sd = np.median(R, 0), R.std(0) + 1e-6
    Z = (R - mu) / sd
    icov = np.linalg.pinv(np.cov(Z, rowvar=False) + 0.05 * np.eye(Z.shape[1]))
    D = (X - mu) / sd
    pool["dry_score"] = np.sqrt(np.einsum("ij,jk,ik->i", D, icov, D))     # Mahalanobis distance
    # bins anchored on the reference crowns' own distances: near = inside 75% of them
    dref = np.sqrt(np.einsum("ij,jk,ik->i", Z, icov, Z))
    edges = [-np.inf, np.quantile(dref, 0.75), 1.5 * np.quantile(dref, 0.99), np.inf]
    pool["score_bin"] = pd.cut(pool.dry_score, edges, labels=["near", "mid", "far"])
    logger.info("Task D: distance bins %s; pool share %s", np.round(edges[1:3], 2),
                pool.score_bin.value_counts(normalize=True).round(3).to_dict())
    pool["green_bin"] = pd.cut(pool.green3, [-1, 0.25, 0.5, 2], labels=["g_low", "g_mid", "g_high"])
    pool["split"] = np.where(pool.site.isin(DRY_SITES["test"]), "test", "dev")
    pool["stratum"] = pool.score_bin.astype(str) + "_" + pool.green_bin.astype(str)
    logger.info("Task D: %d reference crown pixels (dev sites); pool %d pixels at %d sites\n%s", len(R),
                len(pool), pool.site.nunique(),
                pool.groupby(["split", "stratum"]).size().unstack(fill_value=0).to_string())
    C = pd.read_csv(out / "cells.csv")
    taken = list(zip(C.x, C.y))                   # keep >= --min-dist from Task A cells
    picks = []
    for (sp_, st), g in pool.groupby(["split", "stratum"], observed=True):
        g = g.sample(frac=1, random_state=rng)
        g = g[g.groupby("site").cumcount() < a.n_dry_per_stratum]   # spread over sites
        picks.append(pick_spaced(g, a.n_dry_per_stratum, a.min_dist, taken, rng))
    Dd = pd.concat(picks, ignore_index=True)
    Dd["dry_id"] = [f"D{i:03d}" for i in range(1, len(Dd) + 1)]
    Dd = Dd[["dry_id", "site", "domain", "split", "stratum", "x", "y", "dry_score", "green3", "shadow3",
             "ndvi3", "chm_max3"]]
    Dd.to_csv(out / "drys.csv", index=False)
    logger.info("Task D: %d cells -> %s\n%s\nby site: %s", len(Dd), out / "drys.csv",
                Dd.groupby(["split", "stratum"]).size().unstack(fill_value=0).to_string(),
                Dd.site.value_counts().to_dict())
    return 0


def sample_sub(a: argparse.Namespace) -> int:
    """Task C: substrate point-intercept pixels, independent of the candidate rules."""
    out = a.out
    z = load_sites(out)
    rng = np.random.RandomState(a.seed + 3)
    P = pixel_pool(z)
    # no live canopy above the pixel (shrub / tree crowns are the dead-crown pools' job)
    pool = P[(P.ndvi < 0.45) & (P.green1 < SUB_GREEN[-1]) & (P.rel1 < 0.3) & (P.shadow1 < 0.3)].copy()
    pool["cai"] = aop_index(pool, "cai", a.year)
    pool = pool[np.isfinite(pool.cai)]
    pool["cai_bin"] = pd.cut(pool.cai, SUB_CAI, labels=False, right=False)
    pool["green_bin"] = pd.cut(pool.green1, SUB_GREEN, labels=False, right=False)
    pool["stratum"] = [f"cai{c}_g{g}" for c, g in zip(pool.cai_bin, pool.green_bin)]
    logger.info("Task C pool %d pixels; by domain x stratum:\n%s", len(pool),
                pool.groupby(["domain", "stratum"]).size().unstack(fill_value=0).to_string())
    taken: list = []
    picks = []
    # library candidates inside the footprints first: litter / lichen all, soil capped per site
    lib = pd.read_parquet(Path("data/derived/endmembers") / f"endmember_review_{a.year}.parquet",
                          columns=["point_id", "domain", "class", "subclass", "source", "review_keep",
                                   "x_utm", "y_utm"])
    lib = lib[lib.review_keep & lib["class"].isin(["npv", "soil"]) & (lib.source == "rule")
              & ~lib.subclass.isin(["wood", "wood_crown"])]
    key = P.x.round(1).astype(str) + "_" + P.y.round(1).astype(str)
    lib["k"] = lib.x_utm.round(1).astype(str) + "_" + lib.y_utm.round(1).astype(str)
    hit = P.assign(k=key).merge(lib[["k", "point_id", "class", "subclass"]], on="k")
    if len(hit):
        hit["cai"] = aop_index(hit, "cai", a.year)
        hit["stratum"] = "cand_" + hit.subclass
        soil = hit["class"] == "soil"
        hs = hit[soil].sample(frac=1, random_state=rng)
        hit = pd.concat([hit[~soil], hs[hs.groupby(["site", "subclass"]).cumcount() < a.n_soil_cand_per_site]])
        picks.append(pick_spaced(hit, len(hit), 2, taken, rng))
    for (dom, st), g in pool.groupby(["domain", "stratum"]):
        # spread across sites: cap each site's share of the stratum
        g = g.sample(frac=1, random_state=rng)
        g = g[g.groupby("site").cumcount() < max(2, a.n_sub_stratum // 3)]
        picks.append(pick_spaced(g, a.n_sub_stratum, 3, taken, rng))
    X = pd.concat(picks, ignore_index=True)
    X["sub_id"] = [f"S{i:03d}" for i in range(1, len(X) + 1)]
    for c in ("point_id", "class", "subclass"):
        if c not in X:
            X[c] = None
    X = X[["sub_id", "site", "domain", "stratum", "x", "y", "ndvi", "cai", "vis", "green1", "shadow1",
           "rel1", "point_id", "class", "subclass"]]
    X.to_csv(out / "subs.csv", index=False)
    logger.info("Task C: %d pixels (%d library candidates) -> %s\n%s", len(X), X.point_id.notna().sum(),
                out / "subs.csv", X.groupby(["stratum", "domain"]).size().unstack(fill_value=0).to_string())
    return 0


# ---------------------------------------------------------------- build

def chm_colour(h: np.ndarray) -> np.ndarray:
    """0-1.5 m on a perceptual ramp; > 1.5 m saturated; NaN grey."""
    from matplotlib import colormaps
    v = np.clip(np.nan_to_num(h, nan=-1) / 1.5, 0, 1)
    rgb = (colormaps["viridis"](v)[..., :3] * 255).astype(np.uint8)
    rgb[~np.isfinite(h)] = 60
    return rgb


def chip(site: str, x: float, y: float, off: tuple[float, float], path_rgb: Path,
         path_chm: Path, rgb_src: Path, chm_src: Path) -> None:
    from PIL import Image
    h = CHIP_HALF
    q = int(CHIP_PX / (2 * h))
    a = read_drone(rgb_src, x - h, y + h, int(2 * h), int(2 * h), q, off, "bilinear")
    Image.fromarray(np.moveaxis(a[:3], 0, -1).astype(np.uint8)).save(
        path_rgb.with_suffix(".tmp.jpg"), quality=88)
    path_rgb.with_suffix(".tmp.jpg").replace(path_rgb)
    try:
        c = read_drone(chm_src, x - h, y + h, int(2 * h), int(2 * h), q, off, "bilinear")[0].astype(np.float32)
        c[(c < -5) | (c > 80)] = np.nan
    except Exception as e:  # noqa: BLE001  corrupt tiles in some CHM mosaics
        logger.warning("CHM unreadable for %s (%s): grey chip", path_chm.name, e)
        c = np.full((CHIP_PX, CHIP_PX), np.nan, np.float32)
    Image.fromarray(chm_colour(c)).save(path_chm.with_suffix(".tmp.jpg"), quality=88)
    path_chm.with_suffix(".tmp.jpg").replace(path_chm)


def chip_key(site: str, x: float, y: float) -> str:
    return f"{site}_{x:.1f}_{y:.1f}"


def build(a: argparse.Namespace) -> int:
    out = a.out
    info = pd.read_csv(out / "sites.csv").set_index("site")
    C = pd.read_csv(out / "cells.csv")
    X = pd.read_csv(out / "pixels.csv")
    (out / "chips").mkdir(exist_ok=True)
    C["chip"] = [chip_key(r.site, r.x, r.y) for r in C.itertuples()]
    X["chip"] = [chip_key(r.site, r.x, r.y) for r in X.itertuples()]
    S = pd.read_csv(out / "subs.csv") if (out / "subs.csv").exists() else pd.DataFrame(columns=["sub_id", "site", "x", "y"])
    S["chip"] = [chip_key(r.site, r.x, r.y) for r in S.itertuples()]
    Dd = pd.read_csv(out / "drys.csv") if (out / "drys.csv").exists() else pd.DataFrame(columns=["dry_id", "site", "x", "y"])
    Dd["chip"] = [chip_key(r.site, r.x, r.y) for r in Dd.itertuples()]
    jobs = list({(r.chip, r.site, r.x, r.y) for df in (C, X, S, Dd) for r in df.itertuples()})

    def work(j):
        i, s, x, y = j
        pr, pc = out / "chips" / f"{i}_rgb.jpg", out / "chips" / f"{i}_chm.jpg"
        if pr.exists() and pc.exists():
            return
        chip(s, x, y, (info.offset_e[s], info.offset_n[s]), pr, pc,
             UAS / "RGB" / info.rgb[s], UAS / "CHM" / info.chm[s])

    t0 = time.time()
    with ThreadPoolExecutor(a.workers) as ex:
        for k, _ in enumerate(ex.map(work, jobs), 1):
            if k % 50 == 0:
                logger.info("  %d/%d chips (%.1f min)", k, len(jobs), (time.time() - t0) / 60)
    rng = np.random.RandomState(a.seed)
    qa_c = set(C.cell_id.sample(frac=a.qa_frac, random_state=rng))
    # extra QA cells (2026-12-30) from fully labelled strata without QA yet, so repeat
    # pairs don't wait on new main labels; a separate draw keeps the original 10% set fixed
    pool = C[~C.cell_id.isin(qa_c) & C.stratum.isin(QA_EXTRA_STRATA)]
    qa_c |= set(pool.cell_id.sample(n=min(a.qa_extra_cells, len(pool)),
                                    random_state=np.random.RandomState(a.seed + 7)))
    qa_p = set(X.pixel_id.sample(frac=a.qa_frac, random_state=rng))
    qa_s = set(S.sub_id.sample(frac=a.qa_frac, random_state=np.random.RandomState(a.seed + 3)))
    qa_d = set(Dd.dry_id.sample(frac=a.qa_frac, random_state=np.random.RandomState(a.seed + 11)))

    def clean(d):
        return {k: (None if isinstance(v, float) and not np.isfinite(v) else
                    (round(v, 3) if isinstance(v, float) else v)) for k, v in d.items()}

    data = dict(
        built=time.strftime("%Y-%m-%d %H:%M"), chip_half=CHIP_HALF, chip_px=CHIP_PX,
        point_offsets=POINT_OFFSETS, cell_labels=CELL_LABELS, pixel_labels=PIXEL_LABELS,
        sub_offsets=SUB_OFFSETS, sub_labels=SUB_LABELS,
        subs=[clean(dict(r._asdict(), qa=r.sub_id in qa_s)) for r in S.itertuples(index=False)],
        drys=[clean(dict(r._asdict(), qa=r.dry_id in qa_d)) for r in Dd.itertuples(index=False)],
        # labels are keyed by dry_id; a resample reuses ids, so the page drops Task D labels
        # saved against another sample (Tasks A-C untouched)
        dry_version=(__import__("hashlib").md5((out / "drys.csv").read_bytes()).hexdigest()[:10]
                     if (out / "drys.csv").exists() else ""),
        cells=[clean(dict(r._asdict(), qa=r.cell_id in qa_c)) for r in C.drop(columns=[]).itertuples(index=False)],
        pixels=[clean(dict(r._asdict(), qa=r.pixel_id in qa_p)) for r in X.itertuples(index=False)],
        sites=info.reset_index()[["site", "offset_e", "offset_n", "r_best"]].to_dict("records"))
    for rec in data["cells"] + data["pixels"] + data["subs"] + data["drys"]:
        for k, v in list(rec.items()):
            if isinstance(v, (np.integer, np.bool_)):
                rec[k] = v.item()
    (out / "data.js").write_text("window.DRONE_DATA = " +
                                 json.dumps(data, separators=(",", ":"), allow_nan=False) + ";\n")
    shutil.copy(TEMPLATE, out / "index.html")
    logger.info("Wrote %s (%d cells, %d pixels, %d substrate pixels; QA %d + %d + %d)", out / "index.html",
                len(C), len(X), len(S), len(qa_c), len(qa_p), len(qa_s))
    logger.info("  Task D: %d dryland cells, QA %d", len(Dd), len(qa_d))
    return 0


# ---------------------------------------------------------------- apply

def apply(a: argparse.Namespace) -> int:
    out = a.out
    lab = pd.concat([pd.read_csv(f) for f in a.labels], ignore_index=True)
    lab["saved_at"] = pd.to_datetime(lab.saved_at)
    lab = lab.sort_values("saved_at").drop_duplicates(["task", "item_id", "point", "pass"], keep="last")
    C = pd.read_csv(out / "cells.csv")
    X = pd.read_csv(out / "pixels.csv")
    cl = lab[(lab.task == "cell") & (lab["pass"] == "main")]
    cnt = cl.pivot_table(index="item_id", columns="label", values="point", aggfunc="count", fill_value=0)
    for k in CELL_LABELS.values():
        if k not in cnt:
            cnt[k] = 0
    n = cnt.sum(axis=1)
    fr = cnt.div(n, axis=0).add_prefix("drone_")
    fr["n_points"] = n
    sunlit = n - cnt["shadow"] - cnt["other"]
    for k in ("gv", "dryland_shrub", "npv", "soil", "rock"):
        fr[f"drone_{k}_sunlit"] = cnt[k] / sunlit.replace(0, np.nan)
    fr["drone_gv_all_sunlit"] = fr.drone_gv_sunlit + fr.drone_dryland_shrub_sunlit
    res = C.merge(fr, left_on="cell_id", right_index=True, how="left")
    res.to_csv(out / f"drone_cells_{a.year}.csv", index=False)
    done = res.n_points.eq(len(POINT_OFFSETS) ** 2).sum()
    logger.info("cells: %d of %d fully labelled -> %s", done, len(C), out / f"drone_cells_{a.year}.csv")
    pl = lab[(lab.task == "pixel") & (lab["pass"] == "main")][["item_id", "label", "note"]]
    resp = X.merge(pl.rename(columns={"item_id": "pixel_id"}), on="pixel_id", how="left")
    resp.to_csv(out / f"drone_pixels_{a.year}.csv", index=False)
    logger.info("pixels: %d of %d labelled: %s", resp.label.notna().sum(), len(X),
                resp.label.value_counts().to_dict())
    if (out / "subs.csv").exists():
        S = pd.read_csv(out / "subs.csv")
        sl = lab[(lab.task == "sub") & (lab["pass"] == "main")]
        cnt = sl.pivot_table(index="item_id", columns="label", values="point", aggfunc="count", fill_value=0)
        for k in SUB_LABELS.values():
            if k not in cnt:
                cnt[k] = 0
        n = cnt.sum(axis=1)
        fr = cnt.div(n, axis=0).add_prefix("drone_")
        fr["n_points"] = n
        sunlit = n - cnt["shadow"] - cnt["other"]
        for k in ("gv", "litter", "wood", "soil", "rock", "lichen"):
            fr[f"drone_{k}_sunlit"] = cnt[k] / sunlit.replace(0, np.nan)
        notes = sl.groupby("item_id").note.last()
        res = S.merge(fr, left_on="sub_id", right_index=True, how="left").merge(
            notes.rename("note"), left_on="sub_id", right_index=True, how="left")
        res.to_csv(out / f"drone_substrate_{a.year}.csv", index=False)
        logger.info("substrate pixels: %d of %d fully labelled -> %s",
                    res.n_points.eq(len(SUB_OFFSETS) ** 2).sum(), len(S), out / f"drone_substrate_{a.year}.csv")
    if (out / "drys.csv").exists():
        Dd = pd.read_csv(out / "drys.csv")
        dl = lab[(lab.task == "dry") & (lab["pass"] == "main")]
        cnt = dl.pivot_table(index="item_id", columns="label", values="point", aggfunc="count", fill_value=0)
        for k in CELL_LABELS.values():
            if k not in cnt:
                cnt[k] = 0
        n = cnt.sum(axis=1)
        fr = cnt.div(n, axis=0).add_prefix("drone_")
        fr["n_points"] = n
        sunlit = n - cnt["shadow"] - cnt["other"]
        for k in ("gv", "dryland_shrub", "npv", "soil", "rock"):
            fr[f"drone_{k}_sunlit"] = cnt[k] / sunlit.replace(0, np.nan)
        res = Dd.merge(fr, left_on="dry_id", right_index=True, how="left")
        res.to_csv(out / f"drone_dryland_cells_{a.year}.csv", index=False)
        logger.info("dryland cells: %d of %d fully labelled -> %s", res.n_points.eq(len(POINT_OFFSETS) ** 2).sum(),
                    len(Dd), out / f"drone_dryland_cells_{a.year}.csv")
    # QA agreement
    q = lab[lab["pass"] == "qa"]
    if len(q):
        m = q.merge(lab[lab["pass"] == "main"], on=["task", "item_id", "point"], suffixes=("_qa", ""))
        for t, g in m.groupby("task"):
            logger.info("QA %s: %d repeats, agreement %.0f%%", t, len(g), 100 * (g.label == g.label_qa).mean())
    return 0


# ---------------------------------------------------------------- cli

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--out", type=Path, default=Path("data/derived/drone_review"))
    p.add_argument("--seed", type=int, default=2025)
    p.add_argument("--log-level", default="INFO")
    sp = p.add_subparsers(dest="cmd", required=True)
    pr = sp.add_parser("prepare")
    pr.add_argument("--sites", nargs="*")
    pr.add_argument("--workers", type=int, default=4)
    pr.add_argument("--redo", action="store_true")
    sa = sp.add_parser("sample")
    sa.add_argument("--n-plot-soil", type=int, default=20)
    sa.add_argument("--n-plot-npv", type=int, default=10)
    sa.add_argument("--n-plot-low", type=int, default=10)
    sa.add_argument("--n-mixed", type=int, default=25)
    sa.add_argument("--n-dryland", type=int, default=30)
    sa.add_argument("--n-random", type=int, default=25)
    sa.add_argument("--min-per-site", type=int, default=4)
    sa.add_argument("--n-pixels", type=int, default=360)
    sa.add_argument("--n-dryland-pool", type=int, default=600,
                    help="Dryland candidate cells whose shrub cover is measured for the tertiles.")
    sd = sp.add_parser("sample-dry")
    sd.add_argument("--n-dry-per-stratum", type=int, default=5, help="Cells per split x stratum (9 strata).")
    sd.add_argument("--min-dist", type=float, default=6.0, help="Min spacing (m), also from Task A cells.")
    sd.add_argument("--chm-max", type=float, default=2.0, help="Max lidar CHM (m) anywhere in the 3x3 cell.")
    sd.add_argument("--ndvi-min", type=float, default=0.15)
    sd.add_argument("--ndvi-max", type=float, default=0.80)
    ss = sp.add_parser("sample-sub")
    ss.add_argument("--n-sub-stratum", type=int, default=12, help="Task C pixels per domain x stratum.")
    ss.add_argument("--n-soil-cand-per-site", type=int, default=2)
    bu = sp.add_parser("build")
    bu.add_argument("--workers", type=int, default=8)
    bu.add_argument("--qa-frac", type=float, default=0.10)
    bu.add_argument("--qa-extra-cells", type=int, default=8,
                    help="Extra QA cells from labelled strata on top of --qa-frac.")
    ap = sp.add_parser("apply")
    ap.add_argument("labels", type=Path, nargs="+")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    return {"prepare": prepare, "sample": sample, "sample-sub": sample_sub, "sample-dry": sample_dry, "build": build, "apply": apply}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
