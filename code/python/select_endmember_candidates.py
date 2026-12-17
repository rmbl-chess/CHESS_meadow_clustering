#!/usr/bin/env python
"""
select_endmember_candidates.py — rule-based candidate pixels for the
spectral-unmixing endmember library (green vegetation, soil/rock, NPV,
water, snow; dark = photometric shade, which needs no candidates).

Stage 1 of the endmember workflow (docs/unmixing_plan.md):
  1. THIS SCRIPT: find near-pure 1 m pixels per class from cheap layers ->
     a GeoPackage for review in QGIS (reviewers delete bad points and may
     add polygons, fed back with --polygons).
  2. extract spectra at the reviewed candidates (cube read, Hub).
  3. prune each class bundle (EAR / MASA / CoB) -> endmember library.

Inputs, all on the shared 1 m grid (origin 316000 / 4327000, EPSG:32613):
  - indices_v1 and qa_v1 from generate_aop_products.py: staged 1 km tiles if
    present, else a window of the assembled COG
  - CHESS25 lidar CHM and DTM (1 m, public)
  - SDP R3D018 Basic Landcover (UG, 1 m, NAIP 2017/2019 + 2019 lidar): used to
    stratify and to exclude buildings / pavement, never as the sole rule

Rules (sunlit pixels; thresholds set from index quantiles by landcover class
on 10 CRBU 2025 tiles, 2026-12-15 — see RULES):
  gv       conifer / deciduous tree / shrub / herb, by landcover + CHM,
           NDVI high for that life form; herb_alpine (>= 3500 m, NDVI >= 0.75)
  soil     (r4) NDVI <= 0.25, ARVI <= 0.05, CAI <= 0, NDLI <= 0.005, not dark,
           CHM < 0.5; subclasses soil_open (non-bare landcover), soil_bare (rock /
           bare landcover), soil_alpine (>= 3500 m, any landcover), so the
           per-tile cap keeps low-elevation soils from being swamped by talus
  npv      (r4) NDVI <= 0.35, CAI >= 0.010, ARVI >= 0, NDLI >= 0.005 (ground) or
           >= 0 (wood); subclasses wood (forest, CHM >= 2, slope <= 40: snags),
           litter (non-bare landcover, CHM < 0.5, < 3500 m), litter_alpine (same,
           >= 3500 m), lichen_rock (rock / bare landcover: in-situ lichen shares
           the litter index signature, so kept apart for stage 4), and wood_crown
           (--dead-crowns: sunlit pixels in mapped dead crowns, NDVI <= 0.4)
           Thresholds from the 2025 in-situ ASD targets (ingest_insitu_spectra.py):
           bare soil and rock never have CAI > 0 or NDLI > 0.004.
  water    landcover water, L2 <= 0.4, NDVI <= 0.1 (sunlit not required)
  snow     |NDVI| < 0.1, L2 >= 4, NDWI(860/1240) >= 0.4 (snow is far darker
           at 1240 nm than at 860; rock and roofs have NDWI < 0)
r2 (2026-12-15) re-checked these on 132 tiles spread over CRBU 2025, by
landcover and elevation band.
  shade    (diagnostic only) not sunlit, L2 <= 0.5: checks whether a zero
           shade endmember is adequate
All classes exclude pixels within 15 m of landcover buildings / pavement
(dist_built_m is kept for review); NPV wood must be in forest landcover. A pixel
must pass its rule over its whole 3x3 neighbourhood (plus-shaped for NPV
wood, which is narrow) so edge and misregistered pixels drop out. Candidates
are thinned to at most one per --spacing m cell and --per-tile per class.
shade_n3 (0-8) and shade_frac5 (0-1) count shaded neighbours in the 3x3 / 5x5
window, centre excluded. The JPL mask flags cast shadow only, so forest pixels
nearly always border shade; spectra showed only a ~10% brightness drop with
more shaded neighbours (2026-12-17), so these are for review and pruning, not a
filter.

Output: <out-dir>/endmember_candidates_<D>_<Y>.gpkg (layer "candidates":
class, subclass, source, x_utm, y_utm, tile, indices, QA, chm, landcover)
and a counts CSV. point_id is unique and the columns match what
extract_year_effect_spectra.py reads (point_id, x_utm, y_utm).

Usage (repo root; reads public data, no credentials needed):
  python code/python/select_endmember_candidates.py --year 2025 --domains CRBU \\
      --tile-sample 40
  # after review, add hand-drawn polygons (field "class", optional "subclass"):
  python code/python/select_endmember_candidates.py --year 2025 --domains CRBU \\
      --tile-sample 40 --polygons review_polygons.gpkg

Required: numpy pandas scipy rasterio fiona shapely boto3
"""

from __future__ import annotations

import argparse
import logging
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from rasterio.windows import from_bounds
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_acquisition_covariates import GDAL_ENV  # noqa: E402

logger = logging.getLogger("select_endmember_candidates")
# transient S3 HTTP errors under parallel reads otherwise surface as "not a
# supported format" (env, not rasterio.Env: worker threads don't inherit Env)
for _k, _v in (("GDAL_HTTP_MAX_RETRY", "5"), ("GDAL_HTTP_RETRY_DELAY", "2")):
    os.environ.setdefault(_k, _v)

BUCKET = "rmbl-chess-data"
HTTP = "https://rmbl-chess-data.s3.us-east-2.amazonaws.com"
DERIVED = "AOP/spectrometer/derived"
CHM_URL = HTTP + "/AOP/lidar/CHESS25_{d}_CHM_1m_{v}.tif"
DTM_URL = HTTP + "/AOP/lidar/CHESS25_{d}_DTM_1m_{v}.tif"
LIDAR_VERSION = {"CRBU": "v3", "ALMO": "v2", "UPTA": "v2"}
# SDP R3D018 Basic Landcover (Upper Gunnison, 1 m)
LANDCOVER_URL = ("https://rmbl-sdp.s3.us-east-2.amazonaws.com/data_products/released/"
                 "release3/UG_landcover_1m_v4.tif")
LC_NAMES = {1: "evergreen", 2: "deciduous_tree", 3: "meadow", 4: "water", 5: "snow_ice",
            6: "rock_bare_sparse", 7: "building", 8: "paved", 9: "irrigated",
            10: "deciduous_shrub", 11: "evergreen_understory", 12: "deciduous_understory"}
BUILT = (7, 8)
FOREST = (1, 2, 11, 12)
BUILT_BUFFER_M = 15        # roofs, lots and roads cluster around mapped buildings
TILE = 1000
RULE_VERSION = "r4-2026-12-17"
ALPINE_M = 3500           # above: alpine turf greenness, lichen-on-rock risk

# r4 (2026-12-17), from the 2025 in-situ ASD targets (ingest_insitu_spectra.py):
# - bare soil and rock: CAI <= -0.005 and NDLI <= 0.004 (90th pct), ARVI <= 0.07;
#   local soils have NDVI 0.14-0.24, so r1-r3's NDVI <= 0.12 kept 0 of 29 soils
#   (rock only). The r4 soil rule keeps 86% of soils, 94% of rock, no NPV or leaves.
# - NPV: ARVI is a weak NPV test (litter -0.07..0.29), so r3's ARVI >= 0.10 floor
#   kept 9% of in-situ litter. CAI + NDLI do the soil/rock rejection instead
#   (1 of 17 rock targets passes). Lichen shares the litter signature on every
#   index, so NPV-like pixels on rock landcover are kept apart (lichen_rock).
def npv_spectral(L: dict, ndvi_max: float, cai_min: float, ndli_min: float) -> np.ndarray:
    return ((L["ndvi"] <= ndvi_max) & (L["cai"] >= cai_min) & (L["ndli"] >= ndli_min)
            & (L["arvi"] >= 0))


def soil_spectral(L: dict) -> np.ndarray:
    return ((L["ndvi"] <= 0.25) & (L["arvi"] <= 0.05) & (L["cai"] <= 0) & (L["ndli"] <= 0.005)
            & (L["l2_norm"] >= 1.0) & (L["chm"] < 0.5) & ~np.isin(L["lc"], (4, 5)))



# dead-tree crowns (--dead-crowns): pixel centre inside a mapped standing-dead crown,
# sunlit, tall, and low NDVI (the dead part of the crown, not green neighbours)
CROWN_NDVI_MAX = 0.40
CROWN_CHM_MIN = 2.0


# class -> subclass -> rule. Each rule is a function of the layer dict L
# (indices by name, qa by name, chm, lc). Thresholds: see module docstring.
RULES = {
    "gv": {
        "conifer": lambda L: (L["lc"] == 1) & (L["chm"] >= 3) & (L["ndvi"] >= 0.78),
        "deciduous_tree": lambda L: (L["lc"] == 2) & (L["chm"] >= 3) & (L["ndvi"] >= 0.88),
        "shrub": lambda L: (L["lc"] == 10) & (L["chm"] >= 0.5) & (L["ndvi"] >= 0.85),
        "herb": lambda L: np.isin(L["lc"], (3, 9)) & (L["chm"] < 0.3) & (L["ndvi"] >= 0.85),
        # alpine meadow NDVI 95th pct is 0.79 (3500-3800 m), so "herb" never reaches it
        "herb_alpine": lambda L: (L["lc"] == 3) & (L["chm"] < 0.3) & (L["dem"] >= ALPINE_M)
        & (L["ndvi"] >= 0.75),
    },
    "soil": {
        "soil_open": lambda L: soil_spectral(L) & (L["lc"] != 6) & (L["dem"] < ALPINE_M),
        "soil_bare": lambda L: soil_spectral(L) & (L["lc"] == 6) & (L["dem"] < ALPINE_M),
        "soil_alpine": lambda L: soil_spectral(L) & (L["dem"] >= ALPINE_M),
    },
    "npv": {
        # wood keeps NDLI >= 0: dead-crown pixels have NDLI 0.003-0.021 (10-90th pct)
        "wood": lambda L: npv_spectral(L, 0.35, 0.010, 0.0)
        & (L["chm"] >= 2) & np.isin(L["lc"], FOREST)    # snags; tall NPV elsewhere = roofs
        & (L["slope"] <= 40),                           # steep "tall" pixels = cliff CHM artifacts
        "litter": lambda L: npv_spectral(L, 0.35, 0.010, 0.005)
        & (L["chm"] < 0.5) & ~np.isin(L["lc"], (4, 5, 6)) & (L["dem"] < ALPINE_M),
        "litter_alpine": lambda L: npv_spectral(L, 0.35, 0.010, 0.005)
        & (L["chm"] < 0.5) & ~np.isin(L["lc"], (4, 5, 6)) & (L["dem"] >= ALPINE_M),
        # bare rock never has CAI > 0 in situ: NPV-like rock pixels are lichen or dry
        # plant mixtures; stage 4 labels them against the in-situ lichen targets
        "lichen_rock": lambda L: npv_spectral(L, 0.35, 0.010, 0.005)
        & (L["chm"] < 0.5) & (L["lc"] == 6),
    },
    "water": {
        "water": lambda L: (L["lc"] == 4) & (L["l2_norm"] <= 0.4) & (L["ndvi"] <= 0.1),
    },
    "snow": {
        # late-June snow is aged: L2 mostly 6-8; NDWI is bimodal (rock < 0, snow 0.5-0.8)
        "snow": lambda L: (np.abs(L["ndvi"]) < 0.1) & (L["l2_norm"] >= 4) & (L["ndwi"] >= 0.4),
    },
    "shade": {
        "shade_check": lambda L: (L["l2_norm"] <= 0.5) & ~np.isin(L["lc"], (4,)),
    },
}
NEEDS_SUNLIT = {"gv", "soil", "npv", "snow"}
SHADED_ONLY = {"shade"}
PLUS = ndimage.generate_binary_structure(2, 1)
SQUARE = np.ones((3, 3), bool)
STRUCT = {("npv", "wood"): PLUS}


# ---------------------------------------------------------------------------
# layer access
# ---------------------------------------------------------------------------
def staged_tiles(domain: str, year: int) -> list[tuple[int, int]]:
    """(E, N) of the indices tiles staged on S3 (anonymous listing)."""
    import boto3
    from botocore import UNSIGNED
    from botocore.config import Config
    c = boto3.client("s3", region_name="us-east-2", config=Config(signature_version=UNSIGNED))
    out = []
    for pg in c.get_paginator("list_objects_v2").paginate(
            Bucket=BUCKET, Prefix=f"{DERIVED}/tiles/indices_v1/{domain}/{year}/"):
        for o in pg.get("Contents", []):
            if o["Key"].endswith(".tif"):
                E, N = o["Key"][:-4].split("_")[-2:]
                out.append((int(E), int(N)))
    return sorted(out, key=lambda t: (t[1], t[0]))


def read_product(prod: str, domain: str, year: int, E: int, N: int) -> tuple[dict, bool]:
    """{band name: float32 array in real units} for one tile; staged tile, else COG window."""
    tile = f"{HTTP}/{DERIVED}/tiles/{prod}_v1/{domain}/{year}/{domain}_{year}_{prod}_{E}_{N}.tif"
    cog = f"{HTTP}/{DERIVED}/{prod}_v1/{domain}_{year}_{prod}_v1.tif"
    for url, windowed in ((tile, False), (cog, True)):
        try:
            with rasterio.open("/vsicurl/" + url) as s:
                win = from_bounds(E, N, E + TILE, N + TILE, s.transform) if windowed else None
                a = s.read(window=win, masked=True, boundless=windowed).astype("float32")
                a = a.filled(np.nan) * np.array(s.scales, "float32")[:, None, None]
                return dict(zip(s.descriptions, a)), True
        except rasterio.errors.RasterioIOError:
            continue
    return {}, False


def read_window(url: str, E: int, N: int, fill) -> np.ndarray:
    with rasterio.open("/vsicurl/" + url) as s:
        win = from_bounds(E, N, E + TILE, N + TILE, s.transform)
        return s.read(1, window=win, boundless=True, fill_value=fill)


# ---------------------------------------------------------------------------
# candidates for one tile
# ---------------------------------------------------------------------------
def thin(rr: np.ndarray, cc: np.ndarray, spacing: int, k: int, rng) -> np.ndarray:
    """Indices of at most k pixels, at most one per spacing x spacing cell."""
    if rr.size == 0:
        return rr
    order = rng.permutation(rr.size)
    cell = (rr[order] // spacing) * 10_000 + cc[order] // spacing
    _, first = np.unique(cell, return_index=True)
    keep = order[np.sort(first)]
    return keep[rng.permutation(keep.size)[:k]]


def tile_candidates(domain: str, year: int, E: int, N: int, a, polys) -> pd.DataFrame:
    """One tile, retried; a tile that keeps failing is logged and skipped."""
    for attempt in range(3):
        try:
            return _tile_candidates(domain, year, E, N, a, polys)
        except Exception as e:   # noqa: BLE001 — network reads; never kill the run
            err = e
            time.sleep(5 * (attempt + 1))
    if "all nodata" in str(err):   # persistent: the lidar / landcover extent ends here
        logger.info("%s %d %d_%d: %s (outside coverage); skipped", domain, year, E, N, err)
        return pd.DataFrame()
    logger.error("%s %d %d_%d: failed after 3 attempts (%s); skipped", domain, year, E, N, err)
    return pd.DataFrame({"_failed": [f"{E}_{N}"]})


def _tile_candidates(domain: str, year: int, E: int, N: int, a, polys) -> pd.DataFrame:
    idx, ok_i = read_product("indices", domain, year, E, N)
    qa, ok_q = read_product("qa", domain, year, E, N)
    if not (ok_i and ok_q):
        raise RuntimeError("indices/qa not readable (staged tile or COG)")
    L = {**idx, **qa}
    L["chm"] = read_window(CHM_URL.format(d=domain, v=LIDAR_VERSION[domain]), E, N,
                           np.nan).astype("float32")
    L["dem"] = read_window(DTM_URL.format(d=domain, v=LIDAR_VERSION[domain]), E, N,
                           np.nan).astype("float32")
    L["lc"] = read_window(LANDCOVER_URL, E, N, 0)
    # a read that fails silently comes back as nodata; seen once as an all-NaN qa
    # tile (every pixel "shaded"). Raise so tile_candidates retries it.
    has = np.isfinite(L["ndvi"])
    # qa shares the indices footprint; lidar / landcover may legitimately stop short
    # of it at the domain edge, so for those only zero overlap is suspicious.
    if has.sum() > 1000:
        if (np.isfinite(L["sunlit"]) & has).sum() < 0.5 * has.sum():
            raise RuntimeError("qa mostly nodata where indices are valid")
        for k, ok in (("chm", np.isfinite(L["chm"])), ("dem", np.isfinite(L["dem"])),
                      ("lc", L["lc"] > 0)):
            if not (ok & has).any():
                raise RuntimeError(f"{k} all nodata where indices are valid")
    valid = has & np.isfinite(L["chm"]) & (L["lc"] > 0)
    is_built = np.isin(L["lc"], BUILT)
    dist_built = (ndimage.distance_transform_edt(~is_built) if is_built.any()
                  else np.full(is_built.shape, np.inf, np.float32))
    built = dist_built <= BUILT_BUFFER_M
    sunlit = L["sunlit"] == 1
    # shaded neighbours (centre excluded), for review / pruning: the JPL mask flags
    # cast shadow only, so sunlit crown pixels often border their own shadow
    shaded = (L["sunlit"] == 0).astype("float32")
    shade_n3 = ndimage.convolve(shaded, np.ones((3, 3)), mode="constant") - shaded
    shade_frac5 = (ndimage.convolve(shaded, np.ones((5, 5)), mode="constant") - shaded) / 24
    base = valid & ~built
    rng = np.random.default_rng(E * 7919 + N + year)   # reproducible per tile
    rows = []

    def take(mask, cls, sub, source, poly_id, struct, spacing=None, k=None):
        # struct None: no 3x3 purity test (crown pixels: the crown polygon is the evidence)
        pure = mask if struct is None else ndimage.binary_erosion(mask, structure=struct,
                                                                  border_value=0)
        rr, cc = np.nonzero(pure)
        for j in thin(rr, cc, spacing or a.spacing, k or a.per_tile, rng):
            r, c = rr[j], cc[j]
            rec = dict(class_=cls, subclass=sub, source=source, polygon_id=poly_id,
                       x_utm=E + c + 0.5, y_utm=N + TILE - r - 0.5, tile=f"{E}_{N}",
                       landcover=LC_NAMES.get(int(L["lc"][r, c]), "none"),
                       chm=float(L["chm"][r, c]), dem=float(L["dem"][r, c]), n_pure=int(pure.sum()),
                       dist_built_m=float(min(dist_built[r, c], 9999)),
                       shade_n3=int(shade_n3[r, c]), shade_frac5=round(float(shade_frac5[r, c]), 3))
            for k in list(idx) + ["line_idx", "acq_doy", "cos_i", "slope", "aspect",
                                  "solar_zenith", "sunlit"]:
                rec[k] = float(L[k][r, c])
            rows.append(rec)

    with np.errstate(invalid="ignore"):
        for cls, subs in RULES.items():
            light = sunlit if cls in NEEDS_SUNLIT else (~sunlit if cls in SHADED_ONLY else True)
            for sub, rule in subs.items():
                take(base & light & rule(L), cls, sub, "rule", -1, STRUCT.get((cls, sub), SQUARE))
        crowns = [g for g in getattr(a, "_crowns", [])
                  if g.bounds[2] > E and g.bounds[0] < E + TILE
                  and g.bounds[3] > N and g.bounds[1] < N + TILE]
        if crowns:
            inc = rasterize([(g, 1) for g in crowns], out_shape=(TILE, TILE), fill=0,
                            dtype="uint8",
                            transform=rasterio.transform.from_origin(E, N + TILE, 1, 1)) == 1
            m = (inc & valid & sunlit & (L["ndvi"] <= CROWN_NDVI_MAX)
                 & (L["chm"] >= CROWN_CHM_MIN))
            take(m, "npv", "wood_crown", "crown", -1, None, spacing=1, k=10_000)
        if polys:
            shapes = [(g, i + 1) for i, (g, _, _) in enumerate(polys)]
            pid = rasterize(shapes, out_shape=(TILE, TILE), fill=0, dtype="int32",
                            transform=rasterio.transform.from_origin(E, N + TILE, 1, 1))
            for i, (_, cls, sub) in enumerate(polys):
                m = pid == i + 1
                if not m.any():
                    continue
                light = sunlit if cls in NEEDS_SUNLIT else True
                take(m & valid & light, cls, sub or "polygon", "polygon", i + 1, SQUARE)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
def load_polygons(path: Path) -> list:
    import fiona
    from shapely.geometry import mapping, shape
    out = []
    with fiona.open(path) as src:
        if "32613" not in str(src.crs):
            raise SystemExit(f"{path}: polygons must be in EPSG:32613 (got {src.crs})")
        for f in src:
            cls = f["properties"].get("class")
            if cls not in RULES:
                raise SystemExit(f"{path}: class {cls!r} not in {list(RULES)}")
            out.append((mapping(shape(f["geometry"])), cls, f["properties"].get("subclass")))
    logger.info("%d review polygons from %s", len(out), path)
    return out


def load_crowns(paths: list[Path]) -> list:
    """Dead-tree crown polygons (shapefiles / GeoPackages / folders of *_Crowns.shp), 2D."""
    import fiona
    from shapely.geometry import shape
    from shapely.ops import transform as stransform
    files = []
    for p in paths:
        files += sorted(p.glob("*_Crowns.shp")) if p.is_dir() else [p]
    out = []
    for f in files:
        with fiona.open(f) as src:
            if "32613" not in str(src.crs):
                raise SystemExit(f"{f}: crowns must be in EPSG:32613 (got {src.crs})")
            for ft in src:
                g = shape(ft["geometry"])
                if g.geom_type in ("Polygon", "MultiPolygon"):
                    out.append(stransform(lambda x, y, z=None: (x, y), g))
    logger.info("%d dead-tree crowns from %d files", len(out), len(files))
    return out


def write_gpkg(df: pd.DataFrame, path: Path) -> None:
    import fiona
    from fiona.crs import CRS
    df = df.rename(columns={"class_": "class"})
    props = {c: ("int" if pd.api.types.is_integer_dtype(df[c]) else
                 "float" if pd.api.types.is_float_dtype(df[c]) else "str") for c in df.columns}
    schema = {"geometry": "Point", "properties": props}
    path.unlink(missing_ok=True)
    with fiona.open(path, "w", driver="GPKG", layer="candidates", crs=CRS.from_epsg(32613),
                    schema=schema) as dst:
        dst.writerecords(
            {"geometry": {"type": "Point", "coordinates": (r["x_utm"], r["y_utm"])},
             "properties": {k: (None if (isinstance(v, float) and np.isnan(v)) else v)
                            for k, v in r.items()}}
            for r in df.to_dict("records"))


def run(a: argparse.Namespace) -> int:
    out_dir = Path(a.out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    polys = load_polygons(a.polygons) if a.polygons else []
    a._crowns = load_crowns(a.dead_crowns) if a.dead_crowns else []
    for dom in a.domains:
        tiles = [tuple(map(int, t.split("_"))) for t in a.tiles] if a.tiles \
            else staged_tiles(dom, a.year)
        if not tiles:
            logger.warning("%s %d: no staged indices tiles (and no --tiles)", dom, a.year)
            continue
        if a.tile_sample and len(tiles) > a.tile_sample:
            # spread the sample across the domain: every k-th tile in N/E order
            step = len(tiles) / a.tile_sample
            tiles = [tiles[int(i * step)] for i in range(a.tile_sample)]
        logger.info("%s %d: %d tiles", dom, a.year, len(tiles))
        with rasterio.Env(**GDAL_ENV), ThreadPoolExecutor(a.workers) as ex:
            parts = list(ex.map(lambda t: tile_candidates(dom, a.year, *t, a, polys), tiles))
        failed = [p["_failed"].iloc[0] for p in parts if "_failed" in p]
        if failed:
            logger.warning("%s %d: %d tiles skipped after retries (rerun with --tiles): %s",
                           dom, a.year, len(failed), " ".join(failed))
        ok = [p for p in parts if len(p) and "_failed" not in p]
        df = pd.concat(ok, ignore_index=True) if ok else pd.DataFrame()
        if df.empty:
            logger.warning("%s %d: no candidates", dom, a.year)
            continue
        df.insert(0, "point_id", np.arange(1, len(df) + 1))
        df.insert(1, "domain", dom); df.insert(2, "year", a.year)
        df["rule_version"] = RULE_VERSION
        path = out_dir / f"endmember_candidates_{dom}_{a.year}.gpkg"
        write_gpkg(df, path)
        counts = (df.groupby(["class_", "subclass", "source"])
                  .agg(n=("point_id", "size"), tiles=("tile", "nunique"))
                  .reset_index().rename(columns={"class_": "class"}))
        counts.to_csv(path.with_name(path.stem + "_counts.csv"), index=False)
        logger.info("%s -> %s\n%s", dom, path, counts.to_string(index=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--domains", nargs="+", default=["CRBU"])
    p.add_argument("--tiles", nargs="+", metavar="E_N", help="explicit tiles (default: staged)")
    p.add_argument("--tile-sample", type=int, default=40,
                   help="spread this many tiles across the domain (0 = all)")
    p.add_argument("--per-tile", type=int, default=25, help="max candidates per subclass per tile")
    p.add_argument("--spacing", type=int, default=20, help="min spacing (m) between candidates")
    p.add_argument("--polygons", type=Path, help="review polygons (fields: class, subclass)")
    p.add_argument("--dead-crowns", type=Path, nargs="+",
                   help="standing-dead crown polygons (files, or folders of *_Crowns.shp): "
                        "adds npv/wood_crown candidates (all qualifying pixels)")
    p.add_argument("--out-dir", default="data/derived/endmembers")
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    for noisy in ("botocore", "boto3", "urllib3", "rasterio", "fiona"):
        logging.getLogger(noisy).setLevel(max(logging.INFO, logging.getLogger().level))
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
