#!/usr/bin/env python
"""
generate_aop_products.py — 1 m derived products from the NEON AOP
spectrometer mosaics (icechunk store), STAGED tile-by-tile straight to S3
(or a local directory) as 1 km COGs. mosaic_aop_products.py then assembles
the shared single-file COG per (product, domain, year). Nothing large stays
on the Hub disk: each tile is written to --tmp-dir, uploaded, and deleted.

Products (--products, any subset):
  pca          20 classifier PCs of the per-pixel L2-normalized spectrum on
               the 348 retained bands (aop_classifier_pca.csv, matched by
               band_number). Int16, scale 1/16000 for every band: an
               L2-normalized spectrum bounds |PC| <= 2, so nothing clips, and
               quantization (~2e-5) is >10x below 1 m pixel noise (~3e-4).
               PCs are linear, so the 3x3 mean of 1 m PCs = the 3 m PC maps
               the classifier uses (generate_aop_pc_maps.py).
  indices      on RAW reflectance at 1 m (nearest band), shade NOT masked
               (use qa sunlit): the 11 Hub-tutorial indices (ndvi, ndwi, pri,
               ndgi, evi2, nirv, kndvi, arvi, evi, savi, ndli; same formulas
               as 04_spectral_indices.ipynb) plus the classifier's
               red_edge_slope (750-700)/dλ, cai and l2_norm (brightness over
               all 426 bands). Normalized differences equal the classifier's
               L2 versions; red_edge_slope / l2_norm and cai / l2_norm give
               the L2 ones.
  uncertainty  median over the retained bands of reflectance_uncertainty /
               reflectance (reflectance > 0.01). Reads the uncertainty cube
               too, so roughly doubles the read time per tile.
  qa           per-pixel acquisition QA (no reflectance read): line_idx,
               sunlit (mosaic shade mask), acq_doy (line start, UTC day
               fraction), solar_zenith / solar_azimuth (line start, tile
               centre), slope / aspect (Horn, from the CHESS25 1 m lidar DTM),
               cos_i, days_since_gup / rel_lai / lai_q95 (HLS 30 m, nearest;
               need {D}_{Y}_hls_stage_30m.tif in --acq-dir, else NaN). Float32.

Layout under --dest (s3://bucket/prefix or a local directory):
  tiles/<product>_<ver>/<D>/<Y>/<D>_<Y>_<product>_<E>_<N>.tif   staging tiles
  <product>_<ver>/product_metadata.json
  <product>_<ver>/<D>_<Y>_<product>_<ver>.tif   shared COG (mosaic_aop_products.py)
Resuming: re-running the same command skips tiles already staged (uploads are
atomic, and tiles with no valid pixels leave a zero-byte .empty marker), clears
temp dirs a killed run left behind, and refuses to continue if the product
definition (bands, scales, PCA basis) differs from the staged tiles'
product_metadata.json. --overwrite regenerates everything.

Hub usage (repo root; needs write access to the bucket, checked first):
  python code/python/generate_aop_products.py --year 2025 --domains CRBU \\
      --workers 4
  python code/python/generate_aop_products.py --year 2025 --domains CRBU --tile-limit 2 \\
      --dest /tmp/aop_test          # local dry run, no S3
  python code/python/mosaic_aop_products.py --year 2025 --domains CRBU   # assemble the COGs

Required packages: icechunk xarray zarr numpy pandas rasterio boto3
"""

from __future__ import annotations

import argparse
import hashlib
import datetime as dt
import json
import logging
import multiprocessing as mp
import resource
import os
import shutil
import subprocess
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin
from rasterio.warp import transform as warp_transform
from rasterio.windows import from_bounds

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_acquisition_covariates import (AOP_BASE, GDAL_ENV,  # noqa: E402
                                            parse_line_name, solar_position)
from generate_aop_pc_maps import list_tiles_s3, resolve_kept_bands  # noqa: E402
from extract_year_effect_spectra import open_aop_store  # noqa: E402

logger = logging.getLogger("generate_aop_products")

TILE = 1000
STRIP = 500                      # rows per read; = store chunk height
NO_DATA_SENTINEL = -9000.0
I16_NODATA = -32768
PC_SCALE = 1 / 16000
N_PC = 20
BUCKET_HTTP = "https://{bucket}.s3.us-east-2.amazonaws.com/{key}"
DTM_URL = ("/vsicurl/https://rmbl-chess-data.s3.us-east-2.amazonaws.com/AOP/lidar/"
           "CHESS25_{d}_DTM_1m_{v}.tif")
DTM_VERSION = {"CRBU": "v3", "ALMO": "v2", "UPTA": "v2"}

# name, kind, nm, scale, units. Order and formulas of the first 11 follow the
# Analysis Hub tutorial 04_spectral_indices.ipynb, so the shared product and the
# tutorial agree; red_edge_slope / cai / l2_norm are the classifier's extras.
INDEX_DEFS = [
    ("ndvi", "nd", (860, 660), 1e-4, "unitless"),
    ("ndwi", "nd", (860, 1240), 1e-4, "unitless"),
    ("pri", "nd", (531, 570), 1e-4, "unitless"),
    ("ndgi", "ndgi", (560, 660, 860), 1e-4, "unitless"),
    ("evi2", "evi2", (860, 660), 1e-4, "unitless"),
    ("nirv", "nirv", (860, 660), 1e-4, "reflectance"),
    ("kndvi", "kndvi", (860, 660), 1e-4, "unitless"),
    ("arvi", "arvi", (860, 660, 480), 1e-4, "unitless"),
    ("evi", "evi", (860, 660, 480), 1e-4, "unitless"),
    ("savi", "savi", (860, 660), 1e-4, "unitless"),
    ("ndli", "ndli", (1754, 1680), 1e-4, "unitless"),
    ("red_edge_slope", "slope", (750, 700), 2e-6, "reflectance / nm"),
    ("cai", "cai", (2000, 2200, 2100), 2e-5, "reflectance"),
    ("l2_norm", "l2", (), 1e-3, "reflectance (L2 over 426 bands)"),
]
INDEX_FORMULAS = {
    "nd": "(a - b) / (a + b)",
    "ndgi": "m = 2/3*R560 + 1/3*R860; (m - R660) / (m + R660)  (Yang et al. 2019)",
    "evi2": "2.5 (NIR - Red) / (NIR + 2.4 Red + 1)",
    "nirv": "NDVI * NIR",
    "kndvi": "tanh(NDVI^2)",
    "arvi": "(NIR - (2 Red - Blue)) / (NIR + (2 Red - Blue)), gamma = 1",
    "evi": "2.5 (NIR - Red) / (NIR + 6 Red - 7.5 Blue + 1)",
    "savi": "1.5 (NIR - Red) / (NIR + Red + 0.5)",
    "ndli": "(log(1/R1754) - log(1/R1680)) / (log(1/R1754) + log(1/R1680))",
    "slope": "(R750 - R700) / (wl750 - wl700)",
    "cai": "0.5 (R2000 + R2200) - R2100",
    "l2": "sqrt(sum R^2) over all bands",
}
QA_BANDS = [
    ("line_idx", "1-based index into <D>_<Y>_mosaic_glt.txt (see qa_lines CSV)"),
    ("sunlit", "1 sunlit, 0 shaded (NEON mosaic shade mask)"),
    ("acq_doy", "day of year + UTC fraction at the flight line's start"),
    ("solar_zenith", "deg, at line start, tile centre"),
    ("solar_azimuth", "deg clockwise from north"),
    ("slope", "deg, Horn, CHESS25 1 m lidar DTM"),
    ("aspect", "deg clockwise from north (downslope); NaN where slope = 0"),
    ("cos_i", "cosine of the solar incidence angle on the DTM surface"),
    ("days_since_gup", "acq_doy - HLS midGUP (30 m, nearest)"),
    ("rel_lai", "HLS LAI at acquisition relative to season q05..q95 (30 m)"),
    ("lai_q95", "HLS season peak LAI (30 m)"),
]


# ---------------------------------------------------------------------------
# destination (S3 or local)
# ---------------------------------------------------------------------------
class Dest:
    def __init__(self, dest: str):
        self.s3 = dest.startswith("s3://")
        if self.s3:
            b, _, p = dest[5:].partition("/")
            self.bucket, self.prefix = b, p.strip("/")
        else:
            self.root = Path(dest)
        self._client = None

    @property
    def client(self):
        if self._client is None:                     # one per process (not fork-safe)
            import boto3
            self._client = boto3.client("s3", region_name="us-east-2")
        return self._client

    def key(self, rel: str) -> str:
        return f"{self.prefix}/{rel}" if self.prefix else rel

    def url(self, rel: str) -> str:
        """Readable location for VRTs (public HTTPS for S3)."""
        if self.s3:
            return "/vsicurl/" + BUCKET_HTTP.format(bucket=self.bucket, key=self.key(rel))
        return str((self.root / rel).resolve())

    def put(self, local: Path, rel: str, content_type: str) -> None:
        if self.s3:
            self.client.upload_file(str(local), self.bucket, self.key(rel),
                                    ExtraArgs={"ContentType": content_type})
        else:
            out = self.root / rel
            out.parent.mkdir(parents=True, exist_ok=True)
            part = out.with_name(out.name + ".part")     # a killed copy never looks complete
            shutil.copyfile(local, part)
            os.replace(part, out)

    def get_text(self, rel: str) -> str | None:
        if not self.s3:
            f = self.root / rel
            return f.read_text() if f.exists() else None
        try:
            return self.client.get_object(Bucket=self.bucket,
                                          Key=self.key(rel))["Body"].read().decode()
        except self.client.exceptions.NoSuchKey:
            return None

    def existing(self, rel_dir: str) -> set[str]:
        if not self.s3:
            d = self.root / rel_dir
            return ({p.name for p in d.iterdir() if p.name.endswith((".tif", EMPTY_SUFFIX))}
                    if d.exists() else set())
        names = set()
        pag = self.client.get_paginator("list_objects_v2")
        for page in pag.paginate(Bucket=self.bucket, Prefix=self.key(rel_dir) + "/"):
            names.update(o["Key"].rsplit("/", 1)[-1] for o in page.get("Contents", []))
        return names

    def check_write(self) -> None:
        if not self.s3:
            self.root.mkdir(parents=True, exist_ok=True)
            return
        k = self.key("_write_test")
        try:
            self.client.put_object(Bucket=self.bucket, Key=k, Body=b"ok")
            self.client.delete_object(Bucket=self.bucket, Key=k)
        except Exception as e:                                    # noqa: BLE001
            raise SystemExit(
                f"Cannot write to s3://{self.bucket}/{self.prefix}: {e!r}\n"
                "The Hub's default credentials need s3:PutObject/ListBucket on this "
                "prefix (or set AWS_PROFILE / AWS_ACCESS_KEY_ID for a writer). "
                "Use --dest <local dir> for a dry run.") from e


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def write_cog(path: Path, arr: np.ndarray, left: float, top: float, names: list[str],
              dtype: str, nodata, scales=None, tags=None) -> None:
    prof = dict(driver="COG", width=arr.shape[2], height=arr.shape[1], count=arr.shape[0],
                dtype=dtype, crs="EPSG:32613", transform=from_origin(left, top, 1, 1),
                nodata=nodata, compress="ZSTD", level=9, blocksize=512,
                predictor=3 if dtype == "float32" else 2,
                overview_resampling="average", num_threads=2)
    with rasterio.open(path, "w", **prof) as dst:
        dst.write(arr)
        for i, n in enumerate(names, 1):
            dst.set_band_description(i, n)
        if scales is not None:
            dst.scales = tuple(float(s) for s in scales)
            dst.offsets = tuple(0.0 for _ in scales)
        if tags:
            dst.update_tags(**tags)


def to_i16(x: np.ndarray, scale: float) -> np.ndarray:
    q = np.round(x / scale)
    q = np.clip(q, -32767, 32767)
    return np.where(np.isfinite(x), q, I16_NODATA).astype(np.int16)


def horn(dem: np.ndarray, res: float = 1.0):
    """dem with a 1-px halo -> slope, aspect (deg) on the interior."""
    a, b, c = dem[:-2, :-2], dem[:-2, 1:-1], dem[:-2, 2:]
    d, f = dem[1:-1, :-2], dem[1:-1, 2:]
    g, h, i = dem[2:, :-2], dem[2:, 1:-1], dem[2:, 2:]
    dzdc = ((c + 2 * f + i) - (a + 2 * d + g)) / (8 * res)       # +east
    dzdr = ((g + 2 * h + i) - (a + 2 * b + c)) / (8 * res)       # +south
    gx, gy = dzdc, -dzdr                                          # dz/dE, dz/dN
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    aspect = np.degrees(np.arctan2(-gx, -gy)) % 360
    aspect = np.where((gx == 0) & (gy == 0), np.nan, aspect)
    return slope, aspect


def git_commit() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True, cwd=Path(__file__).parent).stdout.strip()
    except Exception:                                             # noqa: BLE001
        return ""


# ---------------------------------------------------------------------------
# per-tile work
# ---------------------------------------------------------------------------
_G: dict = {}


# Per-worker budget, GB. Measured on the Hub (2026-12-15, after the in-place
# rewrite): workers peak at ~5.5 GB with all four products; +0.5 GB margin.
WORKER_GB = {"base": 4.5, "uncertainty": 1.5}
MAIN_GB = 3.0


def memory_limit_bytes() -> int | None:
    """The container's memory limit (cgroup v2 / v1), else physical RAM."""
    for f in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        try:
            v = Path(f).read_text().strip()
            if v.isdigit() and int(v) < 1 << 60:
                return int(v)
        except OSError:
            pass
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError):
        return None


def safe_workers(requested: int, products: list[str]) -> int:
    lim = memory_limit_bytes()
    cube = {"pca", "indices", "uncertainty"} & set(products)
    if lim is None or not cube:
        return requested
    per = WORKER_GB["base"] + (WORKER_GB["uncertainty"] if "uncertainty" in products else 0)
    cap = max(1, int((0.85 * lim / 1e9 - MAIN_GB) / per))
    if requested > cap:
        logger.warning("--workers %d needs ~%.0f GB but the memory limit is %.0f GB; "
                       "using %d workers (~%.1f GB each)", requested,
                       requested * per + MAIN_GB, lim / 1e9, cap, per)
        return cap
    logger.info("memory limit %.0f GB: %d workers x ~%.1f GB fits", lim / 1e9, requested, per)
    return requested


def peak_rss_gb() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e9 if sys.platform == "darwin" else r / 1e6


def _init(state: dict) -> None:
    for k, v in GDAL_ENV.items():
        os.environ.setdefault(k, str(v))
    _G.update(state)
    _G["dest"] = Dest(state["dest_str"])


def tile_dir(spec: dict, domain: str, year: int) -> str:
    return f"tiles/{spec['dir']}/{domain}/{year}"


EMPTY_SUFFIX = ".empty"   # zero-byte marker: tile has no valid pixels for this product


def tile_done(d: dict, prod: str, E: int, N: int) -> bool:
    n = tile_name(d, prod, E, N)
    have = d["existing"].get(prod, set())
    return n in have or n + EMPTY_SUFFIX in have


def tile_name(d: dict, prod: str, E: int, N: int) -> str:
    return f"{d['domain']}_{d['year']}_{prod}_{E}_{N}.tif"


def index_value(kind: str, r: list[np.ndarray], nms: tuple, d: dict,
                norm: np.ndarray) -> np.ndarray:
    """One index from its input bands r (ordered as nms in INDEX_DEFS)."""
    if kind == "nd":
        return (r[0] - r[1]) / (r[0] + r[1])
    if kind in ("evi2", "nirv", "kndvi", "savi", "arvi", "evi"):
        nir, red = r[0], r[1]
        if kind == "evi2":
            return 2.5 * (nir - red) / (nir + 2.4 * red + 1.0)
        if kind == "savi":
            return 1.5 * (nir - red) / (nir + red + 0.5)
        if kind == "nirv":
            return (nir - red) / (nir + red) * nir
        if kind == "kndvi":
            return np.tanh(((nir - red) / (nir + red)) ** 2)
        blue = r[2]
        if kind == "arvi":
            rb = 2 * red - blue
            return (nir - rb) / (nir + rb)
        return 2.5 * (nir - red) / (nir + 6.0 * red - 7.5 * blue + 1.0)
    if kind == "ndgi":
        alpha = (860 - 660) / (860 - 560)
        m = alpha * r[0] + (1 - alpha) * r[2]
        return (m - r[1]) / (m + r[1])
    if kind == "ndli":
        la, lb = np.log(1 / r[0]), np.log(1 / r[1])
        return (la - lb) / (la + lb)
    if kind == "slope":
        return (r[0] - r[1]) / (d["wl"][d["band_of"][nms[0]]] - d["wl"][d["band_of"][nms[1]]])
    if kind == "cai":
        return 0.5 * (r[0] + r[1]) - r[2]
    return norm


def cube_products(d: dict, E: int, N: int) -> dict[str, np.ndarray]:
    """pca / indices / uncertainty arrays (bands, 1000, 1000) for one tile."""
    if "ds" not in d:
        d["ds"] = open_aop_store(d["domain"], d["year"])
    ds = d["ds"]
    want = set(d["products"])
    out = {}
    if "pca" in want:
        out["pca"] = np.full((N_PC, TILE, TILE), np.nan, np.float32)
    if "indices" in want:
        out["indices"] = np.full((len(INDEX_DEFS), TILE, TILE), np.nan, np.float32)
    if "uncertainty" in want:
        out["uncertainty"] = np.full((1, TILE, TILE), np.nan, np.float32)
    if not out:
        return out
    top = N + TILE
    xs = slice(E, E + TILE)
    for r0 in range(0, TILE, STRIP):
        ys = slice(top - r0, top - r0 - STRIP)
        sub = ds.reflectance.sel(northing=ys, easting=xs)
        if sub.sizes["northing"] == 0 or sub.sizes["easting"] == 0:
            continue
        # place by coordinates (tile edges at the mosaic boundary may be short)
        ri = (top - 0.5 - sub["northing"].values).round().astype(int)
        ci = (sub["easting"].values - E - 0.5).round().astype(int)
        # memory: one strip is ~0.9 GB (426 x 500 x 1000 float32); work in place
        # and keep temporaries to single bands, so the worker peak stays ~2x that
        arr = np.require(sub.transpose("wavelength", "northing", "easting").values,
                         np.float32, ["C", "W"])
        bad = arr <= NO_DATA_SENTINEL
        valid = ~bad[d["kept"]].any(axis=0)
        arr[bad] = 0.0              # invalid -> 0: drops out of the norm and the PC matmul
        del bad
        norm = np.sqrt(np.einsum("bij,bij->ij", arr, arr))
        valid &= norm > 0
        R2, C2 = np.ix_(ri, ci)
        if "pca" in out:
            # L'(x/|x| - c) = (L'x)/|x| - L'c; Lfull has zero rows for dropped bands
            nb, h, w = arr.shape
            with np.errstate(invalid="ignore", divide="ignore"):
                pcs = (d["Lfull"].T @ arr.reshape(nb, -1)) / norm.reshape(1, -1) - d["Lc"][:, None]
            pcs[:, ~valid.ravel()] = np.nan
            out["pca"][:, R2, C2] = pcs.reshape(N_PC, h, w)
            del pcs
        if "indices" in out:
            b = lambda nm: arr[d["band_of"][nm]]                  # noqa: E731
            with np.errstate(invalid="ignore", divide="ignore"):
                for j, (name, kind, nms, _, _) in enumerate(INDEX_DEFS):
                    v = index_value(kind, [b(nm) for nm in nms], nms, d, norm)
                    out["indices"][j][R2, C2] = np.where(valid, v, np.nan)
        if "uncertainty" in out:
            u = np.require(ds.reflectance_uncertainty.sel(northing=ys, easting=xs).transpose(
                "wavelength", "northing", "easting").values, np.float32, ["C", "W"])
            ku = u[d["kept"]]
            del u
            with np.errstate(invalid="ignore", divide="ignore"):
                for i, bnd in enumerate(d["kept"]):            # band by band: no cube temps
                    r = arr[bnd]
                    ku[i] = np.where(r > 0.01, ku[i] / r, np.nan)
            out["uncertainty"][0][R2, C2] = np.where(valid, nanmedian0_inplace(ku), np.nan)
            del ku
        del arr
    return out


def nanmedian0_inplace(a: np.ndarray) -> np.ndarray:
    """np.nanmedian(a, axis=0) without its masked-array copies (sorts `a` in place)."""
    n = (~np.isnan(a)).sum(axis=0)
    a.sort(axis=0)                                            # NaNs sort last
    m = np.maximum(n, 1)[None]
    lo = np.take_along_axis(a, (m - 1) // 2, axis=0)[0]
    hi = np.take_along_axis(a, m // 2, axis=0)[0]
    return np.where(n > 0, 0.5 * (lo + hi), np.nan).astype(np.float32)
    return out


def qa_layers(d: dict, E: int, N: int) -> np.ndarray:
    left, top = E, N + TILE
    bounds = (left, N, left + TILE, top)
    with rasterio.open(d["glt_url"]) as glt, rasterio.open(d["shd_url"]) as shd:
        win = from_bounds(*bounds, transform=glt.transform).round_offsets().round_lengths()
        g = glt.read(3, window=win, boundless=True, fill_value=0)
        s = shd.read(1, window=win, boundless=True, fill_value=255)
    line = np.where(g > 0, g, 0).astype(int)
    valid = line > 0
    sunlit = np.where(valid & ((s == 0) | (s == 1)), s, np.nan).astype(np.float32)

    lon, lat = (np.asarray(v) for v in warp_transform(
        "EPSG:32613", "EPSG:4326", [left + TILE / 2], [top - TILE / 2]))
    fl = d["fl"]
    lut = {k: np.full(len(fl) + 1, np.nan) for k in ("doy", "sza", "saz")}
    for L in np.unique(line[valid]):
        if L > len(fl):
            continue
        row = fl.iloc[L - 1]
        z, a = solar_position(lat, lon, pd.Series([row["start"]]))
        lut["doy"][L], lut["sza"][L], lut["saz"][L] = row["acq_doy"], z[0], a[0]
    li = np.where(line <= len(fl), line, 0)
    acq, sza, saz = lut["doy"][li], lut["sza"][li], lut["saz"][li]

    with rasterio.open(d["dtm_url"]) as dem:
        w = from_bounds(left - 1, N - 1, left + TILE + 1, top + 1,
                        transform=dem.transform).round_offsets().round_lengths()
        z = dem.read(1, window=w, boundless=True, fill_value=np.nan).astype(np.float64)
        if dem.nodata is not None:
            z = np.where(z == dem.nodata, np.nan, z)
    slope, aspect = horn(z)
    zr, sr = np.deg2rad(sza), np.deg2rad(slope)
    asp0 = np.nan_to_num(aspect, nan=0.0)
    cos_i = np.cos(zr) * np.cos(sr) + np.sin(zr) * np.sin(sr) * np.cos(np.deg2rad(saz - asp0))

    st = d["stage"]
    if st is not None:
        t30 = st["transform"]; H30, W30 = st["midGUP"].shape
        xc = left + np.arange(TILE) + 0.5; yc = top - np.arange(TILE) - 0.5
        ci = np.floor((xc - t30.c) / t30.a).astype(int)
        ri = np.floor((yc - t30.f) / t30.e).astype(int)
        inside = ((ri >= 0) & (ri < H30))[:, None] & ((ci >= 0) & (ci < W30))[None, :]
        RR, CC = np.meshgrid(np.clip(ri, 0, H30 - 1), np.clip(ci, 0, W30 - 1), indexing="ij")
        s30 = lambda k: np.where(inside, st[k][RR, CC], np.nan)  # noqa: E731
        gup, rel, q95 = acq - s30("midGUP"), s30("rel_lai"), s30("lai_q95")
    else:
        gup = rel = q95 = np.full((TILE, TILE), np.nan)

    layers = [np.where(valid, line, np.nan), sunlit, acq, sza, saz, slope, aspect, cos_i,
              gup, rel, q95]
    out = np.stack([np.where(valid, x, np.nan) for x in layers]).astype(np.float32)
    return out


def process_tile(t: tuple[int, int]) -> tuple[str, bool, str]:
    E, N = t
    d = _G
    t0 = time.time()
    label = f"{E}_{N}"
    todo = [p for p in d["products"] if d["overwrite"] or not tile_done(d, p, E, N)]
    if not todo:
        return label, True, "exists"
    tmp = Path(d["tmp_dir"]) / f"{d['domain']}_{d['year']}_{label}"
    tmp.mkdir(parents=True, exist_ok=True)
    try:
        dd = dict(d, products=todo)
        for attempt in range(3):                    # transient S3 / icechunk stalls
            try:
                arrs = cube_products(dd, E, N)
                break
            except Exception:                                     # noqa: BLE001
                if attempt == 2:
                    raise
                dd.pop("ds", None); d.pop("ds", None)
                time.sleep(30 * (attempt + 1))
        if dd.get("ds") is not None:
            d["ds"] = dd["ds"]                       # keep the opened store per worker
        if "qa" in todo:
            arrs["qa"] = qa_layers(d, E, N)
        msgs = []
        for prod, a in arrs.items():
            spec = d["specs"][prod]
            f = tmp / tile_name(d, prod, E, N)
            if not np.isfinite(a).any():                 # record it so a rerun skips it
                m = f.with_name(f.name + EMPTY_SUFFIX)
                m.touch()
                d["dest"].put(m, f"{tile_dir(spec, d['domain'], d['year'])}/{m.name}",
                              "text/plain")
                msgs.append(f"{prod}:empty")
                continue
            if spec["dtype"] == "int16":
                data = np.stack([to_i16(a[i], s) for i, s in enumerate(spec["scales"])])
                write_cog(f, data, E, N + TILE, spec["names"], "int16", I16_NODATA,
                          spec["scales"], spec["tags"])
            else:
                write_cog(f, a, E, N + TILE, spec["names"], "float32", np.nan, None,
                          spec["tags"])
            d["dest"].put(f, f"{tile_dir(spec, d['domain'], d['year'])}/{f.name}", "image/tiff")
            msgs.append(f"{prod}:{f.stat().st_size / 1e6:.0f}MB")
            f.unlink()
        return label, True, f"{' '.join(msgs)} {time.time() - t0:.0f}s peak {peak_rss_gb():.1f}GB"
    except Exception as e:                                        # noqa: BLE001
        return label, False, repr(e)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
        release_memory()


def release_memory() -> None:
    """Hand freed heap back to the OS between tiles (glibc only)."""
    if sys.platform.startswith("linux"):
        try:
            import ctypes
            ctypes.CDLL("libc.so.6").malloc_trim(0)
        except (OSError, AttributeError):
            pass


# ---------------------------------------------------------------------------
# product definitions
# ---------------------------------------------------------------------------
def product_specs(a, kept_bn, wl) -> dict:
    v = a.version
    common = dict(source="NEON AOP spectrometer mosaic (icechunk virtual store, "
                         "rmbl-chess-data/virtual/AOP/spectrometer)",
                  code=f"CHESS_meadow_clustering code/python/generate_aop_products.py @ {git_commit()}",
                  created=dt.date.today().isoformat(), crs="EPSG:32613", resolution_m=1,
                  file="<D>_<Y>_<product>_<ver>.tif: one COG per domain-year (BAND interleave, ZSTD, internal overviews); staging tiles under tiles/ are 1 km, named by lower-left corner")
    specs = {
        "pca": dict(dir=f"pca_{v}", dtype="int16", names=[f"PC{k:02d}" for k in range(1, N_PC + 1)],
                    scales=[PC_SCALE] * N_PC,
                    meta=dict(description="Classifier PCA scores of the per-pixel L2-normalized "
                                          "spectrum (all 426 bands), on 348 retained bands "
                                          "(drop 1340-1450, 1800-1950, >2400 nm).",
                              pca_band_numbers=[int(x) for x in kept_bn],
                              pca_basis="data/derived/aop_classifier_pca.csv",
                              pca_basis_sha1=hashlib.sha1(
                                  Path(a.pca_model).read_bytes()).hexdigest(),
                              value="value = stored * scale; nodata -32768")),
        "indices": dict(dir=f"indices_{v}", dtype="int16", names=[x[0] for x in INDEX_DEFS],
                        scales=[x[3] for x in INDEX_DEFS],
                        meta=dict(description="Spectral indices on raw 1 m reflectance "
                                              "(nearest band to each nominal wavelength).",
                                  bands={x[0]: dict(formula=INDEX_FORMULAS[x[1]], nm=list(x[2]), scale=x[3], units=x[4])
                                         for x in INDEX_DEFS},
                                  value="value = stored * scale; nodata -32768")),
        "uncertainty": dict(dir=f"uncertainty_{v}", dtype="int16", names=["rfl_unc_rel_median"],
                            scales=[1e-4],
                            meta=dict(description="Median over the 348 retained bands of "
                                                  "reflectance_uncertainty / reflectance "
                                                  "(reflectance > 0.01).",
                                      value="value = stored * scale; nodata -32768")),
        "qa": dict(dir=f"qa_{v}", dtype="float32", names=[x[0] for x in QA_BANDS], scales=None,
                   meta=dict(description="Per-pixel acquisition QA layers.",
                             bands=dict(QA_BANDS), value="float32, nodata NaN")),
    }
    for s in specs.values():
        s["meta"] = {**common, **s["meta"], "bands_order": s["names"], "version": v}
        s["tags"] = {"product": s["dir"], "code_commit": git_commit()}
    return specs


# ---------------------------------------------------------------------------
VOLATILE_META = ("code", "created")


def check_resume_compatible(dest: Dest, specs: dict, a: argparse.Namespace) -> None:
    """Refuse to mix tiles from a different product definition into one version.

    Staged tiles are skipped by name, so a changed band list, scale or PCA
    basis would otherwise resume into a silently inconsistent mosaic.
    """
    bad = []
    for p in a.products:
        old = dest.get_text(f"{specs[p]['dir']}/product_metadata.json")
        if old is None:
            continue
        old = {k: v for k, v in json.loads(old).items() if k not in VOLATILE_META}
        new = json.loads(json.dumps({k: v for k, v in specs[p]["meta"].items()
                                     if k not in VOLATILE_META}))
        if old == new:
            continue
        staged = [f"{dom} {y}" for dom in DTM_VERSION for y in sorted({2018, 2025, a.year})
                  if dest.existing(tile_dir(specs[p], dom, y))]
        if staged and not a.overwrite:
            diff = sorted(k for k in old.keys() | new.keys() if old.get(k) != new.get(k))
            bad.append(f"{specs[p]['dir']} (changed: {', '.join(diff)}; "
                       f"tiles staged for {', '.join(staged)})")
    if bad:
        raise SystemExit(
            "Product definition differs from the staged tiles' product_metadata.json for: "
            + "; ".join(bad) + ".\nBump --version for a new product, or delete those "
            "staged tiles (or rerun each listed domain-year with --overwrite).")


def run(a: argparse.Namespace) -> int:
    dest = Dest(a.dest)
    dest.check_write()
    tmp_dir = Path(a.tmp_dir); tmp_dir.mkdir(parents=True, exist_ok=True)
    a.workers = safe_workers(a.workers, a.products)
    # glibc otherwise keeps freed 25 MB chunk buffers in per-thread arenas and
    # workers grow without bound (seen: ~9 GB each). Inherited by spawned workers.
    os.environ.setdefault("MALLOC_ARENA_MAX", "2")
    os.environ.setdefault("MALLOC_MMAP_THRESHOLD_", str(4 << 20))

    pca = pd.read_csv(a.pca_model)
    ds0 = open_aop_store(a.domains[0], a.year)
    wl = ds0["wavelength"].values.astype(float)
    kept = resolve_kept_bands(pca, wl)
    L = pca[[f"PC{k:02d}" for k in range(1, N_PC + 1)]].to_numpy(np.float32)
    Lfull = np.zeros((len(wl), N_PC), np.float32)
    Lfull[kept] = L
    Lc = (L.T @ pca["center"].to_numpy(np.float32)).astype(np.float32)
    band_of = {nm: int(np.argmin(np.abs(wl - nm)))
               for x in INDEX_DEFS for nm in x[2]}
    specs = product_specs(a, kept + 1, wl)
    check_resume_compatible(dest, specs, a)
    for p in a.products:
        f = tmp_dir / "product_metadata.json"
        f.write_text(json.dumps(specs[p]["meta"], indent=2))
        dest.put(f, f"{specs[p]['dir']}/product_metadata.json", "application/json")

    tiles = list_tiles_s3(a.domains, a.year)
    rc = 0
    for dom in a.domains:
        tl = tiles[tiles["domain"] == dom].sort_values(["northing", "easting"])
        pairs = list(zip(tl["easting"].astype(int), tl["northing"].astype(int)))
        if a.tiles:
            pairs = [p for p in pairs if f"{p[0]}_{p[1]}" in set(a.tiles)]
        if a.tile_limit:
            pairs = pairs[: a.tile_limit]
        fl = pd.read_csv(f"{AOP_BASE}/glt/{dom}_{a.year}_mosaic_glt.txt", header=None,
                         names=["name"])
        fl["name"] = fl["name"].str.strip()
        fl[["date", "start_utc"]] = fl["name"].apply(lambda s: pd.Series(parse_line_name(s)))
        fl["start"] = pd.to_datetime(fl["date"] + " " + fl["start_utc"], utc=True)
        fl["acq_doy"] = fl["start"].dt.dayofyear + (fl["start"].dt.hour + fl["start"].dt.minute / 60
                                                    + fl["start"].dt.second / 3600) / 24
        if "qa" in a.products:
            lf = tmp_dir / f"{dom}_{a.year}_qa_lines.csv"
            fl.assign(line_idx=np.arange(1, len(fl) + 1)).drop(columns="start").to_csv(lf, index=False)
            dest.put(lf, f"{specs['qa']['dir']}/{lf.name}", "text/csv")
        st_path = Path(a.acq_dir) / f"{dom}_{a.year}_hls_stage_30m.tif"
        stage = None
        if "qa" in a.products:
            if st_path.exists():
                with rasterio.open(st_path) as src:
                    stage = {src.descriptions[i]: src.read(i + 1).astype(float)
                             for i in range(src.count)}
                    stage["transform"] = src.transform
            else:
                logger.warning("%s missing: QA days_since_gup / rel_lai / lai_q95 = NaN", st_path)
        existing = {p: dest.existing(tile_dir(specs[p], dom, a.year)) for p in a.products}
        for stale in tmp_dir.glob(f"{dom}_{a.year}_*"):  # leftovers from a killed run
            if stale.is_dir():
                shutil.rmtree(stale, ignore_errors=True)
        state = dict(domain=dom, year=a.year, products=a.products, specs=specs,
                     kept=kept, Lfull=Lfull, Lc=Lc,
                     band_of=band_of, wl=wl, fl=fl, stage=stage, existing=existing,
                     overwrite=a.overwrite, dest_str=a.dest, tmp_dir=str(tmp_dir),
                     glt_url=f"/vsicurl/{AOP_BASE}/glt/{dom}_{a.year}_mosaic_glt.tif",
                     shd_url=f"/vsicurl/{AOP_BASE}/shademasks/{dom}_{a.year}_mosaic_shade.tif",
                     dtm_url=DTM_URL.format(d=dom, v=DTM_VERSION[dom]))
        n_all = len(pairs)
        if not a.overwrite:
            pairs = [t for t in pairs
                     if not all(tile_done(state, p, *t) for p in a.products)]
        logger.info("%s %d: %d tiles, %d already staged, %d to do; products %s -> %s",
                    dom, a.year, n_all, n_all - len(pairs), len(pairs),
                    ",".join(a.products), a.dest)
        if not pairs:
            continue
        t0 = time.time(); n_ok = n_fail = 0; k = 0
        # A fresh pool per batch bounds any per-worker heap growth. It replaces
        # max_tasks_per_child, which hung or broke the pool on the Hub when the
        # workers were replaced (runs died at ~35-45 tiles = 9 workers x 4-5).
        # Spawn, not Linux's default fork: the parent has already opened
        # icechunk, whose tokio runtime does not survive fork.
        batch = a.workers * a.tiles_per_worker
        for b0 in range(0, len(pairs), batch):
            chunk = pairs[b0:b0 + batch]
            done = set()
            try:
                with ProcessPoolExecutor(a.workers, mp_context=mp.get_context("spawn"),
                                         initializer=_init, initargs=(state,)) as ex:
                    futs = {ex.submit(process_tile, t): t for t in chunk}
                    for f in as_completed(futs):
                        lab, ok, msg = f.result()
                        done.add(futs[f]); k += 1
                        n_ok += ok; n_fail += (not ok)
                        (logger.info if ok else logger.warning)(
                            "[%d/%d] %s %s %s", k, len(pairs), lab, "ok" if ok else "FAILED", msg)
            except BrokenProcessPool as e:
                # a worker died (e.g. killed for memory): log it, keep going;
                # the unfinished tiles are retried by the next pass / rerun
                lost = [f"{E}_{N}" for E, N in chunk if (E, N) not in done]
                n_fail += len(lost); k += len(lost)
                logger.error("worker pool broke (%s); %d tiles in this batch not done: %s",
                             e, len(lost), " ".join(lost[:12]) + (" ..." if len(lost) > 12 else ""))
            release_memory()
        logger.info("%s done: %d ok, %d failed (%.1f min)", dom, n_ok, n_fail,
                    (time.time() - t0) / 60)
        rc |= int(n_fail > 0)
    return rc


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--domains", nargs="+", default=["CRBU"])
    p.add_argument("--products", nargs="+", default=["pca", "indices", "uncertainty", "qa"],
                   choices=["pca", "indices", "uncertainty", "qa"])
    p.add_argument("--dest", default="s3://rmbl-chess-data/AOP/spectrometer/derived",
                   help="s3://bucket/prefix or a local directory")
    p.add_argument("--version", default="v1", help="product version suffix")
    p.add_argument("--pca-model", type=Path, default=Path("data/derived/aop_classifier_pca.csv"))
    p.add_argument("--acq-dir", type=Path, default=Path("data/derived/acq_covariates"))
    p.add_argument("--tmp-dir", default="/tmp/aop_products")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--tile-limit", type=int, default=None)
    p.add_argument("--tiles", nargs="*", default=None, help="E_N lower-left corners, e.g. 332000_4303000")
    p.add_argument("--tiles-per-worker", type=int, default=4,
                   help="tiles per worker before the pool is recreated (bounds memory growth)")
    p.add_argument("--overwrite", action="store_true",
                   help="regenerate tiles already staged (default: skip them, so an "
                        "interrupted run resumes where it stopped)")
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    # botocore at DEBUG logs signed requests, including temporary credentials
    for noisy in ("botocore", "boto3", "s3transfer", "urllib3"):
        logging.getLogger(noisy).setLevel(max(logging.INFO, logging.getLogger().level))
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
