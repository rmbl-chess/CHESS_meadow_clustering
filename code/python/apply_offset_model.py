#!/usr/bin/env python
"""
apply_offset_model.py — apply the label-free 2018->2025 offset model
(code/joint/27, exported by code/joint/28) to per-tile 2018 PC COGs.

The offset is linear in the spectrum, so it is applied directly on the
classifier PC basis:

    PC_corrected_2018 = PC_raw_2018 + c0 + sum_terms T_term(covariates)

with T_term read from veg_offset_tables.json (1-D linear / 2-D bilinear
interpolation, inputs clamped to the training range; a term whose input is
missing contributes 0, i.e. its training-average effect).

Inputs per 2018 tile (pc_<E>_<N>.tif, 1 km, 3 m, 20 bands):
  - the RAW 2018 tile (generate_aop_pc_maps.py --year 2018 --no-year-correction)
  - the matching 2025 tile (for the two-year mean NDVI; NDVI is recovered
    from the 20 PCs: R^2 0.998 vs band NDVI at the year-effect points)
  - 30 m acquisition / HLS-stage stacks from extract_acquisition_covariates.py
    ({D}_{Y}_acq_30m.tif, {D}_{Y}_hls_stage_30m.tif, {D}_{Y}_flightlines.csv)
  - SDP 3 m slope / aspect (R5D013 / R5D006) and the 2025 lidar CHM (1 m ->
    3 m block max), read over VSICURL (public).
Writes corrected tiles (same name, same 20-band layout) to --out-dir/<D>/ and
a <D>_pc_mosaic.vrt, so mosaic_pc_maps.py works unchanged.

Hub runbook (repo root; defaults match these paths):
  # 1. PC tiles on the band_number-fixed basis; 2018 RAW (no NDVI-bin delta)
  python code/python/generate_aop_pc_maps.py --year 2025 --output-dir data/derived/aop_pc_maps_v2
  python code/python/generate_aop_pc_maps.py --year 2018 --domains CRBU --no-year-correction \\
      --output-dir data/derived/aop_pc_maps_v2_2018raw
  # 2. 30 m acquisition + HLS-stage stacks (-> data/derived/acq_covariates/)
  python code/python/extract_acquisition_covariates.py \\
      --points data/derived/year_effect_v2/year_effect_v2_points.csv \\
      --points-out data/derived/acq_covariates/v2_points_acq.csv
  # 3. this script (2018 corrected tiles + VRT)
  python code/python/apply_offset_model.py --workers 8
  # 4. single-COG mosaics, then name them as 09_inference.R expects
  python code/python/mosaic_pc_maps.py --input-dir data/derived/aop_pc_maps_v2 \\
      --output-dir data/derived/aop_pc_maps_mosaic_v2
  python code/python/mosaic_pc_maps.py --input-dir data/derived/aop_pc_maps_v2_2018corr \\
      --output-dir data/derived/aop_pc_maps_mosaic_v2_2018
  mv data/derived/aop_pc_maps_mosaic_v2/CRBU_pc_mosaic.tif data/derived/aop_pc_maps_mosaic_v2/CRBU_pc_mosaic_2025.tif
  mv data/derived/aop_pc_maps_mosaic_v2_2018/CRBU_pc_mosaic.tif data/derived/aop_pc_maps_mosaic_v2/CRBU_pc_mosaic_2018.tif

Self-test (no imagery; checks the tables against R predictions):
  python code/python/apply_offset_model.py --selftest

Required packages: numpy pandas rasterio
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import subprocess
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform as warp_transform
from rasterio.windows import from_bounds

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_acquisition_covariates import parse_line_name, solar_position  # noqa: E402

logger = logging.getLogger("apply_offset_model")

for k, v in dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
                 CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
                 GDAL_HTTP_MULTIPLEX="YES", GDAL_HTTP_MAX_RETRY="5",
                 GDAL_HTTP_RETRY_DELAY="2").items():
    os.environ.setdefault(k, v)

SLOPE_URL = ("/vsicurl/https://rmbl-sdp.s3.us-east-2.amazonaws.com/data_products/"
             "released/release5/GMUG_topo_slope_3m_v2.tif")
ASPECT_URL = ("/vsicurl/https://rmbl-sdp.s3.us-east-2.amazonaws.com/data_products/"
              "released/release5/GMUG_topo_aspect_3m_v2.tif")
CHM_URL = ("/vsicurl/https://rmbl-chess-data.s3.us-east-2.amazonaws.com/AOP/lidar/"
           "CHESS25_{d}_CHM_1m_{v}.tif")
CHM_VERSION = {"CRBU": "v3", "ALMO": "v2", "UPTA": "v2"}
NO_DATA_OUT = -9999.0
N_PC = 20
REGIONAL_R = 500.0       # m, = 24/26
VEG_Q95 = 0.3


# --------------------------------------------------------------------------
# Lookup tables
# --------------------------------------------------------------------------
class OffsetTables:
    def __init__(self, path: Path):
        t = json.loads(Path(path).read_text())
        self.model = t["model"]
        self.covariates = t["covariates"]
        self.c0 = np.asarray(t["c0"], float)
        self.terms = []
        for term in t["terms"]:
            if term["type"] == "1d":
                self.terms.append(dict(type="1d", var=term["var"],
                                       grid=np.asarray(term["grid"], float),
                                       values=np.asarray(term["values"], float)))  # (G, 20)
            else:
                self.terms.append(dict(type="2d", vars=term["vars"],
                                       ga=np.asarray(term["grid_a"], float),
                                       gb=np.asarray(term["grid_b"], float),
                                       values=np.asarray(term["values"], float)))  # (Ga, Gb, 20)

    @staticmethod
    def _frac(x, grid):
        x = np.clip(x, grid[0], grid[-1])
        f = (x - grid[0]) / (grid[1] - grid[0])
        i = np.minimum(np.floor(f).astype(int), len(grid) - 2)
        return i, f - i

    def delta_pc(self, cov: dict[str, np.ndarray]) -> np.ndarray:
        """cov: name -> 1-D array (n,). Returns (n, 20) ΔPC."""
        n = len(next(iter(cov.values())))
        out = np.tile(self.c0, (n, 1))
        for t in self.terms:
            if t["type"] == "1d":
                x = cov[t["var"]]; ok = np.isfinite(x)
                i, w = self._frac(np.where(ok, x, t["grid"][0]), t["grid"])
                v = t["values"]
                add = (1 - w)[:, None] * v[i] + w[:, None] * v[i + 1]
            else:
                a, b = cov[t["vars"][0]], cov[t["vars"][1]]
                ok = np.isfinite(a) & np.isfinite(b)
                ia, wa = self._frac(np.where(ok, a, t["ga"][0]), t["ga"])
                ib, wb = self._frac(np.where(ok, b, t["gb"][0]), t["gb"])
                v = t["values"]
                add = (((1 - wa) * (1 - wb))[:, None] * v[ia, ib] +
                       (wa * (1 - wb))[:, None] * v[ia + 1, ib] +
                       ((1 - wa) * wb)[:, None] * v[ia, ib + 1] +
                       (wa * wb)[:, None] * v[ia + 1, ib + 1])
            out += np.where(ok[:, None], add, 0.0)
        return out


def selftest(tables: OffsetTables, check_csv: Path) -> int:
    chk = pd.read_csv(check_csv)
    cov = {c: chk[c].to_numpy(float) for c in tables.covariates}
    got = tables.delta_pc(cov)
    exp = chk[[f"dPC{k:02d}" for k in range(1, N_PC + 1)]].to_numpy()
    rel = (got - exp).std(axis=0) / exp.std(axis=0)
    logger.info("Self-test on %d rows: max |err| %.2e, max relative SD %.4f",
                len(chk), np.abs(got - exp).max(), rel.max())
    return 0 if rel.max() < 0.01 else 1


# --------------------------------------------------------------------------
# 30 m covariates (built once per run)
# --------------------------------------------------------------------------
def read_named(path: Path) -> tuple[dict[str, np.ndarray], rasterio.Affine]:
    with rasterio.open(path) as src:
        arrs = {src.descriptions[i]: src.read(i + 1).astype(float)
                for i in range(src.count)}
        return arrs, src.transform


def focal_mean_circle(a: np.ndarray, radius_m: float, res: float) -> np.ndarray:
    """NaN-aware circular focal mean (terra focal(w = circle, 'mean', na.rm))."""
    r = int(radius_m // res)
    s = np.zeros_like(a); n = np.zeros_like(a)
    ok = np.isfinite(a); av = np.where(ok, a, 0.0)
    H, W = a.shape
    for dy in range(-r, r + 1):
        for dx in range(-r, r + 1):
            if (dx * res) ** 2 + (dy * res) ** 2 > radius_m ** 2:
                continue
            ys = slice(max(0, dy), H + min(0, dy)); yd = slice(max(0, -dy), H + min(0, -dy))
            xs = slice(max(0, dx), W + min(0, dx)); xd = slice(max(0, -dx), W + min(0, -dx))
            s[yd, xd] += av[ys, xs]; n[yd, xd] += ok[ys, xs]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, s / n, np.nan)


def build_grid30(acq_dir: Path, domain: str) -> dict:
    g = {}
    for y in (2018, 2025):
        acq, tr = read_named(acq_dir / f"{domain}_{y}_acq_30m.tif")
        st, tr2 = read_named(acq_dir / f"{domain}_{y}_hls_stage_30m.tif")
        assert tr == tr2, "acq / stage grids differ"
        fl = pd.read_csv(acq_dir / f"{domain}_{y}_flightlines.csv")
        start = {int(r.line_idx): pd.Timestamp(" ".join(parse_line_name(r.name)), tz="UTC")
                 for r in fl.itertuples()}
        H, W = acq["line_idx"].shape
        cols, rows = np.meshgrid(np.arange(W), np.arange(H))
        xs, ys = rasterio.transform.xy(tr, rows.ravel(), cols.ravel())
        lon, lat = warp_transform("EPSG:32613", "EPSG:4326", xs, ys)
        li = acq["line_idx"].ravel()
        ok = np.isfinite(li) & np.isin(np.nan_to_num(li, nan=-1).astype(int), list(start))
        sza = np.full(li.shape, np.nan); saz = np.full(li.shape, np.nan)
        if ok.any():
            ts = pd.Series([start[int(v)] for v in li[ok]])
            z, a = solar_position(np.asarray(lat)[ok], np.asarray(lon)[ok], ts)
            sza[ok], saz[ok] = z, a
        k = str(y)[2:]
        g[f"sza{k}"] = sza.reshape(H, W); g[f"saz{k}"] = saz.reshape(H, W)
        g[f"gup{k}"] = np.clip(acq["acq_doy"] - st["midGUP"], -40, 70)
        rel = np.minimum(st["rel_lai"], 1.2)
        g[f"rel{k}"] = np.where(np.isfinite(rel), rel, 1.0)
        g[f"q95_{k}"] = st["lai_q95"]
        g["transform"] = tr
    dq = g["q95_25"] - g["q95_18"]
    veg = np.fmax(g["q95_18"], g["q95_25"]) > VEG_Q95
    g["regional_dq"] = focal_mean_circle(np.where(veg, dq, np.nan), REGIONAL_R, 30.0)
    g["lai_mean"] = (g["q95_18"] + g["q95_25"]) / 2
    return g


# --------------------------------------------------------------------------
# Per-tile application
# --------------------------------------------------------------------------
_G: dict = {}


def _init(state: dict) -> None:
    _G.update(state)


def ndvi_from_pcs(pcs: np.ndarray, recon: dict) -> np.ndarray:
    """pcs (20, n) -> NDVI of the reconstructed L2 spectrum (860 / 660 nm)."""
    red = recon["c_red"] + recon["r_red"] @ pcs
    nir = recon["c_nir"] + recon["r_nir"] @ pcs
    with np.errstate(invalid="ignore", divide="ignore"):
        return (nir - red) / (nir + red)


def read_on_tile(url: str, tile_tr, H: int, W: int, resampling) -> np.ndarray:
    with rasterio.open(url) as src, WarpedVRT(
            src, crs="EPSG:32613", transform=tile_tr, width=W, height=H,
            resampling=resampling, src_nodata=src.nodata, nodata=np.nan,
            dtype="float32") as v:
        return v.read(1).astype(float)


def chm_3m(url: str, tile_tr, H: int, W: int) -> np.ndarray:
    left, top = tile_tr.c, tile_tr.f
    with rasterio.open(url) as src:
        win = from_bounds(left, top - 3 * H, left + 3 * W, top, src.transform)
        a = src.read(1, window=win, boundless=True, fill_value=np.nan).astype(float)
    a = a[: 3 * H, : 3 * W]
    if a.shape != (3 * H, 3 * W):
        return np.full((H, W), np.nan)
    with warnings.catch_warnings():               # all-NaN blocks -> NaN
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmax(a.reshape(H, 3, W, 3), axis=(1, 3))


def process_tile(name: str) -> tuple[str, bool, str]:
    t0 = time.time()
    d = _G
    out_path = d["out_dir"] / name
    if out_path.exists() and not d["overwrite"]:
        return name, True, "exists"
    try:
        with rasterio.open(d["pc18_dir"] / name) as src:
            p18 = src.read().astype(float); prof = src.profile; tr = src.transform
            H, W = src.height, src.width
        valid = np.all(p18 != NO_DATA_OUT, axis=0) & np.all(np.isfinite(p18), axis=0)
        f25 = d["pc25_dir"] / name
        nd18 = ndvi_from_pcs(p18.reshape(N_PC, -1), d["recon"]).reshape(H, W)
        if f25.exists():
            with rasterio.open(f25) as src:
                if src.transform != tr or src.shape != (H, W):
                    raise RuntimeError("2025 tile grid differs from 2018")
                p25 = src.read().astype(float)
            v25 = np.all(p25 != NO_DATA_OUT, axis=0)
            nd25 = np.where(v25, ndvi_from_pcs(p25.reshape(N_PC, -1), d["recon"]).reshape(H, W), np.nan)
        else:
            nd25 = np.full((H, W), np.nan)
        ndvi_avg = np.where(np.isfinite(nd25), (nd18 + nd25) / 2, nd18)

        # 30 m layers -> nearest 30 m cell for each 3 m cell centre.
        g = d["g30"]; t30 = g["transform"]
        xc = tr.c + 3 * (np.arange(W) + 0.5); yc = tr.f - 3 * (np.arange(H) + 0.5)
        ci = np.floor((xc - t30.c) / t30.a).astype(int)
        ri = np.floor((yc - t30.f) / t30.e).astype(int)
        H30, W30 = g["gup18"].shape
        okc = (ci >= 0) & (ci < W30); okr = (ri >= 0) & (ri < H30)
        RR, CC = np.meshgrid(np.clip(ri, 0, H30 - 1), np.clip(ci, 0, W30 - 1), indexing="ij")
        inside = okr[:, None] & okc[None, :]
        s30 = lambda k: np.where(inside, g[k][RR, CC], np.nan)  # noqa: E731

        slope = read_on_tile(SLOPE_URL, tr, H, W, Resampling.nearest)
        aspect = read_on_tile(ASPECT_URL, tr, H, W, Resampling.nearest)
        chm = chm_3m(d["chm_url"], tr, H, W)

        def cosi(sza, saz):
            z = np.deg2rad(sza); s = np.deg2rad(slope)
            return np.cos(z) * np.cos(s) + np.sin(z) * np.sin(s) * np.cos(np.deg2rad(saz - aspect))

        cov = dict(
            ndvi_avg=ndvi_avg, gup18=s30("gup18"), gup25=s30("gup25"),
            rel18=np.where(inside, g["rel18"][RR, CC], 1.0),
            rel25=np.where(inside, g["rel25"][RR, CC], 1.0),
            regional_dq=s30("regional_dq"),
            cosi_2018=cosi(s30("sza18"), s30("saz18")),
            cosi_2025=cosi(s30("sza25"), s30("saz25")),
            lai_mean=s30("lai_mean"),
            log_chm=np.log1p(np.maximum(np.nan_to_num(chm, nan=0.0), 0.0)))
        if d["dump_cov"]:
            cdir = d["out_dir"].parent / f"{d['out_dir'].name}_covariates"
            cdir.mkdir(parents=True, exist_ok=True)
            cp = dict(driver="GTiff", width=W, height=H, count=len(cov), dtype="float32",
                      crs="EPSG:32613", transform=tr, nodata=np.nan, compress="DEFLATE")
            with rasterio.open(cdir / name, "w", **cp) as dst:
                for i, (k, v) in enumerate(cov.items(), 1):
                    dst.write(v.astype("float32"), i); dst.set_band_description(i, k)
        idx = np.flatnonzero(valid.ravel())
        out = np.full((N_PC, H * W), NO_DATA_OUT, dtype=np.float32)
        miss = {}
        if idx.size:
            cv = {k: v.ravel()[idx] for k, v in cov.items()}
            miss = {k: float(np.mean(~np.isfinite(v))) for k, v in cv.items()}
            dpc = d["tables"].delta_pc(cv)                       # (n, 20)
            out[:, idx] = (p18.reshape(N_PC, -1)[:, idx] + dpc.T).astype(np.float32)
        prof.update(driver="COG", nodata=NO_DATA_OUT, dtype="float32",
                    compress="DEFLATE", predictor=2, blocksize=256)
        prof.pop("tiled", None); prof.pop("blockxsize", None); prof.pop("blockysize", None)
        prof.pop("interleave", None)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = out_path.with_suffix(".tmp.tif")
        with rasterio.open(tmp, "w", **prof) as dst:
            dst.write(out.reshape(N_PC, H, W))
            for i in range(N_PC):
                dst.set_band_description(i + 1, f"spec_PC{i + 1:02d}")
            dst.update_tags(year_effect_model=d["tables"].model)
        tmp.replace(out_path)
        worst = max(miss, key=miss.get) if miss else "-"
        return name, True, (f"{idx.size} px, {time.time() - t0:.1f}s, "
                            f"most-missing {worst}={miss.get(worst, 0):.2f}")
    except Exception as e:                                       # noqa: BLE001
        return name, False, repr(e)


# --------------------------------------------------------------------------
def run(a: argparse.Namespace) -> int:
    tables = OffsetTables(a.tables)
    if a.selftest:
        return selftest(tables, a.check_csv)

    pca = pd.read_csv(a.pca_model)
    wl = pca["wavelength_nm"].to_numpy(float)
    R = pca[[f"PC{k:02d}" for k in range(1, N_PC + 1)]].to_numpy()
    ir, inr = int(np.argmin(np.abs(wl - 660))), int(np.argmin(np.abs(wl - 860)))
    recon = dict(c_red=pca["center"].iloc[ir], r_red=R[ir], c_nir=pca["center"].iloc[inr],
                 r_nir=R[inr])

    pc18_dir = Path(a.pc_2018) / a.domain
    tiles = sorted(p.name for p in pc18_dir.glob("pc_*.tif"))
    if a.tile_limit:
        tiles = tiles[: a.tile_limit]
    logger.info("Model %s; %d raw 2018 tiles in %s", tables.model, len(tiles), pc18_dir)

    t0 = time.time()
    g30 = build_grid30(Path(a.acq_dir), a.domain)
    logger.info("30 m covariates built (%.0fs); regional ΔLAI finite in %.0f%% of cells",
                time.time() - t0, 100 * np.isfinite(g30["regional_dq"]).mean())

    out_dir = Path(a.out_dir) / a.domain
    state = dict(tables=tables, recon=recon, g30=g30, pc18_dir=pc18_dir,
                 pc25_dir=Path(a.pc_2025) / a.domain, out_dir=out_dir,
                 chm_url=CHM_URL.format(d=a.domain, v=CHM_VERSION[a.domain]),
                 overwrite=a.overwrite, dump_cov=a.dump_covariates)
    n_ok = n_fail = 0
    with ProcessPoolExecutor(a.workers, initializer=_init, initargs=(state,)) as ex:
        for k, (name, ok, msg) in enumerate(ex.map(process_tile, tiles), 1):
            n_ok += ok; n_fail += (not ok)
            (logger.info if ok else logger.warning)("[%d/%d] %s %s %s", k, len(tiles),
                                                     name, "ok" if ok else "FAILED", msg)
    logger.info("Done: %d ok, %d failed (%.1f min)", n_ok, n_fail, (time.time() - t0) / 60)

    tifs = sorted(str(p) for p in out_dir.glob("pc_*.tif"))
    if tifs:
        vrt = Path(a.out_dir) / f"{a.domain}_pc_mosaic.vrt"
        res = subprocess.run(["gdalbuildvrt", "-overwrite", str(vrt)] + tifs,
                             capture_output=True, text=True)
        logger.info("Built %s" if res.returncode == 0 else "gdalbuildvrt failed: %s",
                    vrt if res.returncode == 0 else res.stderr)
    return 0 if n_fail == 0 else 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    v2 = Path("data/derived/year_effect_v2")
    p.add_argument("--tables", type=Path, default=v2 / "veg_offset_tables.json")
    p.add_argument("--check-csv", type=Path, default=v2 / "veg_offset_tables_check.csv")
    p.add_argument("--selftest", action="store_true")
    p.add_argument("--pca-model", type=Path, default=Path("data/derived/aop_classifier_pca.csv"))
    p.add_argument("--pc-2018", type=Path, default=Path("data/derived/aop_pc_maps_v2_2018raw"),
                   help="Root of RAW 2018 tiles (<root>/<DOMAIN>/pc_*.tif).")
    p.add_argument("--pc-2025", type=Path, default=Path("data/derived/aop_pc_maps_v2"))
    p.add_argument("--acq-dir", type=Path, default=Path("data/derived/acq_covariates"))
    p.add_argument("--out-dir", type=Path, default=Path("data/derived/aop_pc_maps_v2_2018corr"))
    p.add_argument("--domain", default="CRBU")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--tile-limit", type=int, default=None)
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--dump-covariates", action="store_true",
                   help="Also write each tile's 10 covariate layers (QA) to <out-dir>/<D>_covariates/.")
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
