#!/usr/bin/env python
"""
extract_acquisition_covariates.py — per-pixel acquisition geometry + HLS
phenological stage for one AOP domain, for the phenology-aware 2018->2025
harmonization (see code/joint/24_*.R, 25_*.R).

Two products per year:

1. GLT / shade pass (streams the 1 m mosaic GLT + shade mask over VSICURL in
   block-aligned strips; nothing large is written to disk):
     - at each point: modal flight line in the 3x3 window, its name / UTC
       start time, source row/col, sunlit fraction, and the signed
       cross-track offset from the line's track centre (xtrack_m, + = pixel
       east of track). The GLT indexes NORTH-UP orthorectified flight-line
       rasters (col = easting within the line bbox, not a detector index),
       and CRBU lines are flown N-S, so the track centre at a source row is
       the midpoint of the columns the mosaic uses from that line (min/max
       over +-100 rows). Mosaic trimming keeps that footprint roughly
       symmetric about the track; true swath edges are not recoverable.
     - 30 m aggregates on the HLS-aligned grid: modal line, modal fraction,
       acquisition DOY (with UTC fraction of day), sunlit fraction.
2. HLS stage (UG_hls_lai_daily_30m_v1, draft): LAI on the pixel's own
   acquisition day, season q05/q95 of the daily curve, relative LAI,
   days since midGUP / peakDOY (filled products), LAIamp, integral, QC.

Outputs (under --outdir, default data/derived/acq_covariates/):
  {D}_{Y}_acq_30m.tif         line_idx, line_frac, acq_doy, sunlit_frac
  {D}_{Y}_hls_stage_30m.tif   lai_acq, lai_q05, lai_q95, rel_lai,
                               midGUP, peakDOY, midBDN, LAIamp, integral,
                               days_since_gup, days_since_peak,
                               gup_fillmethod, peak_fillmethod, phenoSNR,
                               nobs, domain
  {D}_{Y}_flightlines.csv     line_idx, name, date, start_utc, max_col, n_px
  {D}_{Y}_points_glt_<points stem>.parquet  checkpoint of the point samples
and --points-out: one row per (point, year) with the GLT/shade values, solar
geometry at the line's start time, and the HLS values of the point's 30 m
cell.

Usage:
  python code/python/extract_acquisition_covariates.py \
      --points data/derived/year_effect_points.csv --id-col point_id \
      --points-out data/derived/year_effect_acq_covariates.csv \
      --domain CRBU --years 2018 2025
"""

from __future__ import annotations

import argparse
import logging
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin
from rasterio.windows import Window

logger = logging.getLogger("extract_acquisition_covariates")

AOP_BASE = "https://rmbl-chess-data.s3.us-east-2.amazonaws.com/AOP/spectrometer"
HLS_BASE = ("https://rmbl-sdp.s3.us-east-2.amazonaws.com/data_products/"
            "draft/UG_hls_lai_daily_30m_v1")
HLS_X0, HLS_Y0, RES = 305070.0, 4328670.0, 30.0   # HLS grid origin
HLS_YEAR0 = 2015                                   # yearly stacks: band 1 = 2015
DOYS = np.arange(60, 306)                          # daily curve window
STRIP = 512                                        # = GLT block height

GDAL_ENV = dict(
    GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
    CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif,.vrt",
    GDAL_HTTP_MULTIRANGE="YES",
    GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES",
    GDAL_CACHEMAX=1024,
    VSI_CACHE="TRUE",
)
# rasterio.Env config is thread-local; the HLS reader threads need these too.
for _k, _v in GDAL_ENV.items():
    os.environ.setdefault(_k, str(_v))


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def parse_line_name(name: str) -> tuple[str, str]:
    """NIS01_YYYYMMDD_HHMMSS[...] -> (date 'YYYY-MM-DD', start 'HH:MM:SS' UTC)."""
    m = re.match(r"NIS\d+_(\d{8})_(\d{6})", name)
    if not m:
        raise ValueError(f"unparseable flight-line name: {name}")
    d, t = m.groups()
    return f"{d[:4]}-{d[4:6]}-{d[6:]}", f"{t[:2]}:{t[2:4]}:{t[4:]}"


def solar_position(lat: np.ndarray, lon: np.ndarray,
                   ts_utc: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """NOAA solar position (zenith, azimuth clockwise from N), degrees."""
    ts = pd.to_datetime(ts_utc, utc=True)
    doy = ts.dt.dayofyear.to_numpy()
    hr = (ts.dt.hour + ts.dt.minute / 60 + ts.dt.second / 3600).to_numpy()
    g = 2 * np.pi / 365 * (doy - 1 + (hr - 12) / 24)
    eqt = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g)
                    - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))
    decl = (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g)
            - 0.006758 * np.cos(2 * g) + 0.000907 * np.sin(2 * g)
            - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))
    tst = hr * 60 + eqt + 4 * lon
    ha = np.deg2rad(tst / 4 - 180)
    la = np.deg2rad(lat)
    cosz = np.sin(la) * np.sin(decl) + np.cos(la) * np.cos(decl) * np.cos(ha)
    zen = np.arccos(np.clip(cosz, -1, 1))
    az = np.rad2deg(np.arctan2(np.sin(ha),
                               np.cos(ha) * np.sin(la) - np.tan(decl) * np.cos(la))) + 180
    return np.rad2deg(zen), az % 360


def grid_spec(bounds) -> tuple[float, float, int, int]:
    """HLS-aligned 30 m grid covering `bounds` -> (left, top, ncol, nrow)."""
    left = HLS_X0 + RES * np.floor((bounds.left - HLS_X0) / RES)
    top = HLS_Y0 - RES * np.floor((HLS_Y0 - bounds.top) / RES)
    ncol = int(np.ceil((bounds.right - left) / RES))
    nrow = int(np.ceil((top - bounds.bottom) / RES))
    return left, top, ncol, nrow


def write_stack(path: Path, arrs: dict[str, np.ndarray], left: float,
                top: float, crs) -> None:
    names = list(arrs)
    nrow, ncol = arrs[names[0]].shape
    prof = dict(driver="COG", width=ncol, height=nrow, count=len(names),
                dtype="float32", crs=crs, nodata=np.nan,
                transform=from_origin(left, top, RES, RES),
                compress="ZSTD", blocksize=256)
    with rasterio.open(path, "w", **prof) as dst:
        for i, n in enumerate(names, 1):
            dst.write(arrs[n].astype("float32"), i)
            dst.set_band_description(i, n)


# --------------------------------------------------------------------------
# 1. GLT + shade streaming pass
# --------------------------------------------------------------------------
def glt_pass(domain: str, year: int, pts: pd.DataFrame, id_col: str,
             grid: tuple[float, float, int, int]):
    glt_url = f"/vsicurl/{AOP_BASE}/glt/{domain}_{year}_mosaic_glt.tif"
    shd_url = f"/vsicurl/{AOP_BASE}/shademasks/{domain}_{year}_mosaic_shade.tif"
    gleft, gtop, gncol, gnrow = grid
    ncell = gncol * gnrow

    with rasterio.open(glt_url) as glt, rasterio.open(shd_url) as shd:
        assert glt.transform == shd.transform and glt.shape == shd.shape, \
            "GLT and shade mask grids differ"
        T = glt.transform
        H, W = glt.shape
        left, top = T.c, T.f
        nline_max = 128   # > max flight lines per domain-year
        cnt = np.zeros(ncell * nline_max, dtype=np.uint32)
        sun_sum = np.zeros(ncell, dtype=np.uint32)
        sun_n = np.zeros(ncell, dtype=np.uint32)
        line_maxcol = np.zeros(nline_max, dtype=np.int64)
        line_npx = np.zeros(nline_max, dtype=np.int64)
        ROWMAX = 60000                                  # > source rows per line
        rmin = np.full(nline_max * ROWMAX, np.iinfo(np.int32).max, dtype=np.int64)
        rmax = np.full(nline_max * ROWMAX, -1, dtype=np.int64)

        # 1 m -> 30 m cell index for every mosaic column (fixed per pass)
        gcx = ((left - gleft + np.arange(W)) // RES).astype(np.int64)

        prow = np.floor(top - pts["y_utm"].to_numpy()).astype(int)
        pcol = np.floor(pts["x_utm"].to_numpy() - left).astype(int)
        inside = (prow >= 1) & (prow < H - 1) & (pcol >= 1) & (pcol < W - 1)
        recs: list[dict] = []

        t0 = time.time()
        for r0 in range(0, H, STRIP):
            r1 = min(H, r0 + STRIP)
            h0, h1 = max(0, r0 - 1), min(H, r1 + 1)          # 1-row halo
            win = Window(0, h0, W, h1 - h0)
            g = glt.read(window=win)                          # (3, h, W)
            s = shd.read(1, window=win)
            core = slice(r0 - h0, r0 - h0 + (r1 - r0))
            gcol, grow_, gline = g[0, core], g[1, core], g[2, core]
            score = s[core]

            # --- 30 m aggregation over the core rows
            rows = np.arange(r0, r1)
            gcy = ((gtop - (top - rows)) // RES).astype(np.int64)
            cell = (gcy[:, None] * gncol + gcx[None, :])
            # bincounts restricted to the cells this strip touches
            cmin = max(0, int(gcy.min()) * gncol)
            cmax = min(ncell, (int(gcy.max()) + 1) * gncol)
            nc = cmax - cmin
            ok = (gline > 0) & (gcol > 0) & (cell >= cmin) & (cell < cmax)
            c_ok, l_ok = cell[ok] - cmin, gline[ok].astype(np.int64)
            cnt[cmin * nline_max:cmax * nline_max] += np.bincount(
                c_ok * nline_max + l_ok, minlength=nc * nline_max).astype(np.uint32)
            line_npx += np.bincount(l_ok, minlength=nline_max)
            lm = pd.Series(gcol[ok]).groupby(l_ok).max()
            line_maxcol[lm.index] = np.maximum(line_maxcol[lm.index], lm.to_numpy())
            okr = ok & (grow_ > 0) & (grow_ < ROWMAX)
            key = gline[okr].astype(np.int64) * ROWMAX + grow_[okr]
            agg_ = pd.Series(gcol[okr]).groupby(key).agg(["min", "max"])
            kk = agg_.index.to_numpy()
            rmin[kk] = np.minimum(rmin[kk], agg_["min"].to_numpy())
            rmax[kk] = np.maximum(rmax[kk], agg_["max"].to_numpy())
            sv = (score >= 0) & (cell >= cmin) & (cell < cmax)
            sun_sum[cmin:cmax] += np.bincount(cell[sv] - cmin, weights=(score[sv] == 1),
                                              minlength=nc).astype(np.uint32)
            sun_n[cmin:cmax] += np.bincount(cell[sv] - cmin, minlength=nc).astype(np.uint32)

            # --- points whose centre row falls in this strip
            for i in np.flatnonzero(inside & (prow >= r0) & (prow < r1)):
                rr = prow[i] - h0
                cc = pcol[i]
                wl = g[2, rr - 1:rr + 2, cc - 1:cc + 2].ravel()
                wc = g[0, rr - 1:rr + 2, cc - 1:cc + 2].ravel().astype(float)
                ws = s[rr - 1:rr + 2, cc - 1:cc + 2].ravel()
                rec = {id_col: pts[id_col].iat[i], "year": year}
                valid = (wl > 0) & (wc > 0)
                if valid.any():
                    lines, n = np.unique(wl[valid], return_counts=True)
                    L = int(lines[np.argmax(n)])
                    sel = valid & (wl == L)
                    wr = g[1, rr - 1:rr + 2, cc - 1:cc + 2].ravel().astype(float)
                    rec.update(line_idx=L, line_frac=sel.sum() / 9,
                               src_col=float(wc[4]) if sel[4] else float(wc[sel].mean()),
                               src_row=float(wr[4]) if sel[4] else float(wr[sel].mean()))
                sv_ = ws >= 0
                if sv_.any():
                    rec["sunlit_frac"] = float((ws[sv_] == 1).mean())
                recs.append(rec)
            logger.info("  %d GLT rows %d/%d (%.0fs)", year, r1, H, time.time() - t0)

    # track centre at each point: footprint edges of its line over +-100 rows
    rmin2 = rmin.reshape(nline_max, ROWMAX).astype(float)
    rmax2 = rmax.reshape(nline_max, ROWMAX).astype(float)
    rmin2[rmin2 >= np.iinfo(np.int32).max] = np.nan
    rmax2[rmax2 < 0] = np.nan
    pts_df = pd.DataFrame(recs)
    if "line_idx" in pts_df:
        mids = []
        for L, r in zip(pts_df["line_idx"], pts_df["src_row"]):
            if not (np.isfinite(L) and np.isfinite(r)):
                mids.append(np.nan); continue
            a, b = max(0, int(r) - 100), min(ROWMAX, int(r) + 101)
            lo, hi = np.nanmin(rmin2[int(L), a:b]), np.nanmax(rmax2[int(L), a:b])
            mids.append((lo + hi) / 2)
        pts_df["track_mid_col"] = mids
        pts_df["xtrack_m"] = pts_df["src_col"] - pts_df["track_mid_col"]

    # finalize 30 m layers
    cnt = cnt.reshape(ncell, nline_max)
    tot = cnt.sum(axis=1)
    line_idx = cnt.argmax(axis=1).astype(float)
    line_frac = np.where(tot > 0, cnt.max(axis=1) / np.maximum(tot, 1), np.nan)
    line_idx[tot == 0] = np.nan
    sunlit = np.where(sun_n > 0, sun_sum / np.maximum(sun_n, 1), np.nan)
    return dict(line_idx=line_idx, line_frac=line_frac, sunlit_frac=sunlit), \
        pts_df, line_maxcol, line_npx


# --------------------------------------------------------------------------
# 2. HLS stage
# --------------------------------------------------------------------------
def read_hls_window(path: str, band: int, grid) -> np.ndarray:
    left, top, ncol, nrow = grid
    with rasterio.open(f"/vsicurl/{HLS_BASE}/{path}") as src:
        assert abs(src.transform.c - HLS_X0) < 1e-6 and abs(src.transform.f - HLS_Y0) < 1e-6
        win = Window(round((left - HLS_X0) / RES), round((HLS_Y0 - top) / RES), ncol, nrow)
        a = src.read(band, window=win, boundless=True, masked=True)
    return a.astype("float32").filled(np.nan)


def hls_stage(year: int, grid, acq_doy: np.ndarray, workers: int) -> dict:
    left, top, ncol, nrow = grid
    band = year - HLS_YEAR0 + 1
    out: dict[str, np.ndarray] = {}

    def daily(doy):
        p = (f"lai_daily/year_{year}/UG_hls_lai_daily_year_{year}_day_"
             f"{doy:04d}_30m_v1.tif")
        return read_hls_window(p, 1, grid)

    t0 = time.time()
    with ThreadPoolExecutor(workers) as ex:
        cube = np.stack(list(ex.map(daily, DOYS))) / 1000.0     # (246, r, c)
    logger.info("  %d daily LAI cube read (%.0fs)", year, time.time() - t0)
    out["lai_q05"] = np.nanpercentile(cube, 5, axis=0)
    out["lai_q95"] = np.nanpercentile(cube, 95, axis=0)
    di = np.clip(np.round(acq_doy).astype("float") - DOYS[0], 0, len(DOYS) - 1)
    has = np.isfinite(acq_doy)
    ii = np.where(has, di, 0).astype(int)
    lai_acq = np.take_along_axis(cube, ii[None], axis=0)[0]
    out["lai_acq"] = np.where(has, lai_acq, np.nan)
    amp = out["lai_q95"] - out["lai_q05"]
    out["rel_lai"] = np.where(amp > 0.1, (out["lai_acq"] - out["lai_q05"]) / amp, np.nan)
    del cube

    pf = "phenology_filtered/UG_hls_pheno_{p}_{k}_yearly_2015_2025_30m_v1.tif"
    for p in ["midGUP", "peakDOY", "midBDN", "LAIamp", "integral"]:
        out[p] = read_hls_window(pf.format(p=p, k="filled"), band, grid)
    out["LAIamp"] = out["LAIamp"] / 1000.0
    out["gup_fillmethod"] = read_hls_window(pf.format(p="midGUP", k="fillmethod"), band, grid)
    out["peak_fillmethod"] = read_hls_window(pf.format(p="peakDOY", k="fillmethod"), band, grid)
    out["phenoSNR"] = read_hls_window("qc/UG_hls_lai_phenoSNR_yearly_2015_2025_30m_v1.tif", band, grid)
    out["nobs"] = read_hls_window("qc/UG_hls_lai_nobs_yearly_2015_2025_30m_v1.tif", band, grid)
    out["domain"] = read_hls_window("domain/UG_hls_domain_mask_30m_v1.tif", 1, grid)
    out["days_since_gup"] = acq_doy - out["midGUP"]
    out["days_since_peak"] = acq_doy - out["peakDOY"]
    order = ["lai_acq", "lai_q05", "lai_q95", "rel_lai", "midGUP", "peakDOY",
             "midBDN", "LAIamp", "integral", "days_since_gup", "days_since_peak",
             "gup_fillmethod", "peak_fillmethod", "phenoSNR", "nobs", "domain"]
    return {k: out[k] for k in order}


# --------------------------------------------------------------------------
def run(a: argparse.Namespace) -> int:
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    pts = pd.read_csv(a.points)
    logger.info("Points: %d from %s", len(pts), a.points)

    # Common 30 m grid = union of both years' mosaic bounds.
    with rasterio.Env(**GDAL_ENV):
        bnds = []
        for y in a.years:
            with rasterio.open(f"/vsicurl/{AOP_BASE}/glt/{a.domain}_{y}_mosaic_glt.tif") as r:
                bnds.append(r.bounds)
                crs = r.crs
        from rasterio.coords import BoundingBox
        U = BoundingBox(min(b.left for b in bnds), min(b.bottom for b in bnds),
                        max(b.right for b in bnds), max(b.top for b in bnds))
        grid = grid_spec(U)
        gleft, gtop, gncol, gnrow = grid
        logger.info("30 m grid: left %.0f top %.0f, %d x %d", gleft, gtop, gncol, gnrow)

        all_pts = []
        for y in a.years:
            names = pd.read_csv(f"{AOP_BASE}/glt/{a.domain}_{y}_mosaic_glt.txt",
                                header=None, names=["name"])["name"].str.strip()
            fl = pd.DataFrame({"line_idx": np.arange(1, len(names) + 1), "name": names})
            fl[["date", "start_utc"]] = fl["name"].apply(lambda s: pd.Series(parse_line_name(s)))

            acq_path = outdir / f"{a.domain}_{y}_acq_30m.tif"
            ck_path = outdir / f"{a.domain}_{y}_points_glt_{Path(a.points).stem}.parquet"
            if acq_path.exists() and ck_path.exists() and not (a.force or a.force_glt):
                logger.info("%d: reusing %s", y, acq_path.name)
                with rasterio.open(acq_path) as r:
                    acq = {d: r.read(i + 1) for i, d in enumerate(r.descriptions)}
                pglt = pd.read_parquet(ck_path)
                fl = pd.read_csv(outdir / f"{a.domain}_{y}_flightlines.csv")
            else:
                logger.info("%d: GLT/shade streaming pass ...", y)
                agg, pglt, maxcol, npx = glt_pass(a.domain, y, pts, a.id_col, grid)
                fl["max_col"] = maxcol[fl["line_idx"]]
                fl["n_px"] = npx[fl["line_idx"]]
                fl.to_csv(outdir / f"{a.domain}_{y}_flightlines.csv", index=False)
                ts = pd.to_datetime(fl["date"] + " " + fl["start_utc"], utc=True)
                fl_doy = (ts.dt.dayofyear + (ts.dt.hour + ts.dt.minute / 60) / 24).to_numpy()
                lut_doy = np.full(129, np.nan); lut_doy[fl["line_idx"]] = fl_doy
                li = agg["line_idx"]
                lii = np.where(np.isfinite(li), li, 0).astype(int)
                acq = {
                    "line_idx": li,
                    "line_frac": agg["line_frac"],
                    "acq_doy": lut_doy[lii],
                    "sunlit_frac": agg["sunlit_frac"],
                }
                acq = {k: v.reshape(gnrow, gncol) for k, v in acq.items()}
                write_stack(acq_path, acq, gleft, gtop, crs)
                pglt.to_parquet(ck_path, index=False)
                logger.info("Wrote %s", acq_path)

            st_path = outdir / f"{a.domain}_{y}_hls_stage_30m.tif"
            if st_path.exists() and not a.force:
                with rasterio.open(st_path) as r:
                    stage = {d: r.read(i + 1) for i, d in enumerate(r.descriptions)}
            else:
                logger.info("%d: HLS stage ...", y)
                stage = hls_stage(y, grid, acq["acq_doy"], a.workers)
                write_stack(st_path, stage, gleft, gtop, crs)
                logger.info("Wrote %s", st_path)

            # --- point table for this year
            p = pts[[a.id_col, "x_utm", "y_utm"]].merge(pglt, on=a.id_col, how="left")
            p["year"] = y
            p = p.merge(fl[["line_idx", "name", "date", "start_utc", "max_col"]]
                        .rename(columns={"name": "line_name"}), on="line_idx", how="left")
            ts = pd.to_datetime(p["date"] + " " + p["start_utc"], utc=True)
            p["acq_doy"] = ts.dt.dayofyear
            p["acq_hour_utc"] = ts.dt.hour + ts.dt.minute / 60
            # GDAL's PROJ (pyproj's database is unreliable in the chess-hub env)
            from rasterio.warp import transform as warp_transform
            lon, lat = map(np.asarray, warp_transform(
                crs, "EPSG:4326", p["x_utm"].tolist(), p["y_utm"].tolist()))
            okt = ts.notna().to_numpy()
            p["solar_zenith"] = np.nan
            p["solar_azimuth"] = np.nan
            if okt.any():
                z, az = solar_position(lat[okt], lon[okt], ts[okt])
                p.loc[okt, "solar_zenith"] = z
                p.loc[okt, "solar_azimuth"] = az
            gc = np.floor((p["x_utm"] - gleft) / RES).astype(int).to_numpy()
            gr = np.floor((gtop - p["y_utm"]) / RES).astype(int).to_numpy()
            inb = (gc >= 0) & (gc < gncol) & (gr >= 0) & (gr < gnrow)
            for k, v in stage.items():
                if k in ("days_since_gup", "days_since_peak", "lai_acq", "rel_lai"):
                    continue   # recomputed below from the point's exact acq day
                p[f"hls_{k}"] = np.where(inb, v[np.clip(gr, 0, gnrow - 1), np.clip(gc, 0, gncol - 1)], np.nan)
            p["hls_days_since_gup"] = p["acq_doy"] - p["hls_midGUP"]
            p["hls_days_since_peak"] = p["acq_doy"] - p["hls_peakDOY"]
            p["hls_lai_acq_30m"] = np.where(inb, stage["lai_acq"][np.clip(gr, 0, gnrow - 1), np.clip(gc, 0, gncol - 1)], np.nan)
            p["hls_rel_lai_30m"] = np.where(inb, stage["rel_lai"][np.clip(gr, 0, gnrow - 1), np.clip(gc, 0, gncol - 1)], np.nan)
            all_pts.append(p)

    out = pd.concat(all_pts, ignore_index=True)
    Path(a.points_out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.points_out, index=False)
    logger.info("Wrote %s (%d rows)", a.points_out, len(out))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--points", default="data/derived/year_effect_points.csv")
    ap.add_argument("--id-col", default="point_id")
    ap.add_argument("--points-out", default="data/derived/year_effect_acq_covariates.csv")
    ap.add_argument("--outdir", default="data/derived/acq_covariates")
    ap.add_argument("--domain", default="CRBU")
    ap.add_argument("--years", nargs="+", type=int, default=[2018, 2025])
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--force-glt", action="store_true",
                    help="redo only the GLT/shade pass (HLS stage rasters reused)")
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    return run(a)


if __name__ == "__main__":
    raise SystemExit(main())
