#!/usr/bin/env python
"""
sample_aop_noise.py — spatial shift-difference noise covariance of NEON AOP
reflectance, for an MNF basis (code/joint/29_representation_benchmark.R).

At each sampled location, read a W x W window of 1 m reflectance from the
icechunk store, L2-normalize every pixel over all 426 bands (as the
classifier does), and take horizontal and vertical neighbour differences.
Noise covariance = 0.5 * E[d d^T] over difference pairs whose norm is at or
below the window's --keep-quantile (drops edges between real surfaces, so
the estimate is not dominated by spatial texture). The same windows give
the median reflectance_uncertainty per band (relative and absolute).

Locations: --points CSV (x_utm, y_utm; e.g. the year-effect v2 points),
subsampled to --n per year.

Output (small, committable): <out>.npz with
  cov_shift (426x426), n_pairs, mean_l2 (426), unc_abs_med, unc_rel_med,
  wavelength_nm, band_number, year, domain

Hub usage (repo root):
  python code/python/sample_aop_noise.py --domain CRBU --years 2018 2025 \\
      --points data/derived/year_effect_v2/year_effect_v2_points.csv --n 400 \\
      --out data/derived/aop_noise/CRBU_noise
  # -> CRBU_noise_2018.npz, CRBU_noise_2025.npz

Required packages: icechunk xarray zarr numpy pandas
"""

from __future__ import annotations

import argparse
import logging
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_year_effect_spectra import NO_DATA_SENTINEL, open_aop_store  # noqa: E402

logger = logging.getLogger("sample_aop_noise")


def window_stats(ds, x: float, y: float, half: float, keep_q: float):
    sl = dict(northing=slice(y + half, y - half), easting=slice(x - half, x + half))
    r = ds.reflectance.sel(**sl).transpose("wavelength", "northing", "easting").values
    u = ds.reflectance_uncertainty.sel(**sl).transpose("wavelength", "northing", "easting").values
    r = r.astype(np.float64)
    bad = ~(r > NO_DATA_SENTINEL).all(axis=0)                  # (ny, nx)
    if bad.mean() > 0.5:
        return None
    nrm = np.sqrt((r ** 2).sum(axis=0))
    nrm[bad | (nrm == 0)] = np.nan
    z = r / nrm                                                # L2-normalized
    diffs = []
    for a, b in ((z[:, :, 1:], z[:, :, :-1]), (z[:, 1:, :], z[:, :-1, :])):
        dd = (a - b).reshape(z.shape[0], -1).T
        dd = dd[np.isfinite(dd).all(axis=1)]
        diffs.append(dd)
    D = np.vstack(diffs)
    if len(D) < 20:
        return None
    nd = np.sqrt((D ** 2).sum(axis=1))
    D = D[nd <= np.quantile(nd, keep_q)]
    zz = z.reshape(z.shape[0], -1)[:, ~bad.ravel()]
    rr = r.reshape(r.shape[0], -1)[:, ~bad.ravel()]
    uu = u.reshape(u.shape[0], -1)[:, ~bad.ravel()].astype(np.float64)
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        rel = np.where(rr > 0.01, uu / rr, np.nan)
        return dict(S=D.T @ D, n=len(D), zsum=zz.sum(axis=1), nz=zz.shape[1],
                    unc_abs=np.nanmedian(uu, axis=1), unc_rel=np.nanmedian(rel, axis=1))


def run(a: argparse.Namespace) -> int:
    pts = pd.read_csv(a.points)
    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    for year in a.years:
        ds = open_aop_store(a.domain, year)
        wl = ds["wavelength"].values.astype(float)
        p = pts.sample(min(a.n, len(pts)), random_state=year)
        nb = len(wl)
        S = np.zeros((nb, nb)); n = 0; zsum = np.zeros(nb); nz = 0
        ua, ur = [], []
        t0 = time.time()

        def job(xy):
            try:
                return window_stats(ds, xy[0], xy[1], a.window / 2, a.keep_quantile)
            except Exception as e:                               # noqa: BLE001
                logger.debug("window failed: %r", e)
                return None
        with ThreadPoolExecutor(a.workers) as ex:
            for k, res in enumerate(ex.map(job, zip(p["x_utm"], p["y_utm"])), 1):
                if res is not None:
                    S += res["S"]; n += res["n"]; zsum += res["zsum"]; nz += res["nz"]
                    ua.append(res["unc_abs"]); ur.append(res["unc_rel"])
                if k % 25 == 0:
                    logger.info("%d: %d/%d windows, %d pairs (%.0fs)", year, k, len(p), n,
                                time.time() - t0)
        if n == 0:
            logger.error("%d: no usable windows", year)
            return 1
        f = out.parent / f"{out.name}_{year}.npz"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            np.savez_compressed(
                f, cov_shift=0.5 * S / n, n_pairs=n, n_windows=len(ua),
                mean_l2=zsum / max(nz, 1), unc_abs_med=np.nanmedian(np.array(ua), axis=0),
                unc_rel_med=np.nanmedian(np.array(ur), axis=0), wavelength_nm=wl,
                band_number=np.arange(1, nb + 1), year=year, domain=a.domain,
                window_m=a.window, keep_quantile=a.keep_quantile)
        logger.info("Wrote %s (%d windows, %d pairs)", f, len(ua), n)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--domain", default="CRBU")
    p.add_argument("--years", type=int, nargs="+", default=[2018, 2025])
    p.add_argument("--points", type=Path,
                   default=Path("data/derived/year_effect_v2/year_effect_v2_points.csv"))
    p.add_argument("--n", type=int, default=400, help="windows per year")
    p.add_argument("--window", type=float, default=24.0, help="window size (m)")
    p.add_argument("--keep-quantile", type=float, default=0.5)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--out", type=Path, default=Path("data/derived/aop_noise/CRBU_noise"))
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
