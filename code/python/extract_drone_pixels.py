#!/usr/bin/env python
"""
extract_drone_pixels.py — 2025 AOP reflectance at the drone-labelled pixels and
drone cells (docs/unmixing_plan.md, "Drone labels"). Run on the Hub: it reads the
icechunk virtual store, which is unreliable over home connections.

Inputs (data/derived/drone_review/, from build_drone_review.py + the labels):
  pixels.csv               pixel_id, domain, x, y (1 m AOP pixel centres)
  drone_pixels_2025.csv    pixel_id, label (the labelled subset)
  cells.csv                cell_id, site, domain, x, y (cell centre pixel)

Output: drone_aop_spectra_2025.parquet, one row per point:
  kind = "pixel" (key = pixel_id, with label) or "cell" (key = cell_id; the
  3x3 pixels around the cell centre, dx/dy in -1..1), rfl1_band_1..N with
  no-data as NaN. One bounding-box read per 500 x 500 store block, resumable
  parts under drone_aop_parts_2025/, retries on S3 stalls.

  --subs: instead, the Task C substrate pixels (subs.csv) -> 
  drone_substrate_spectra_<Y>.parquet (kind = "sub", key = sub_id). Only the
  points are pulled from each block, so it also runs locally (~10 s per block).

  python code/python/extract_drone_pixels.py
  python code/python/extract_drone_pixels.py --subs
"""

from __future__ import annotations

import argparse
import logging
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_year_effect_spectra import NO_DATA_SENTINEL, open_aop_store  # noqa: E402

logger = logging.getLogger("extract_drone_pixels")
BLOCK = 500


def load_points(d: Path) -> pd.DataFrame:
    p = pd.read_csv(d / "pixels.csv")
    lab = pd.read_csv(d / "drone_pixels_2025.csv")[["pixel_id", "label"]]
    p = p.merge(lab, on="pixel_id")[["pixel_id", "domain", "x", "y", "label"]]
    p = p.assign(kind="pixel", key=p.pixel_id, dx=0, dy=0)
    c = pd.read_csv(d / "cells.csv")[["cell_id", "domain", "x", "y"]]
    cc = pd.concat([c.assign(dx=dx, dy=dy, x=c.x + dx, y=c.y + dy)
                    for dx in (-1, 0, 1) for dy in (-1, 0, 1)], ignore_index=True)
    cc = cc.assign(kind="cell", key=cc.cell_id, label=None)
    return pd.concat([p.drop(columns="pixel_id"), cc.drop(columns="cell_id")], ignore_index=True)


def load_drys(d: Path) -> pd.DataFrame:
    """Task D cells: the 3x3 pixels around each cell centre, kind "dry"."""
    c = pd.read_csv(d / "drys.csv")[["dry_id", "domain", "x", "y"]]
    cc = pd.concat([c.assign(dx=dx, dy=dy, x=c.x + dx, y=c.y + dy)
                    for dx in (-1, 0, 1) for dy in (-1, 0, 1)], ignore_index=True)
    return cc.rename(columns={"dry_id": "key"}).assign(kind="dry", label=None)


def load_subs(d: Path) -> pd.DataFrame:
    s = pd.read_csv(d / "subs.csv")[["sub_id", "domain", "x", "y"]]
    return s.rename(columns={"sub_id": "key"}).assign(kind="sub", label=None, dx=0, dy=0)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--dir", type=Path, default=Path("data/derived/drone_review"))
    ap.add_argument("--year", type=int, default=2025)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--retries", type=int, default=8)
    ap.add_argument("--subs", action="store_true", help="Task C substrate pixels instead.")
    ap.add_argument("--drys", action="store_true", help="Task D dryland cells (3x3 pixels) instead.")
    a = ap.parse_args()
    logging.basicConfig(level="INFO", format="%(asctime)s  %(levelname)-8s %(message)s",
                        datefmt="%H:%M:%S")
    import xarray as xr
    scattered = a.subs or a.drys
    pts = load_subs(a.dir) if a.subs else load_drys(a.dir) if a.drys else load_points(a.dir)
    tag = "sub" if a.subs else "dry" if a.drys else "aop"
    parts = a.dir / f"drone_{tag}_parts_{a.year}"
    parts.mkdir(exist_ok=True)
    failed = []
    for dom, g in pts.groupby("domain"):
        da = open_aop_store(dom, a.year).reflectance.transpose("wavelength", "northing", "easting")
        E, N = da.easting.values, da.northing.values
        g = g.assign(j=np.searchsorted(E, g.x.values), i=np.searchsorted(-N, -g.y.values))
        ok = (g.j < len(E)) & (g.i < len(N))
        ok[ok] = (np.abs(E[g.j[ok]] - g.x[ok]) < 0.01) & (np.abs(N[g.i[ok]] - g.y[ok]) < 0.01)
        if (~ok).any():
            logger.warning("%s: %d points off the AOP grid, skipped", dom, int((~ok).sum()))
        g = g[ok].assign(bi=lambda t: t.i // BLOCK, bj=lambda t: t.j // BLOCK)
        blocks = list(g.groupby(["bi", "bj"]))
        logger.info("%s: %d points in %d blocks", dom, len(g), len(blocks))

        def read(item, dom=dom, da=da):
            (bi, bj), b = item
            f = parts / f"{dom}_{bi}_{bj}.parquet"
            if f.exists():
                return True
            for attempt in range(a.retries):
                try:
                    if scattered:                       # scattered points: no bounding cube
                        X = np.asarray(da.isel(northing=xr.DataArray(b.i.to_numpy(), dims="p"),
                                               easting=xr.DataArray(b.j.to_numpy(), dims="p"))
                                       .values, np.float32).T
                    else:
                        i0, j0 = b.i.min(), b.j.min()
                        cube = np.asarray(da.isel(northing=slice(i0, b.i.max() + 1),
                                                  easting=slice(j0, b.j.max() + 1)).values, np.float32)
                    break
                except Exception as e:                  # noqa: BLE001  transient S3 stalls
                    logger.warning("%s block %s retry %d: %s", dom, (bi, bj), attempt + 1, str(e)[:100])
                    time.sleep(10 * (attempt + 1))
            else:
                return False
            if not scattered:
                X = cube[:, b.i.to_numpy() - i0, b.j.to_numpy() - j0].T
            X[X <= NO_DATA_SENTINEL] = np.nan
            out = pd.concat([b.drop(columns=["bi", "bj"]).reset_index(drop=True),
                             pd.DataFrame(X, columns=[f"rfl1_band_{k + 1}" for k in range(X.shape[1])])],
                            axis=1)
            out.to_parquet(f.with_suffix(".tmp"), index=False)
            f.with_suffix(".tmp").replace(f)
            return True

        with ThreadPoolExecutor(a.workers) as ex:
            for (k, _), done in zip(blocks, ex.map(read, blocks)):
                if not done:
                    failed.append((dom, k))
    if failed:
        logger.error("%d blocks failed (%s); rerun to retry", len(failed), failed)
        return 1
    df = pd.concat([pd.read_parquet(f) for f in sorted(parts.glob("*.parquet"))], ignore_index=True)
    out = a.dir / {"sub": f"drone_substrate_spectra_{a.year}.parquet", "dry": f"drone_dryland_spectra_{a.year}.parquet",
                   "aop": f"drone_aop_spectra_{a.year}.parquet"}[tag]
    df.to_parquet(out, index=False)
    logger.info("Wrote %s: %d points (%s)", out, len(df), df.kind.value_counts().to_dict())
    return 0


if __name__ == "__main__":
    sys.exit(main())
