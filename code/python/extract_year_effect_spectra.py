#!/usr/bin/env python
"""
extract_year_effect_spectra.py — pull AOP reflectance spectra at the same
CRBU points from BOTH 2018 and 2025 imagery, for direct year-to-year
comparison.

Point sets:
  v1  data/derived/year_effect_points.csv              (code/joint/12)
  v2  data/derived/year_effect_v2/year_effect_v2_points.csv  (code/joint/26)
      data/derived/year_effect_v2/reextract_v1_points.csv     (v1 points that
      never got spectra in both years)
Several --points files may be given; they are concatenated (point_id must be
unique across them; v2 ids start at 100001).

For each point and year:
  - read a 9x9 m window of 1 m reflectance from the icechunk virtual Zarr
    store centred on (x_utm, y_utm), drop no-data pixels;
  - rfl_band_*   per-band mean over the central 3x3 m (unchanged semantics
                 from v1: no L2 normalization, no PCA);
  - rfl9_band_*  per-band mean over the full 9x9 m;
  - sd3_mean / sd9_mean: mean over bands of the per-band within-window SD
                 (a per-point noise / heterogeneity scalar);
  - ndvi on the 3x3 mean. Extra columns of the points file (purpose,
    stratum, family, fold, ...) are carried through.

Resumable: work is split into chunks of --chunk points per year and each
finished chunk is written to <output>_parts/; re-running skips finished
chunks, so a dropped Hub kernel costs at most one chunk.

Hub one-liner (from the repo root):
  python code/python/extract_year_effect_spectra.py \\
      --points data/derived/year_effect_v2/year_effect_v2_points.csv \\
               data/derived/year_effect_v2/reextract_v1_points.csv \\
      --output data/derived/year_effect_v2/year_effect_v2_spectra.parquet

Required packages: icechunk xarray zarr numpy pandas pyarrow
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
import xarray as xr

logger = logging.getLogger("extract_year_effect_spectra")

NO_DATA_SENTINEL = -9000.0   # NEON AOP reflectance no-data
HALF3, HALF9 = 1.5, 4.5      # half-widths (m) of the 3x3 and 9x9 windows
CARRY = ["point_type", "cover_class", "doy_band", "snow_free_doy", "purpose",
         "stratum", "family", "fold"]


def open_aop_store(domain: str, year: int) -> xr.Dataset:
    """Open the public icechunk virtual Zarr store for one (domain, year)."""
    import icechunk
    storage = icechunk.s3_storage(
        bucket="rmbl-chess-data",
        prefix=f"virtual/AOP/spectrometer/{domain}/{year}/",
        region="us-east-2",
        anonymous=True,
    )
    repo = icechunk.Repository.open(
        storage,
        authorize_virtual_chunk_access={
            "s3://rmbl-chess-data/": icechunk.Credentials.S3(
                icechunk.S3Credentials.Anonymous()),
        },
    )
    return xr.open_zarr(repo.readonly_session(branch="main").store)


def extract_point(da: xr.DataArray, band_dim: str, x: float, y: float):
    """-> dict of window statistics, or None if the window is empty."""
    sub = da.sel(northing=slice(y + HALF9, y - HALF9),        # descending
                 easting=slice(x - HALF9, x + HALF9))
    if sub.sizes["northing"] == 0 or sub.sizes["easting"] == 0:
        return None
    sub = sub.transpose(band_dim, "northing", "easting")
    cube = sub.values.astype(np.float64)
    nb = cube.shape[0]
    flat = cube.reshape(nb, -1).T
    flat = np.where(flat > NO_DATA_SENTINEL, flat, np.nan)
    nn, ee = np.meshgrid(sub["northing"].values, sub["easting"].values,
                         indexing="ij")
    in3 = ((np.abs(nn - y) <= HALF3) & (np.abs(ee - x) <= HALF3)).ravel()
    valid = ~np.all(np.isnan(flat), axis=1)
    v3, v9 = flat[valid & in3], flat[valid]
    if v3.shape[0] == 0:
        return None
    return dict(mean3=np.nanmean(v3, axis=0), mean9=np.nanmean(v9, axis=0),
                n3=int(v3.shape[0]), n9=int(v9.shape[0]),
                sd3=float(np.nanmean(np.nanstd(v3, axis=0))) if v3.shape[0] > 1 else np.nan,
                sd9=float(np.nanmean(np.nanstd(v9, axis=0))) if v9.shape[0] > 1 else np.nan)


def quick_ndvi(spec: np.ndarray, wls: np.ndarray) -> float:
    nir = spec[int(np.argmin(np.abs(wls - 860)))]
    red = spec[int(np.argmin(np.abs(wls - 660)))]
    return (nir - red) / (nir + red) if (nir + red) > 0 else np.nan


def run(args: argparse.Namespace) -> int:
    points = pd.concat([pd.read_csv(p) for p in args.points], ignore_index=True)
    dup = points["point_id"].duplicated()
    if dup.any():
        raise SystemExit(f"duplicate point_id across --points files: "
                         f"{points.loc[dup, 'point_id'].head().tolist()}")
    if args.max_points:
        points = points.head(args.max_points).copy()
    points = points.sort_values(["y_utm", "x_utm"]).reset_index(drop=True)  # chunk locality
    logger.info("Points: %d from %s", len(points), ", ".join(map(str, args.points)))

    out = Path(args.output)
    parts = out.with_name(out.stem + "_parts")
    parts.mkdir(parents=True, exist_ok=True)
    carry = [c for c in CARRY if c in points.columns]

    wls_ref = None
    for yr in args.years:
        logger.info("Opening %s %d virtual store ...", args.domain, yr)
        ds = open_aop_store(args.domain, yr)
        da = ds.reflectance
        band_dim = next(d for d in da.dims if d not in ("northing", "easting"))
        wls = np.asarray(ds.wavelength.values, dtype=float)
        if wls_ref is None:
            wls_ref = wls
            pd.DataFrame({"band_number": np.arange(1, len(wls) + 1),
                          "wavelength_nm": wls}).to_csv(
                out.with_name(out.stem + "_wavelengths.csv"), index=False)
        elif np.max(np.abs(wls - wls_ref)) > 5:
            logger.warning("Wavelength drift between years > 5 nm; downstream "
                           "should match bands by wavelength.")
        nb = len(wls)
        cols3 = [f"rfl_band_{i + 1}" for i in range(nb)]
        cols9 = [f"rfl9_band_{i + 1}" for i in range(nb)]

        n_chunks = int(np.ceil(len(points) / args.chunk))
        t_year = time.time()
        for k in range(n_chunks):
            part = parts / f"{yr}_{k:05d}.parquet"
            if part.exists():
                continue
            chunk = points.iloc[k * args.chunk:(k + 1) * args.chunk]

            def work(row):
                try:
                    return extract_point(da, band_dim, row.x_utm, row.y_utm)
                except Exception as e:                     # noqa: BLE001
                    logger.warning("point %s year %d: %s", row.point_id, yr, e)
                    return None

            t0 = time.time()
            with ThreadPoolExecutor(args.workers) as ex:
                res = list(ex.map(work, chunk.itertuples(index=False)))
            rows, m3, m9 = [], [], []
            for row, r in zip(chunk.itertuples(index=False), res):
                if r is None:
                    continue
                rec = {"point_id": int(row.point_id), "year": yr,
                       "x_utm": row.x_utm, "y_utm": row.y_utm}
                rec.update({c: getattr(row, c) for c in carry})
                rec.update(n_pixels=r["n3"], n_pixels9=r["n9"],
                           sd3_mean=r["sd3"], sd9_mean=r["sd9"],
                           ndvi=quick_ndvi(r["mean3"], wls))
                rows.append(rec); m3.append(r["mean3"]); m9.append(r["mean9"])
            df = pd.DataFrame(rows)
            if rows:
                df = pd.concat([df,
                                pd.DataFrame(np.asarray(m3, np.float32), columns=cols3),
                                pd.DataFrame(np.asarray(m9, np.float32), columns=cols9)],
                               axis=1)
            df.to_parquet(part, index=False)
            logger.info("  %d chunk %d/%d: %d/%d ok (%.0fs; year %.1f min)",
                        yr, k + 1, n_chunks, len(rows), len(chunk),
                        time.time() - t0, (time.time() - t_year) / 60)

    frames = [pd.read_parquet(p) for p in sorted(parts.glob("*.parquet"))]
    frames = [f for f in frames if len(f)]
    df = pd.concat(frames, ignore_index=True)
    df.to_parquet(out, index=False)
    logger.info("Wrote %s (%d rows: %s)", out, len(df),
                df.groupby("year").size().to_dict())
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--points", type=Path, nargs="+",
                   default=[Path("data/derived/year_effect_points.csv")])
    p.add_argument("--output", type=Path,
                   default=Path("data/derived/year_effect_spectra.parquet"))
    p.add_argument("--years", nargs="+", type=int, default=[2018, 2025])
    p.add_argument("--domain", default="CRBU")
    p.add_argument("--workers", type=int, default=16,
                   help="Concurrent point reads (I/O bound).")
    p.add_argument("--chunk", type=int, default=250,
                   help="Points per checkpoint chunk.")
    p.add_argument("--max-points", type=int, default=None,
                   help="Limit to first N points (smoke testing).")
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    args = build_parser().parse_args()
    logging.basicConfig(level=args.log_level,
                        format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
