#!/usr/bin/env python
"""
extract_endmember_spectra.py — unmixing stage 3: AOP reflectance spectra at
the stage-1 endmember candidates (docs/unmixing_plan.md).

Input: data/derived/endmembers/endmember_candidates_<D>_<Y>.gpkg (stage 1,
read with sqlite3, so no GDAL/PROJ is needed). Candidates are 1 m pixel
centres, and point_id is unique within a domain.

Per candidate, from the icechunk virtual store (same reader as
extract_year_effect_spectra.py):
  rfl1_band_*   the candidate pixel
  rfl3_band_*   mean of the valid pixels in its 3x3 neighbourhood
  n3            valid pixels in the 3x3 (9 = full)
  sd3_mean      mean over bands of the 3x3 per-band SD
  sa3_mean/max  spectral angle (degrees) from the pixel to its valid
                neighbours: a purity score for pruning
  ndvi1         NDVI (860/660) of the pixel, checked against the stage-1
                ndvi to confirm the grids line up
All stage-1 attributes are carried through (geometry dropped).

The store is chunked (25 bands, 500 rows, 500 cols), so one point read pulls
every band chunk of its 500x500 block. Points are therefore grouped by block:
each block is read once (bounding box of its points + 1 px) and every point
in it is extracted from memory.

Resumable: one parquet part per stage-1 tile in <output>_parts/; reruns skip
finished tiles and redo any tile that was in progress. Parts are keyed by tile
only: delete <output>_parts/ after rerunning stage 1 or changing --classes.

Hub (from the repo root; copy the stage-1 GeoPackages to
data/derived/endmembers/ first):
  python code/python/extract_endmember_spectra.py --domains CRBU ALMO UPTA

Required packages: icechunk xarray zarr numpy pandas pyarrow
"""

from __future__ import annotations

import argparse
import logging
import sqlite3
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_year_effect_spectra import NO_DATA_SENTINEL, open_aop_store  # noqa: E402

logger = logging.getLogger("extract_endmember_spectra")

BLOCK = 500          # store chunk height/width (pixels = metres)


class GridMismatch(Exception):
    """Candidate coordinates are not on the store's pixel centres."""


def read_candidates(gpkg: Path, classes: list[str] | None) -> pd.DataFrame:
    con = sqlite3.connect(gpkg)
    try:
        table = con.execute("select table_name from gpkg_contents "
                            "where data_type = 'features'").fetchone()[0]
        df = pd.read_sql(f'select * from "{table}"', con)
    finally:
        con.close()
    df = df.drop(columns=[c for c in ("fid", "geom") if c in df.columns])
    if classes:
        df = df[df["class"].isin(classes)]
    return df.reset_index(drop=True)


def band_index(wls: np.ndarray, nm: float) -> int:
    return int(np.argmin(np.abs(wls - nm)))


def extract_block(da, pts: pd.DataFrame, wls: np.ndarray) -> list[dict]:
    """Read one bounding box for the points of a 500x500 block; one record per point."""
    x0, x1 = pts.x_utm.min() - 1, pts.x_utm.max() + 1
    y0, y1 = pts.y_utm.min() - 1, pts.y_utm.max() + 1
    sub = da.sel(northing=slice(y1 + 0.1, y0 - 0.1), easting=slice(x0 - 0.1, x1 + 0.1))
    if sub.sizes["northing"] == 0 or sub.sizes["easting"] == 0:
        return []
    cube = np.asarray(sub.transpose("wavelength", "northing", "easting").values, np.float32)
    cube[cube <= NO_DATA_SENTINEL] = np.nan
    north = sub["northing"].values
    east = sub["easting"].values
    nb = cube.shape[0]
    i_nir, i_red = band_index(wls, 860), band_index(wls, 660)
    out = []
    for p in pts.itertuples(index=False):
        r = int(round(north[0] - p.y_utm))
        c = int(round(p.x_utm - east[0]))
        if not (0 <= r < cube.shape[1] and 0 <= c < cube.shape[2]):
            continue
        if abs(north[r] - p.y_utm) > 0.01 or abs(east[c] - p.x_utm) > 0.01:
            raise GridMismatch(f"grid mismatch at point {p.point_id}: "
                               f"({p.x_utm}, {p.y_utm}) vs ({east[c]}, {north[r]})")
        px = cube[:, r, c]
        if np.all(np.isnan(px)):
            continue
        win = cube[:, max(r - 1, 0):r + 2, max(c - 1, 0):c + 2].reshape(nb, -1).T
        win = win[~np.all(np.isnan(win), axis=1)]
        mean3 = np.nanmean(win, axis=0)
        # spectral angle pixel -> each other valid neighbour, on bands valid in both
        angles = []
        for w in win:
            ok = ~(np.isnan(w) | np.isnan(px))
            if np.array_equal(w, px) or ok.sum() < 10:
                continue
            a, b = px[ok], w[ok]
            cos = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
            angles.append(np.degrees(np.arccos(np.clip(cos, -1, 1))))
        nir, red = px[i_nir], px[i_red]
        out.append(dict(
            point_id=int(p.point_id),
            n3=int(win.shape[0]),
            sd3_mean=float(np.nanmean(np.nanstd(win, axis=0))) if len(win) > 1 else np.nan,
            sa3_mean=float(np.mean(angles)) if angles else np.nan,
            sa3_max=float(np.max(angles)) if angles else np.nan,
            ndvi1=float((nir - red) / (nir + red)) if (nir + red) > 0 else np.nan,
            _px=px, _m3=mean3))
    return out


def run_domain(domain: str, a: argparse.Namespace) -> Path | None:
    gpkg = a.in_dir / f"endmember_candidates_{domain}_{a.year}.gpkg"
    if not gpkg.exists():
        logger.error("%s not found; copy the stage-1 GeoPackage there first", gpkg)
        return None
    pts = read_candidates(gpkg, a.classes)
    pts["bx"] = ((pts.x_utm - 0.5) // BLOCK).astype(int)
    pts["by"] = ((pts.y_utm - 0.5) // BLOCK).astype(int)
    tiles = sorted(pts["tile"].unique())
    if a.max_tiles:
        tiles = tiles[:a.max_tiles]
    logger.info("%s %d: %d candidates in %d tiles", domain, a.year,
                pts["tile"].isin(tiles).sum(), len(tiles))

    out = a.out_dir / f"endmember_spectra_{domain}_{a.year}.parquet"
    parts = out.with_name(out.stem + "_parts")
    parts.mkdir(parents=True, exist_ok=True)

    ds = open_aop_store(domain, a.year)
    da = ds.reflectance
    wls = np.asarray(ds.wavelength.values, float)
    nb = len(wls)
    pd.DataFrame({"band_number": np.arange(1, nb + 1), "wavelength_nm": wls}).to_csv(
        a.out_dir / f"endmember_spectra_{a.year}_wavelengths.csv", index=False)
    cols1 = [f"rfl1_band_{i + 1}" for i in range(nb)]
    cols3 = [f"rfl3_band_{i + 1}" for i in range(nb)]

    todo = [t for t in tiles if not (parts / f"{t}.parquet").exists()]
    logger.info("  %d tiles to do (%d already done)", len(todo), len(tiles) - len(todo))

    def do_tile(t: str) -> tuple[str, int, int]:
        tp = pts[pts["tile"] == t]
        recs = []
        for _, g in tp.groupby(["bx", "by"]):
            for attempt in range(3):                       # transient S3 stalls
                try:
                    recs += extract_block(da, g, wls)
                    break
                except GridMismatch:
                    raise
                except Exception as e:                     # noqa: BLE001
                    logger.warning("%s block retry %d: %s", t, attempt + 1, e)
                    time.sleep(5 * (attempt + 1))
            else:
                logger.error("%s: block failed 3 times; tile not written", t)
                return t, -1, len(tp)
        meta = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_")}
                             for r in recs])
        df = tp.drop(columns=["bx", "by"]).merge(meta, on="point_id", how="inner") \
            if recs else tp.iloc[:0]
        if recs:
            order = {r["point_id"]: i for i, r in enumerate(recs)}
            idx = df["point_id"].map(order).to_numpy()
            px = np.stack([recs[i]["_px"] for i in idx]).astype(np.float32)
            m3 = np.stack([recs[i]["_m3"] for i in idx]).astype(np.float32)
            df = pd.concat([df.reset_index(drop=True),
                            pd.DataFrame(px, columns=cols1),
                            pd.DataFrame(m3, columns=cols3)], axis=1)
        tmp = parts / f"{t}.parquet.tmp"            # rename: a killed write never looks done
        df.to_parquet(tmp, index=False)
        tmp.replace(parts / f"{t}.parquet")
        return t, len(df), len(tp)

    t0 = time.time()
    failed = []
    with ThreadPoolExecutor(a.workers) as ex:
        for k, (t, n, n_all) in enumerate(ex.map(do_tile, todo), 1):
            if n < 0:
                failed.append(t)
            if k % 10 == 0 or k == len(todo):
                el = (time.time() - t0) / 60
                logger.info("  %s %d/%d tiles (%.1f min, ~%.0f min left)", domain, k,
                            len(todo), el, el / k * (len(todo) - k))
    if failed:
        logger.error("%s: %d tiles failed (%s); rerun to retry", domain, len(failed),
                     ", ".join(failed[:5]))
        return None

    frames = [pd.read_parquet(parts / f"{t}.parquet") for t in tiles]
    df = pd.concat([f for f in frames if len(f)], ignore_index=True)
    df.to_parquet(out, index=False)

    # alignment check: stage-1 ndvi came from the same reflectance at the same pixel
    # Pearson r is dominated by near-zero-denominator pixels (deep shade, water,
    # negative red) where NDVI explodes and stage 1 clips at the Int16 limit
    # (+-3.2767), so compare robustly and only where |NDVI| <= 1.
    ok = df["ndvi1"].abs().le(1) & df["ndvi"].abs().le(1)
    d = (df.loc[ok, "ndvi1"] - df.loc[ok, "ndvi"]).abs()
    logger.info("Wrote %s: %d of %d candidates (missing %d)", out, len(df),
                int(pts["tile"].isin(tiles).sum()), int(pts["tile"].isin(tiles).sum() - len(df)))
    logger.info("  ndvi check |pixel - stage 1| (%d points with |NDVI| <= 1): "
                "within 0.001 %.2f%%, 99.9th pct %.4f, max %.4f", len(d),
                100 * d.le(0.001).mean(), d.quantile(0.999), d.max())
    return out


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--domains", nargs="+", default=["CRBU", "ALMO", "UPTA"])
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--in-dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--out-dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--classes", nargs="+", default=None,
                   help="Only these stage-1 classes (default: all, incl. shade_check).")
    p.add_argument("--workers", type=int, default=8,
                   help="Tiles read concurrently (each holds up to ~0.45 GB per block).")
    p.add_argument("--max-tiles", type=int, default=None, help="Smoke test: first N tiles.")
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level,
                        format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    a.out_dir.mkdir(parents=True, exist_ok=True)
    ok = [run_domain(d, a) for d in a.domains]
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main())
