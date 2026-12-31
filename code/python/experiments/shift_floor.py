#!/usr/bin/env python
"""Co-registration / texture noise floor for stable bare ground (round 1, E10).

For each dev stable-bare point, reads the 5x5 window around it in 2018 and 2025 and writes the 3x3-mean spectrum
at all nine 1-pixel offsets, so the scorecard's year delta can be compared with the delta between a point and its
1 m-shifted self in the same flight.

  python code/python/experiments/shift_floor.py   # -> data/derived/experiments/E10/shift_windows.parquet
"""
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from extract_year_effect_spectra import NO_DATA_SENTINEL, open_aop_store  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
log = logging.getLogger("shift_floor")
OUT = Path("data/derived/experiments/E10")


def main() -> int:
    S = pd.read_parquet("data/derived/benchmarks/stable_ground_CRBU.parquet",
                        columns=["kind", "point_id", "x_utm", "y_utm", "split"])
    S = S[S.kind.eq("bare") & S.split.eq("dev")].reset_index(drop=True)
    off = [(di, dj) for di in (-1, 0, 1) for dj in (-1, 0, 1)]
    rows = []
    for year in (2025, 2018):
        da = open_aop_store("CRBU", year).reflectance.transpose("wavelength", "northing", "easting")
        E, N = da.easting.values, da.northing.values
        j = np.abs(E[None, :] - S.x_utm.values[:, None]).argmin(1)
        i = np.abs(N[None, :] - S.y_utm.values[:, None]).argmin(1)
        ok = (np.abs(E[j] - S.x_utm) < 0.6) & (np.abs(N[i] - S.y_utm) < 0.6)
        for (bi, bj), g in S[ok].groupby([i[ok] // 500, j[ok] // 500]):
            k = g.index.to_numpy()
            ii = (i[k][:, None, None] + np.arange(-2, 3)[None, :, None]).repeat(5, 2)
            jj = (j[k][:, None, None] + np.arange(-2, 3)[None, None, :]).repeat(5, 1)
            W = np.asarray(da.isel(northing=xr.DataArray(ii.ravel(), dims="p"),
                                   easting=xr.DataArray(jj.ravel(), dims="p")).values, np.float32)
            W[W <= NO_DATA_SENTINEL] = np.nan
            W = W.T.reshape(len(k), 5, 5, -1)
            for (di, dj) in off:
                M = np.nanmean(W[:, 1 + di:4 + di, 1 + dj:4 + dj], axis=(1, 2))
                rows.append(pd.concat([pd.DataFrame(dict(point_id=g.point_id.values, year=year, di=di, dj=dj)),
                                       pd.DataFrame(M, columns=[f"b{b + 1}" for b in range(M.shape[1])])], axis=1))
            log.info("%d block %s: %d points", year, (bi, bj), len(k))
    OUT.mkdir(parents=True, exist_ok=True)
    R = pd.concat(rows, ignore_index=True)
    R.to_parquet(OUT / "shift_windows.parquet", index=False)
    log.info("wrote %d rows", len(R))
    return 0


if __name__ == "__main__":
    sys.exit(main())
