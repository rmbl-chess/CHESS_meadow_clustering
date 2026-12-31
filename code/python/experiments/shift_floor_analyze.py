#!/usr/bin/env python
"""E10 analysis: is the stable-bare year delta above the 1 m co-registration / texture floor?

Fractions use the adopted scorecard unmixer (defaults). Compares, per fraction, p95 |delta| of
  year      2018 (/ gain) vs 2025 at the same pixel (what the scorecard measures),
  shift     2025 vs 2025 shifted by one pixel (8 neighbours; same flight: texture + 1 m offset),
  shift18   2018 vs 2018 shifted by one pixel,
  best      2018 at the offset with the smallest spectral angle to 2025 (optimistic co-registration).
Also the SMR (local SVD) residual: cross-year vs within-year neighbour residual difference (plan obj-5 metric).

  python code/python/experiments/shift_floor_analyze.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import unmix_scorecard as U  # noqa: E402

E10 = Path("data/derived/experiments/E10")


def main() -> int:
    wl = pd.read_csv(U.EM / "endmember_spectra_2025_wavelengths.csv").wavelength_nm.to_numpy()
    nb = len(wl)
    g = pd.read_csv(U.EM / "endmember_gain_CRBU_2018.csv").sort_values("band_number").gain.to_numpy(float)
    R = pd.read_parquet(E10 / "shift_windows.parquet")
    bc = [f"b{i + 1}" for i in range(nb)]
    R[bc] = R[bc].astype(float)
    R.loc[R.year == 2018, bc] = R.loc[R.year == 2018, bc].to_numpy(float) / g
    X = {k: v.set_index("point_id")[bc] for k, v in R.groupby(["year", "di", "dj"])}
    ids = X[(2025, 0, 0)].index.intersection(X[(2018, 0, 0)].index)
    c25, c18 = X[(2025, 0, 0)].loc[ids].to_numpy(float), X[(2018, 0, 0)].loc[ids].to_numpy(float)
    ok = ~(U.snow_water(c25, wl) | U.snow_water(c18, wl)) & np.isfinite(c25).all(1) & np.isfinite(c18).all(1)
    ids = ids[ok]
    S = pd.read_parquet(U.BM / "stable_ground_CRBU.parquet").set_index("point_id")
    s25 = S.loc[ids, [f"s25_{i + 1}" for i in range(nb)]].to_numpy(float)
    chk = np.nanmedian(np.abs(X[(2025, 0, 0)].loc[ids].to_numpy(float) / s25 - 1))
    print(f"points {len(ids)}; centre window vs benchmark spectra, median |ratio - 1| = {chk:.4f}")
    A = U.Unmixer(pd.read_csv(U.EM / "endmember_library_2025.csv", low_memory=False), wl, 100.0, False)
    n = len(ids)
    run = lambda M: A.run(M, np.full(n, "CRBU"), np.zeros(n), np.zeros(n, bool))[["gv", "npv", "soil"]]  # noqa: E731
    F = {k: run(v.loc[ids].to_numpy(float)) for k, v in X.items()}
    nbrs = [(di, dj) for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di, dj) != (0, 0)]
    out = {}
    out["year"] = (F[(2018, 0, 0)] - F[(2025, 0, 0)]).abs().quantile(0.95)
    out["shift25"] = pd.concat([(F[(2025, *o)] - F[(2025, 0, 0)]).abs() for o in nbrs]).quantile(0.95)
    out["shift18"] = pd.concat([(F[(2018, *o)] - F[(2018, 0, 0)]).abs() for o in nbrs]).quantile(0.95)
    mask = U.band_mask(wl, U.LIB_RANGE) & np.isfinite(c25).all(0)
    ang = np.stack([np.degrees(np.arccos(np.clip(
        (X[(2018, *o)].loc[ids].to_numpy(float)[:, mask] * X[(2025, 0, 0)].loc[ids].to_numpy(float)[:, mask]).sum(1)
        / np.linalg.norm(X[(2018, *o)].loc[ids].to_numpy(float)[:, mask], axis=1)
        / np.linalg.norm(X[(2025, 0, 0)].loc[ids].to_numpy(float)[:, mask], axis=1), -1, 1)))
        for o in [(0, 0)] + nbrs], 1)
    best = np.nanargmin(np.nan_to_num(ang, nan=99), 1)
    offs = [(0, 0)] + nbrs
    Fb = pd.DataFrame(np.stack([F[(2018, *offs[b])].iloc[i].to_numpy() for i, b in enumerate(best)]),
                      columns=["gv", "npv", "soil"])
    out["best"] = (Fb - F[(2025, 0, 0)].reset_index(drop=True)).abs().quantile(0.95)
    T = pd.DataFrame(out).T.round(3)
    print("p95 |delta| by comparison:\n", T.to_string())
    share = pd.Series([offs[b] for b in best]).value_counts(normalize=True).round(3)
    print("best 2018 offset share (di, dj):", share.head(5).to_dict())
    # SMR residual stability
    L = pd.read_csv("data/derived/experiments/E12/svd_local_ems_2025.csv")
    E = L[L.draw.eq("all")].set_index("em").loc[list("SVD"), [f"b{i + 1:03d}" for i in range(nb)]].to_numpy(float)
    m2 = mask & np.isfinite(E).all(0)

    def resid(M):
        Fs, _ = U.svd_invert(E, M, m2)
        return M[:, m2] - Fs @ E[:, m2]
    r25 = resid(X[(2025, 0, 0)].loc[ids].to_numpy(float))
    ry = np.linalg.norm(resid(X[(2018, 0, 0)].loc[ids].to_numpy(float)) - r25, axis=1)
    rn = np.median(np.stack([np.linalg.norm(resid(X[(2025, *o)].loc[ids].to_numpy(float)) - r25, axis=1)
                             for o in nbrs]), 0)
    print(f"SMR residual |cross-year diff| median {np.median(ry):.4f} vs within-year neighbour {np.median(rn):.4f}; "
          f"share of points cross-year <= neighbour: {(ry <= rn).mean():.3f}")
    T.to_csv(E10 / "shift_floor_summary.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
