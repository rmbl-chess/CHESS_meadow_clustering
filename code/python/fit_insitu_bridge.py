#!/usr/bin/env python
"""
fit_insitu_bridge.py — unmixing stage 3c: ground -> AOP bridge for the 2025
in-situ spectra (docs/unmixing_plan.md).

Pairs the 25 sunlit proximal (prx) plot spectra (1x1 m meadow plots, +-48 h of
the flight) with the mean 2025 AOP spectrum of the plot footprint pixels from
the ESS-DIVE site extraction, then fits a per-band GAIN (AOP / ground):

  gain_raw   median over plots of AOP / ground
  ci_lo/hi   90% bootstrap interval of that median (plots resampled)
  gain       gain_raw smoothed (running median, --smooth bands) within each
             run of valid bands; NaN on NEON fill bands and above 2290 nm
             (proximal spectra are noisy there)

Gain-only: across plots the per-band AOP-vs-ground r^2 is <= 0.2 (the plots
span a narrow reflectance range and 1 m footprint / geolocation error dominate
plot-to-plot differences), so an offset is not identifiable. The median ratio
is stable: ~1 (0.97-1.05) from 750 to 2290 nm, 0.78-0.88 in the visible.

Outputs (data/derived/endmembers/):
  insitu_bridge_<Y>.csv                 band_number, wavelength_nm, gain, ...
  insitu_bridge_<Y>.png                 ground vs AOP and the gain
  insitu_targets_<Y>_neon_bridged.csv   every in-situ target x gain: in-situ
                                        spectra on the AOP scale, for the
                                        hybrid-library arm (stage 5)
If endmember_review_<Y>.parquet exists (build_cluster_review.py apply):
  logs the spectral angle from each in-situ litter / soil target to the 25
  nearest kept image candidates of that class, raw and bridged (a check on
  targets the bridge was not fitted to), and writes
  insitu_litter_hybrid_<Y>.csv          contact-probe + proximal litter,
                                        UNBRIDGED, with those angles: the
                                        in-situ litter for the hybrid library

The bridge does not belong on flat surfaces: it moves in-situ soil and
contact-probe litter away from the image candidates (its visible gain is
canopy shading inside 1 m meadow pixels). Use it to put proximal PLOT spectra
on the AOP scale (stage 6a validation).

  python code/python/fit_insitu_bridge.py
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prune_endmember_candidates import INSITU_MAX, angles_deg  # noqa: E402

logger = logging.getLogger("fit_insitu_bridge")
FILL = -0.01


def running_median(g: np.ndarray, k: int) -> np.ndarray:
    """Running median within each run of finite values (no smoothing across gaps)."""
    out = np.full_like(g, np.nan)
    ok = np.isfinite(g)
    edges = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    for s, e in zip(edges[::2], edges[1::2]):
        out[s:e] = pd.Series(g[s:e]).rolling(k, center=True, min_periods=1).median().to_numpy()
    return out


def fit(a: argparse.Namespace) -> int:
    d = a.dir
    wl = pd.read_csv(a.wavelengths)["wavelength_nm"].to_numpy()
    nb = len(wl)
    bcols = [f"b{i + 1:03d}" for i in range(nb)]
    rcols = [f"rfl_band_{i + 1}" for i in range(nb)]

    t = pd.read_csv(d / f"insitu_targets_{a.year}_neon.csv")
    meta = pd.read_csv(d / f"insitu_targets_{a.year}.csv")[["target_id", "site_number", "date"]]
    plots = t[t["class"] == "plot"].merge(meta, on="target_id")
    g = plots.groupby("site_number")[bcols].mean()

    x = pd.read_csv(a.site_spectra, usecols=["site_number"] + rcols)
    x = x[x.site_number.isin(g.index)]
    A = x.groupby("site_number")[rcols].mean()
    G = g.loc[A.index].to_numpy(float)
    A = A.to_numpy(float)
    A[np.isclose(A, FILL)] = np.nan
    G[:, wl > INSITU_MAX] = np.nan
    logger.info("%d plots paired (AOP pixels per plot: %s)", len(A),
                x.groupby("site_number").size().describe()[["min", "50%", "max"]].to_dict())

    ratio = A / G
    raw = np.nanmedian(ratio, axis=0)
    n = np.isfinite(ratio).sum(axis=0)
    raw[n < a.min_plots] = np.nan
    rng = np.random.default_rng(0)
    boot = np.array([np.nanmedian(ratio[rng.integers(0, len(ratio), len(ratio))], axis=0)
                     for _ in range(a.n_boot)])
    lo, hi = np.nanpercentile(boot, [5, 95], axis=0)
    gain = running_median(raw, a.smooth)
    r2 = np.array([np.corrcoef(G[:, j], A[:, j])[0, 1] ** 2
                   if np.isfinite(G[:, j]).sum() >= a.min_plots and np.isfinite(A[:, j]).all()
                   else np.nan for j in range(nb)])
    br = pd.DataFrame(dict(band_number=np.arange(1, nb + 1), wavelength_nm=wl, gain=gain,
                           gain_raw=raw, ci_lo=lo, ci_hi=hi, n_plots=n, r2_across_plots=r2))
    out = d / f"insitu_bridge_{a.year}.csv"
    br.round(5).to_csv(out, index=False)
    for w in (450, 550, 670, 860, 1250, 1650, 2100, 2250):
        r = br.iloc[int(np.argmin(np.abs(wl - w)))]
        logger.info("  %4d nm  gain %.3f  (90%% CI %.3f-%.3f)", w, r.gain, r.ci_lo, r.ci_hi)
    logger.info("Wrote %s (%d bands with a gain; max across-plot r^2 %.2f)",
                out, int(np.isfinite(gain).sum()), np.nanmax(r2))

    tb = t.copy()
    tb[bcols] = t[bcols].to_numpy(float) * gain
    tb.to_csv(d / f"insitu_targets_{a.year}_neon_bridged.csv", index=False)
    logger.info("Wrote %s", d / f"insitu_targets_{a.year}_neon_bridged.csv")

    plot_bridge(wl, G, A, br, d / f"insitu_bridge_{a.year}.png")
    check(a, t, tb, wl, gain, bcols)
    return 0


def plot_bridge(wl, G, A, br, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True)
    ax[0].plot(wl, np.nanmedian(G, 0), label="proximal plot (median of 25)")
    ax[0].plot(wl, np.nanmedian(A, 0), label="AOP plot footprint (median of 25)")
    ax[0].set_ylabel("reflectance")
    ax[0].legend()
    ax[1].fill_between(wl, br.ci_lo, br.ci_hi, alpha=.35, label="90% bootstrap CI")
    ax[1].plot(wl, br.gain_raw, lw=.6, color="grey", label="median AOP / ground")
    ax[1].plot(wl, br.gain, color="k", label="gain (smoothed)")
    ax[1].axhline(1, color="r", lw=.5)
    ax[1].set_ylim(.5, 1.5)
    ax[1].set_ylabel("AOP / ground")
    ax[1].set_xlabel("wavelength (nm)")
    ax[1].legend(loc="upper right")
    fig.savefig(path, dpi=110, bbox_inches="tight")
    logger.info("Wrote %s", path)


POOLS = {"litter": ("litter", "litter_alpine"), "soil": ("soil_open", "soil_bare")}
HYBRID = dict(subclass="litter", modes=("cp", "prx"))


def check(a, t, tb, wl, gain, bcols) -> None:
    """Angle from in-situ targets to the 25 nearest kept image candidates of
    their pool, raw and bridged; writes the hybrid litter set."""
    rv = a.dir / f"endmember_review_{a.year}.parquet"
    if not rv.exists():
        logger.info("no %s: skipping the check and the hybrid litter set", rv)
        return
    m = pd.read_parquet(rv, columns=["domain", "point_id", "subclass", "review_keep"])
    m = m[m.review_keep]
    ok = np.isfinite(gain)
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    rows = []
    for pool, subs in POOLS.items():
        sel = m[m.subclass.isin(subs)]
        spec = []
        for dom in sel.domain.unique():
            s = pd.read_parquet(a.dir / f"endmember_spectra_{dom}_{a.year}.parquet",
                                columns=["point_id"] + cols)
            spec.append(s[s.point_id.isin(sel[sel.domain == dom].point_id)][cols].to_numpy(float))
        S = np.vstack(spec)[:, ok]
        S = S[np.isfinite(S).all(axis=1)]
        tsel = (t.subclass == pool).to_numpy()
        r = t.loc[tsel, ["target_id", "mode", "class", "subclass"]].copy()
        for name, T in (("raw", t), ("bridged", tb)):
            ang = angles_deg(T.loc[tsel, bcols].to_numpy(float)[:, ok], S)
            r[f"angle_{name}"] = np.sort(ang, axis=1)[:, :25].mean(axis=1)
        rows.append(r)
        for mode, g in r.groupby("mode"):
            logger.info("  in-situ %-6s %-3s n=%2d -> %5d kept image %s: angle to 25 nearest, "
                        "median %.2f deg raw, %.2f bridged", pool, mode, len(g), len(S), pool,
                        g.angle_raw.median(), g.angle_bridged.median())
    ang = pd.concat(rows)
    # hybrid litter: field litter surfaces (contact probe, proximal), unbridged —
    # the bridge's visible gain is meadow-canopy shading, and it moves
    # contact-probe litter and soil AWAY from the image candidates
    h = ang[(ang.subclass == HYBRID["subclass"]) & ang["mode"].isin(HYBRID["modes"])]
    h = h.merge(t[["target_id"] + bcols], on="target_id")
    out = a.dir / f"insitu_litter_hybrid_{a.year}.csv"
    h.round(5).to_csv(out, index=False)
    logger.info("Wrote %s: %d litter targets (%s), unbridged, angle to image litter median %.2f deg",
                out, len(h), "/".join(HYBRID["modes"]), h.angle_raw.median())


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--site-spectra", type=Path,
                   default=Path("data/raw/ESS-DIVE-Spectra/site_extraction_spectra_2025 (1).csv"))
    p.add_argument("--wavelengths", type=Path,
                   default=Path("data/small_reference/neon_aop_2025_wavelengths.csv"))
    p.add_argument("--smooth", type=int, default=9, help="Running-median window (bands).")
    p.add_argument("--min-plots", type=int, default=15)
    p.add_argument("--n-boot", type=int, default=1000)
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level,
                        format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
    return fit(a)


if __name__ == "__main__":
    sys.exit(main())
