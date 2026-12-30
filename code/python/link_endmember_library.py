#!/usr/bin/env python
"""
link_endmember_library.py — unmixing stage 4d: a LINKED library for another
AOP year (default 2018 CRBU), built from the reviewed 2025 candidates instead
of a fresh stage 1-4b pass (docs/unmixing_plan.md, "Linked 2018 library").

A 2025 review_keep candidate (after the review relabels) is re-read at the
same 1 m pixel in the target year. Where the material has not changed, the
pair agrees; where it has (herb phenology, snow, litter turnover), it does
not. The target-year spectrum is kept as a candidate when it is still
consistent with its 2025 label.

  points   the linked points, with their base-year spectra embedded (so the
           Hub needs only this one file). Default: every base-year candidate
           in the domain. --max-blocks N > 0 subsamples instead (bandwidth-
           limited runs): every block holding a base-year library endmember,
           then greedily the blocks adding the most candidates of the
           least-filled subclasses, until each has --per-subclass
  extract  read the target year at those points, one bounding-box read per
           500 x 500 store block (resumable parts, retries on S3 stalls).
           Per point: the centre pixel, the 3x3 mean, neighbourhood
           heterogeneity, and the angle from the base-year spectrum to each
           of the 9 target-year pixels around it (co-registration check).
           --shift DY,DX reads the target year offset by whole pixels
  gain     the per-band radiometric gain target/base, fitted on homogeneous
           mineral pairs (soil + rock subclasses) that did not change: two
           passes, the second refitting on pairs within their subclass angle
           threshold after the first gain. Writes endmember_gain_<D>_<Y>.csv.
           The year-effect check (docs/unmixing_plan.md, stage 4d) shows this
           is a uniform multiplicative gain that applies to every material.
  link     divides the target-year spectra by the gain (if present; --no-gain
           to skip), so the angle cut and the library see material change only
           and the target-year library is on the base-year radiometric scale
           (unmix target-year imagery divided by the same gain);
           logs the co-registration check (which 3x3 offset best matches the
           base-year spectrum, on heterogeneous neighbourhoods);
           per pair: spectral angle, brightness ratio, NDVI in both years;
           linked_keep = valid in both, angle <= the subclass threshold, and
           |log brightness ratio| <= --max-log-ratio. Writes the target-year
           review + spectra files in the stage-4c layout, so
             build_endmember_library.py --year 2018 --domains CRBU
           prunes them unchanged.
  dryland  the target-year dryland_shrub median, in three parts so the Hub
           needs only one small file:
             dryland-points   (local) base-year crown footprint pixels in the
                              domain, the base-year crown spectra and the
                              target year's own dryland crowns
             dryland-extract  (Hub) target-year reflectance at those pixels
                              (shrubs persist)
             dryland          (local) median of re-read + own crowns, divided
                              by the gain; appended to endmember_library_<Y>.csv
                              (stratum_only), with its angle to the base median
  pool     the pooling test, per class and subclass: can one year's bundle
           model the other year's pool (cross-year CoB at the 4c RMSE)? The
           per-band median ratio target/2025 of linked pairs shows any
           radiometric offset. Writes endmember_pooling_<Y>.csv

Angle thresholds: the paired angle of linked pixels includes 1 m
geolocation error between flights, so thresholds are relative to each
subclass's own spread: median + 2 MAD, capped at --max-angle. Pairs whose
3x3 neighbourhood is homogeneous in both years (sa3_mean <= --homog-max)
are insensitive to that error; the pooling test's radiometric ratios use
them only.

  python code/python/link_endmember_library.py points
  python code/python/link_endmember_library.py extract
  python code/python/link_endmember_library.py gain
  python code/python/link_endmember_library.py link
  python code/python/build_endmember_library.py --year 2018 --domains CRBU --no-dryland
  python code/python/link_endmember_library.py dryland-points     # local
  python code/python/link_endmember_library.py dryland-extract    # Hub
  python code/python/link_endmember_library.py dryland
  python code/python/link_endmember_library.py pool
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
from build_endmember_library import RELABEL, model  # noqa: E402
from extract_endmember_spectra import BLOCK, GridMismatch, band_index, extract_block  # noqa: E402
from extract_year_effect_spectra import NO_DATA_SENTINEL  # noqa: E402
from extract_year_effect_spectra import open_aop_store  # noqa: E402
from prune_endmember_candidates import LIB_RANGE, angles_deg, band_mask, fill_bands  # noqa: E402

logger = logging.getLogger("link_endmember_library")
META = ["domain", "cluster", "dem"]      # base-year metadata the 4c pruning reads
GAIN_FIT = ("soil_bare", "soil_open", "soil_alpine", "rock")
STABLE = ("soil", "rock", "conifer", "water", "lichen_rock", "wood")   # pooling hypotheses


def paths(a) -> dict:
    d, Y, D = a.dir, a.year, a.domain
    return dict(points=d / f"endmember_link_points_{D}_{Y}.parquet",
                parts=d / f"endmember_link_{D}_{Y}_win",
                raw=d / f"endmember_link_spectra_{D}_{Y}.parquet",
                review=d / f"endmember_review_{Y}.parquet",
                spectra=d / f"endmember_spectra_{D}_{Y}.parquet",
                gain=d / f"endmember_gain_{D}_{Y}.csv",
                dry_points=d / f"endmember_dryland_points_{D}_{Y}.parquet",
                dry_crowns=d / f"endmember_dryland_crowns_{D}_{Y}.parquet",
                dry_spectra=d / f"endmember_dryland_spectra_{D}_{Y}.parquet",
                pooling=d / f"endmember_pooling_{Y}.csv")


def base_candidates(a) -> pd.DataFrame:
    m = pd.read_parquet(a.dir / f"endmember_review_{a.base_year}.parquet")
    m = m[m.review_keep & (m.domain == a.domain)].copy()
    rl = m.review_relabel.map(RELABEL)
    has = rl.notna()
    m.loc[has, "class"] = rl[has].str[0]
    m.loc[has, "subclass"] = rl[has].str[1]
    m["bx"] = ((m.x_utm - 0.5) // BLOCK).astype(int)
    m["by"] = ((m.y_utm - 0.5) // BLOCK).astype(int)
    return m


def points(a) -> int:
    m = base_candidates(a)
    lib = pd.read_csv(a.dir / f"endmember_library_{a.base_year}.csv", usecols=["domain", "point_id"])
    lib_ids = set(pd.to_numeric(lib[lib.domain == a.domain].point_id, errors="coerce").dropna()
                  .astype(int))
    blk = m.groupby(["bx", "by"]).subclass.value_counts().unstack(fill_value=0)
    chosen = set(m[m.point_id.isin(lib_ids)].set_index(["bx", "by"]).index)
    if a.max_blocks <= 0:
        chosen = set(blk.index)
    need = pd.Series(a.per_subclass, index=blk.columns, dtype=float)
    have = blk.loc[list(chosen)].sum() if chosen else need * 0
    while 0 < a.max_blocks and len(chosen) < a.max_blocks:
        deficit = (need - have).clip(lower=0)
        if deficit.sum() == 0:
            break
        rest = blk.drop(index=list(chosen))
        score = np.minimum(rest.to_numpy(), deficit.to_numpy()).sum(1)
        score = pd.Series(score, index=rest.index)
        if score.max() <= 0:
            break
        b = score.idxmax()
        chosen.add(b)
        have = have + blk.loc[b]
    sel = m.set_index(["bx", "by"]).index.isin(list(chosen))
    p = m[sel].copy()
    p["in_base_library"] = p.point_id.isin(lib_ids)
    s = pd.read_parquet(a.dir / f"endmember_spectra_{a.domain}_{a.base_year}.parquet")
    cols = [c for c in s.columns if c.startswith("rfl1_band_")]
    s = s.set_index("point_id").loc[p.point_id, cols].astype(np.float32)
    s.columns = [c.replace("rfl1_", "base_") for c in cols]
    p = pd.concat([p[["point_id", "class", "subclass", *META, "x_utm", "y_utm", "bx", "by",
                      "sa3_mean", "ndvi1", "in_base_library"]].reset_index(drop=True),
                   s.reset_index(drop=True)], axis=1)
    p.to_parquet(paths(a)["points"], index=False)
    logger.info("%d blocks (%d hold library endmembers) -> %d linked points; per subclass: %s",
                len(chosen), m[m.point_id.isin(lib_ids)].groupby(["bx", "by"]).ngroups,
                len(p), p.subclass.value_counts().to_dict())
    return 0


OFFSETS = [(dy, dx) for dy in (-1, 0, 1) for dx in (-1, 0, 1)]   # rows down, cols right


def sync(a) -> int:
    """Bring the link points and target-year spectra in line with the current base-year
    review: drop points no longer review_keep (e.g. superseded crown candidates), and
    extract + append new ones (e.g. refresh_crown_candidates.py). `extract` alone would
    skip them, since its parts are keyed by block. Then rerun `link`."""
    P = paths(a)
    m = base_candidates(a)
    pts, raw = pd.read_parquet(P["points"]), pd.read_parquet(P["raw"])
    gone = ~pts.point_id.isin(m.point_id)
    pts = pts[~gone]
    raw = raw[raw.point_id.isin(pts.point_id)]
    new = m[~m.point_id.isin(pts.point_id)].copy()
    logger.info("sync: %d points no longer kept in %d (%s) dropped; %d new (%s)", int(gone.sum()),
                a.base_year, pd.read_parquet(P["points"])[gone].subclass.value_counts().to_dict(),
                len(new), new.subclass.value_counts().to_dict())
    if len(new):
        lib = pd.read_csv(a.dir / f"endmember_library_{a.base_year}.csv", usecols=["domain", "point_id"])
        lib_ids = set(pd.to_numeric(lib[lib.domain == a.domain].point_id, errors="coerce").dropna()
                      .astype(int))
        new["in_base_library"] = new.point_id.isin(lib_ids)
        s = pd.read_parquet(a.dir / f"endmember_spectra_{a.domain}_{a.base_year}.parquet")
        cols = [c for c in s.columns if c.startswith("rfl1_band_")]
        s = s.set_index("point_id").loc[new.point_id, cols].astype(np.float32)
        s.columns = [c.replace("rfl1_", "base_") for c in cols]
        newp = pd.concat([new[["point_id", "class", "subclass", *META, "x_utm", "y_utm", "bx", "by",
                               "sa3_mean", "ndvi1", "in_base_library"]].reset_index(drop=True),
                          s.reset_index(drop=True)], axis=1)
        tmp = argparse.Namespace(**vars(a))
        tmp.dir = P["points"].parent / f"{P['points'].stem}_sync"
        tmp.dir.mkdir(exist_ok=True)
        for f in tmp.dir.glob("*_win/*.parquet"):      # a fresh extract for this set
            f.unlink()
        newp.to_parquet(paths(tmp)["points"], index=False)
        if extract(tmp) != 0:
            return 1
        raw = pd.concat([raw, pd.read_parquet(paths(tmp)["raw"])], ignore_index=True)
        pts = pd.concat([pts, newp], ignore_index=True)
    pts.to_parquet(P["points"], index=False)
    raw.to_parquet(P["raw"], index=False)
    logger.info("sync: %d points, %d with target-year spectra; now rerun link", len(pts), len(raw))
    return 0


def read_windows(da, g: pd.DataFrame, base: np.ndarray, wls: np.ndarray, shift) -> pd.DataFrame:
    """One bounding-box read for a block's points: centre pixel, 3x3 mean, and per-offset angles."""
    dy, dx = shift
    x = g.x_utm.to_numpy() + dx
    y = g.y_utm.to_numpy() - dy
    sub = da.sel(northing=slice(y.max() + 1.1, y.min() - 1.1),
                 easting=slice(x.min() - 1.1, x.max() + 1.1))
    if sub.sizes["northing"] == 0 or sub.sizes["easting"] == 0:
        return pd.DataFrame()
    cube = np.asarray(sub.transpose("northing", "easting", "wavelength").values, np.float32)
    cube[cube <= NO_DATA_SENTINEL] = np.nan
    north, east = sub["northing"].values, sub["easting"].values
    i_nir, i_red = band_index(wls, 860), band_index(wls, 660)
    rows, px, m3 = [], [], []
    for k in range(len(g)):
        r, c = int(round(north[0] - y[k])), int(round(x[k] - east[0]))
        if not (0 <= r < cube.shape[0] and 0 <= c < cube.shape[1]):
            continue
        if abs(north[r] - y[k]) > 0.01 or abs(east[c] - x[k]) > 0.01:
            raise GridMismatch(f"grid mismatch at point {g.point_id.iat[k]}")
        p = cube[r, c]
        if np.all(np.isnan(p)):
            continue
        win = np.full((9, cube.shape[2]), np.nan, np.float32)
        for j, (oy, ox) in enumerate(OFFSETS):
            if 0 <= r + oy < cube.shape[0] and 0 <= c + ox < cube.shape[1]:
                win[j] = cube[r + oy, c + ox]
        b = base[k]
        # bands valid in the base spectrum and the centre pixel (drops NaN and -0.01 fill bands)
        ok = np.isfinite(b) & np.isfinite(p) & (b > -0.005) & (p > -0.005)
        W, bb = win[:, ok], b[ok]
        good = np.isfinite(W).all(1)
        W = np.nan_to_num(W)
        cos = W @ bb / (np.linalg.norm(W, axis=1) * np.linalg.norm(bb) + 1e-12)
        ang = np.where(good, np.degrees(np.arccos(np.clip(cos, -1, 1))), np.nan)
        Wc = W / (np.linalg.norm(W, axis=1, keepdims=True) + 1e-12)
        sa = np.where(good, np.degrees(np.arccos(np.clip(Wc @ Wc[4], -1, 1))), np.nan)
        sa = np.delete(sa, 4)
        nir, red = p[i_nir], p[i_red]
        rows.append(dict(point_id=int(g.point_id.iat[k]), sa3_mean=float(np.nanmean(sa)),
                         ndvi1=float((nir - red) / (nir + red)) if (nir + red) > 0 else np.nan,
                         **{f"ang_{oy:+d}{ox:+d}": float(ang[j])
                            for j, (oy, ox) in enumerate(OFFSETS)}))
        px.append(p)
        with warnings.catch_warnings():               # all-NaN no-data bands
            warnings.simplefilter("ignore", RuntimeWarning)
            m3.append(np.nanmean(win, axis=0))
    if not rows:
        return pd.DataFrame()
    nb = cube.shape[2]
    return pd.concat([pd.DataFrame(rows),
                      pd.DataFrame(np.stack(px), columns=[f"rfl1_band_{i + 1}" for i in range(nb)]),
                      pd.DataFrame(np.stack(m3), columns=[f"m3_band_{i + 1}" for i in range(nb)])],
                     axis=1)


def extract(a) -> int:
    P = paths(a)
    pts = pd.read_parquet(P["points"])
    bcols = [c for c in pts.columns if c.startswith("base_band_")]
    shift = tuple(int(v) for v in a.shift.split(","))
    P["parts"].mkdir(parents=True, exist_ok=True)
    ds = open_aop_store(a.domain, a.year)
    da = ds.reflectance
    wls = np.asarray(ds.wavelength.values, float)
    pd.DataFrame({"band_number": np.arange(1, len(wls) + 1), "wavelength_nm": wls}).to_csv(
        a.dir / f"endmember_spectra_{a.year}_wavelengths.csv", index=False)
    if len(bcols) != len(wls):
        raise ValueError(f"{len(bcols)} base bands vs {len(wls)} target bands; rerun points")
    groups = {k: g for k, g in pts.groupby(["bx", "by"])}
    todo = [k for k in groups if not (P["parts"] / f"{k[0]}_{k[1]}.parquet").exists()]
    logger.info("%s %d: %d points in %d blocks, %d to do", a.domain, a.year, len(pts),
                len(groups), len(todo))

    def do(k):
        g = groups[k]
        for attempt in range(5):
            try:
                df = read_windows(da, g, g[bcols].to_numpy(np.float32), wls, shift)
                break
            except Exception as e:                          # noqa: BLE001  transient S3 stalls
                logger.warning("block %s retry %d: %s", k, attempt + 1, str(e)[:120])
                time.sleep(5 * (attempt + 1))
        else:
            return k, -1
        tmp = P["parts"] / f"{k[0]}_{k[1]}.parquet.tmp"
        df.to_parquet(tmp, index=False)
        tmp.replace(P["parts"] / f"{k[0]}_{k[1]}.parquet")
        return k, len(df)

    t0, failed = time.time(), []
    with ThreadPoolExecutor(a.workers) as ex:
        for i, (k, n) in enumerate(ex.map(do, todo), 1):
            if n < 0:
                failed.append(k)
            if i % 10 == 0 or i == len(todo):
                el = (time.time() - t0) / 60
                logger.info("  %d/%d blocks (%.1f min, ~%.0f min left)", i, len(todo), el,
                            el / i * (len(todo) - i))
    if failed:
        logger.error("%d blocks failed; rerun extract to retry", len(failed))
        return 1
    parts = [pd.read_parquet(f) for f in sorted(P["parts"].glob("*.parquet"))]
    df = pd.concat([p for p in parts if len(p)], ignore_index=True)
    df["shift"] = a.shift
    df.to_parquet(P["raw"], index=False)
    logger.info("Wrote %s: %d of %d points valid in %d", P["raw"], len(df), len(pts), a.year)
    return 0


def mad_cap(x: pd.Series, k: float, cap: float) -> float:
    med = x.median()
    return min(med + k * 1.4826 * (x - med).abs().median(), cap)


def coregistration(raw: pd.DataFrame, pts: pd.DataFrame, a) -> None:
    """Which target-year pixel of the 3x3 best matches the base-year spectrum.

    Only heterogeneous neighbourhoods carry the signal: where the 3x3 is uniform,
    every offset matches about equally. A whole-pixel misregistration shows as one
    non-centre offset winning far more often than its opposite.
    """
    ac = [f"ang_{oy:+d}{ox:+d}" for oy, ox in OFFSETS]
    R = raw.merge(pts[["point_id", "sa3_mean"]].rename(columns={"sa3_mean": "sa3_base"}),
                  on="point_id")
    R = R[(R.sa3_base >= 2 * a.homog_max) & R[ac].notna().all(axis=1)]
    if R.empty:
        logger.warning("co-registration: no heterogeneous neighbourhoods")
        return
    best = R[ac].to_numpy().argmin(1)
    share = pd.Series(np.bincount(best, minlength=9) / len(R), index=ac)
    grid = share.to_numpy().reshape(3, 3)
    dy = grid[2].sum() - grid[0].sum()            # + = target year best matches one row south
    dx = grid[:, 2].sum() - grid[:, 0].sum()      # + = one column east
    gain = (R[ac[4]] - R[ac].min(axis=1)).median()
    logger.info("co-registration (%d heterogeneous points, base sa3 >= %.1f deg, shift %s): share of "
                "best-matching 3x3 offset (row = dy -1/0/+1, col = dx -1/0/+1):\n%s\n"
                "net south-north %+.3f, east-west %+.3f; median angle gain of best over centre "
                "%.2f deg. A net share beyond about +-0.15 suggests rerunning extract with "
                "--shift.", len(R), 2 * a.homog_max, raw["shift"].iat[0],
                np.array2string(grid, precision=3), dy, dx, gain)


def pair_stats(X5: np.ndarray, X8: np.ndarray, mask: np.ndarray):
    """Validity, spectral angle (deg) and log brightness ratio target/base, per pair."""
    A, B = X5[:, mask], X8[:, mask]
    valid = np.isfinite(B).all(1) & ((B < -0.005).mean(1) <= 0.05)
    num = np.einsum("ij,ij->i", np.nan_to_num(A), np.nan_to_num(B))
    den = np.linalg.norm(np.nan_to_num(A), axis=1) * np.linalg.norm(np.nan_to_num(B), axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        ang = np.degrees(np.arccos(np.clip(num / np.where(den > 0, den, np.nan), -1, 1)))
        lr = np.log(np.nansum(B, 1) / np.nansum(A, 1))
    return valid, np.where(valid, ang, np.nan), np.where(valid, lr, np.nan)


def load_pairs(a):
    P = paths(a)
    pts = pd.read_parquet(P["points"])
    if not set(META) <= set(pts.columns):       # points files written before META was carried
        pts = pts.merge(base_candidates(a)[["point_id", *META]], on="point_id", how="left")
    raw = pd.read_parquet(P["raw"])
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    X5 = pts.set_index("point_id").loc[raw.point_id][[c.replace("rfl1_", "base_") for c in cols]] \
        .to_numpy(np.float32)
    X8 = raw[cols].to_numpy(np.float32)
    mask = band_mask(wl, LIB_RANGE) & ~fill_bands(X5) & ~fill_bands(X8)
    return P, pts, raw, wl, cols, X5, X8, mask


def read_gain(a, nb: int) -> np.ndarray | None:
    f = paths(a)["gain"]
    if a.no_gain or not f.exists():
        return None
    g = pd.read_csv(f).sort_values("band_number").gain.to_numpy(np.float32)
    if len(g) != nb:
        raise ValueError(f"{f}: {len(g)} bands, expected {nb}")
    return g


def gain(a) -> int:
    P, pts, raw, wl, cols, X5, X8, mask = load_pairs(a)
    m = pts.set_index("point_id").loc[raw.point_id].reset_index()
    homog = ((m.sa3_mean <= a.homog_max) & (raw.sa3_mean.to_numpy() <= a.homog_max)).to_numpy()
    fit = homog & m.subclass.isin(GAIN_FIT).to_numpy()
    valid, ang, lr = pair_stats(X5, X8, mask)
    use = fit & valid & (ang <= a.max_angle) & (np.abs(lr) <= a.max_log_ratio)   # pass 1: unchanged
    with np.errstate(invalid="ignore", divide="ignore"):
        R = X8 / X5
    G = np.nanmedian(R[use], axis=0)
    for _ in range(2):                          # refit on pairs within their own threshold after gain
        _, ang, lr = pair_stats(X5, X8 / np.where(mask, G, 1), mask)
        sub = m.subclass.to_numpy()
        thr = pd.Series(ang[fit & valid]).groupby(sub[fit & valid]).apply(
            lambda x: mad_cap(x, a.mad_k, a.max_angle))
        use = fit & valid & (ang <= pd.Series(sub).map(thr).to_numpy()) & (np.abs(lr) <= a.max_log_ratio)
        G = np.nanmedian(R[use], axis=0)
    out = pd.DataFrame({"band_number": np.arange(1, len(wl) + 1), "wavelength_nm": wl,
                        "gain": np.where(mask & np.isfinite(G), G, 1.0), "fitted": mask & np.isfinite(G),
                        "n_pairs": int(use.sum())})
    out.to_csv(P["gain"], index=False)
    summ = {f"{lo}-{hi}": round(float(np.nanmedian(G[mask & (wl >= lo) & (wl < hi)])), 3)
            for lo, hi in ((450, 520), (520, 600), (600, 700), (800, 900), (1000, 1300), (1500, 1750),
                           (2000, 2200), (2200, 2400))}
    logger.info("gain %d/%d from %d homogeneous unchanged mineral pairs (%s): %s -> %s", a.year,
                a.base_year, int(use.sum()), ", ".join(GAIN_FIT), summ, P["gain"])
    return 0


def link(a) -> int:
    P, pts, raw, wl, cols, X5, X8, mask = load_pairs(a)
    coregistration(raw, pts, a)
    G = read_gain(a, len(wl))
    if G is None:
        logger.warning("no radiometric gain applied (%s)", "--no-gain" if a.no_gain else
                       f"{P['gain']} missing; run gain first")
    else:
        X8 = X8 / G
        logger.info("target-year spectra divided by %s", P["gain"])
    valid, angle, lr = pair_stats(X5, X8, mask)
    L = pts[[c for c in pts.columns if not c.startswith("base_band_")]].merge(
        raw[["point_id", "sa3_mean", "ndvi1"]].rename(
        columns={"sa3_mean": "sa3_mean_t", "ndvi1": "ndvi_t"}), on="point_id")
    L = L.set_index("point_id").loc[raw.point_id].reset_index()
    L["angle_pair"] = angle
    L["log_ratio"] = lr
    L["valid_t"] = valid
    L["gain_applied"] = G is not None
    thr = L[valid].groupby("subclass").angle_pair.apply(lambda x: mad_cap(x, a.mad_k, a.max_angle))
    L["angle_max"] = L.subclass.map(thr)
    L["linked_keep"] = valid & (L.angle_pair <= L.angle_max) & (L.log_ratio.abs() <= a.max_log_ratio)
    L["homog"] = (L.sa3_mean <= a.homog_max) & (L.sa3_mean_t <= a.homog_max)

    s = L.groupby("subclass").agg(n=("point_id", "size"), valid=("valid_t", "mean"),
                                  angle_med=("angle_pair", "median"), angle_max=("angle_max", "first"),
                                  log_ratio_med=("log_ratio", "median"),
                                  ndvi_base=("ndvi1", "median"), ndvi_t=("ndvi_t", "median"),
                                  kept=("linked_keep", "sum"), homog=("homog", "mean"))
    s["kept_share"] = s.kept / s.n
    logger.info("linked pairs per subclass (%d vs %d):\n%s", a.year, a.base_year,
                s.round(3).to_string())

    # stage-4c layout for the target year: review flags + spectra
    rv = L.drop(columns=["bx", "by"]).copy()
    rv["year"] = a.year
    rv["review_keep"] = rv.linked_keep
    rv["review_relabel"] = None                 # relabels already applied to class/subclass
    rv["keep_basis"] = f"linked_{a.base_year}"
    rv.to_parquet(P["review"], index=False)
    pd.concat([raw[["point_id"]], pd.DataFrame(X8, columns=cols)], axis=1).to_parquet(
        P["spectra"], index=False)
    logger.info("Wrote %s (%d kept) and %s", P["review"], int(rv.review_keep.sum()), P["spectra"])
    return 0


def dryland_points(a) -> int:
    """Local: crown pixels to re-read, plus the base-year median and the target year's own crowns."""
    from build_endmember_library import DRYLAND_GENERA, DRYLAND_HERBACEOUS
    P = paths(a)
    sr = pd.read_csv(a.shrub_records)
    dry = sr[sr.genus.isin(DRYLAND_GENERA) & ~sr.species.isin(DRYLAND_HERBACEOUS)]
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    rc = [f"rfl_band_{i + 1}" for i in range(len(wl))]
    x = pd.read_csv(a.site_spectra.format(year=a.base_year),
                    usecols=["site_number", "site_type", "domain", "x_utm", "y_utm"] + rc)
    x = x[(x.site_type == "Shrub") & (x.domain == a.domain)
          & x.site_number.isin(dry[dry.Year == a.base_year].site_number)]
    pts = x[["site_number", "x_utm", "y_utm"]].reset_index(drop=True)
    pts["point_id"] = np.arange(len(pts))
    pts["bx"] = ((pts.x_utm - 0.5) // BLOCK).astype(int)
    pts["by"] = ((pts.y_utm - 0.5) // BLOCK).astype(int)
    pts.to_parquet(P["dry_points"], index=False)
    base = x.groupby("site_number")[rc].mean()
    own = pd.read_csv(a.site_spectra.format(year=a.year), usecols=["site_number"] + rc)
    own = own[own.site_number.isin(dry[dry.Year == a.year].site_number)].groupby("site_number")[rc].mean()
    pd.concat([base.assign(source=f"base_{a.base_year}"), own.assign(source=f"own_{a.year}")]) \
        .reset_index().to_parquet(P["dry_crowns"], index=False)
    logger.info("%d crown pixels (%d %d crowns) -> %s; %d base + %d own crowns -> %s", len(pts),
                len(base), a.base_year, P["dry_points"], len(base), len(own), P["dry_crowns"])
    return 0


def dryland_extract(a) -> int:
    """Hub: target-year reflectance at the base-year crown pixels."""
    P = paths(a)
    pts = pd.read_parquet(P["dry_points"])
    ds = open_aop_store(a.domain, a.year)
    wls = np.asarray(ds.wavelength.values, float)
    recs = []
    for _, g in pts.groupby(["bx", "by"]):
        for attempt in range(5):
            try:
                recs += extract_block(ds.reflectance, g, wls)
                break
            except Exception as e:                          # noqa: BLE001  transient S3 stalls
                logger.warning("retry %d: %s", attempt + 1, str(e)[:120])
                time.sleep(10 * (attempt + 1))
        else:
            logger.error("block failed; rerun")
            return 1
    rc = [f"rfl_band_{i + 1}" for i in range(len(wls))]
    px = pd.DataFrame(np.stack([r["_px"] for r in recs]), columns=rc)
    px.insert(0, "site_number", pts.set_index("point_id").loc[[r["point_id"] for r in recs]]
              .site_number.values)
    px.to_parquet(P["dry_spectra"], index=False)
    logger.info("Wrote %s: %d of %d crown pixels", P["dry_spectra"], len(px), len(pts))
    return 0


def dryland(a) -> int:
    """Local: target-year crown median (gain-corrected), appended to the target-year library."""
    P = paths(a)
    wls = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    nb = len(wls)
    rc = [f"rfl_band_{i + 1}" for i in range(nb)]
    cr = pd.read_parquet(P["dry_crowns"])
    base_med = np.median(cr[cr.source == f"base_{a.base_year}"][rc].to_numpy(float), axis=0)
    px = pd.read_parquet(P["dry_spectra"])
    crowns = [px.groupby("site_number")[rc].mean(),
              cr[cr.source == f"own_{a.year}"].set_index("site_number")[rc]]
    C = np.array(pd.concat(crowns).to_numpy(float), copy=True)
    C[C <= -9000] = np.nan
    G = read_gain(a, nb)
    if G is not None:                           # same radiometric scale as the linked library
        C = C / G
    med = np.nanmedian(C, axis=0)
    ok = band_mask(wls, LIB_RANGE) & np.isfinite(med) & np.isfinite(base_med) \
        & ~np.isclose(med, -0.01) & ~np.isclose(base_med, -0.01)
    ang = float(angles_deg(med[ok][None], base_med[ok][None])[0, 0])
    logger.info("%s %d dryland_shrub: %d re-read %d crowns + %d own %d crowns (gain %s); angle to "
                "the %d %s crown median %.2f deg", a.domain, a.year, len(crowns[0]), a.base_year,
                len(crowns[1]), a.year, "applied" if G is not None else "NOT applied",
                a.base_year, a.domain, ang)
    out = a.dir / f"endmember_library_{a.year}.csv"
    L = pd.read_csv(out, low_memory=False)
    L = L[L.subclass != "dryland_shrub"]
    bc = [f"b{i + 1:03d}" for i in range(nb)]
    row = {"domain": a.domain, "class": "gv", "subclass": "dryland_shrub",
           "point_id": f"crowns_{a.year}_linked_median", "rank": 1, "stratum": "dryland_shrub",
           "stratum_only": True,
           "n_crowns": len(C), "angle_to_base": round(ang, 3)} | dict(zip(bc, med))
    pd.concat([L, pd.DataFrame([row])], ignore_index=True).to_csv(out, index=False)
    logger.info("Appended to %s; rerun pool_endmember_library.py to carry it into the variants", out)
    return 0


def pool(a) -> int:
    """Cross-year CoB of the two bundles, per class and subclass."""
    P = paths(a)
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    nb = len(wl)
    bc = [f"b{i + 1:03d}" for i in range(nb)]
    cols = [f"rfl1_band_{i + 1}" for i in range(nb)]
    lib = {y: pd.read_csv(a.dir / f"endmember_library_{y}.csv") for y in (a.base_year, a.year)}
    lib = {y: L[L.domain == a.domain] for y, L in lib.items()}
    rv = pd.read_parquet(P["review"])
    kept = rv[rv.review_keep]
    S8 = pd.read_parquet(P["spectra"]).set_index("point_id").loc[kept.point_id][cols].to_numpy(np.float32)
    S5 = pd.read_parquet(a.dir / f"endmember_spectra_{a.domain}_{a.base_year}.parquet",
                         columns=["point_id"] + cols).set_index("point_id").loc[kept.point_id][cols] \
        .to_numpy(np.float32)
    mask = band_mask(wl, LIB_RANGE) & ~fill_bands(S5) & ~fill_bands(S8)
    for y in lib:
        mask &= np.isfinite(lib[y][bc].to_numpy(float)).all(0)

    class Cfg:                                   # the 4c CoB model and limits
        f_min, f_max = a.f_min, a.f_max
    rows = []
    for (cls, sub), g in kept.groupby(["class", "subclass"]):
        i = kept.index.get_indexer(g.index)
        pools = {a.base_year: S5[i][:, mask], a.year: S8[i][:, mask]}
        r = dict(**{"class": cls}, subclass=sub, n_linked=len(g),
                 stable_hypothesis=sub in STABLE or cls in STABLE)
        for ey in lib:
            E = lib[ey][lib[ey].subclass == sub][bc].to_numpy(np.float32)[:, mask]
            r[f"k_{ey}"] = len(E)
            for py, X in pools.items():
                if len(E) == 0:
                    r[f"cob_{ey}lib_{py}pool"] = np.nan
                    continue
                rm, ok, _ = model(E, X, Cfg)
                r[f"cob_{ey}lib_{py}pool"] = float((ok & (rm <= a.rmse_max)).any(0).mean())
        # radiometric ratio on homogeneous pairs only: robust to the 1 m misregistration
        h = g.homog.to_numpy()
        r["n_homog"] = int(h.sum())
        ratio = (np.nanmedian(pools[a.year][h] / pools[a.base_year][h], axis=0) if h.sum() >= 5
                 else np.full(mask.sum(), np.nan))
        w = wl[mask]
        for lo, hi, nm in ((450, 700, "vis"), (750, 1300, "nir"), (1500, 1750, "swir1"),
                           (2000, 2400, "swir2")):
            r[f"ratio_{nm}"] = float(np.nanmedian(ratio[(w >= lo) & (w <= hi)]))
        r["angle_pair_med"] = float(g.angle_pair.median())
        rows.append(r)
    T = pd.DataFrame(rows)
    # pooling is safe when the other year's bundle covers a pool about as well as its own
    T["cob_loss_base_pool"] = T[f"cob_{a.base_year}lib_{a.base_year}pool"] - T[f"cob_{a.year}lib_{a.base_year}pool"]
    T["cob_loss_t_pool"] = T[f"cob_{a.year}lib_{a.year}pool"] - T[f"cob_{a.base_year}lib_{a.year}pool"]
    T["poolable"] = (T[["cob_loss_base_pool", "cob_loss_t_pool"]].max(axis=1) <= a.pool_tol)
    T.round(4).to_csv(P["pooling"], index=False)
    pd.set_option("display.width", 220)
    logger.info("pooling test (%s):\n%s", P["pooling"], T.round(3).to_string(index=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cmd", choices=["points", "extract", "sync", "gain", "link", "dryland-points", "dryland-extract",
                                       "dryland", "pool"])
    p.add_argument("--year", type=int, default=2018)
    p.add_argument("--base-year", type=int, default=2025)
    p.add_argument("--domain", default="CRBU")
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--per-subclass", type=int, default=400)
    p.add_argument("--max-blocks", type=int, default=0,
                   help="0 = link every base-year candidate; N > 0 = greedy subsample of N blocks")
    p.add_argument("--shift", default="0,0",
                   help="DY,DX whole-pixel offset (rows south, columns east) for the target-year read")
    p.add_argument("--no-gain", action="store_true",
                   help="link without the radiometric gain (raw target-year spectra)")
    p.add_argument("--homog-max", type=float, default=2.0,
                   help="sa3_mean (deg) at or below which a neighbourhood is homogeneous")
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--mad-k", type=float, default=2.0)
    p.add_argument("--max-angle", type=float, default=8.0)
    p.add_argument("--max-log-ratio", type=float, default=0.4,
                   help="Max |log(sum target / sum base)| (brightness change).")
    p.add_argument("--rmse-max", type=float, default=0.015)
    p.add_argument("--f-min", type=float, default=0.2)
    p.add_argument("--f-max", type=float, default=1.05)
    p.add_argument("--pool-tol", type=float, default=0.05,
                   help="Max coverage lost by using the other year's bundle.")
    p.add_argument("--shrub-records", type=Path, default=Path("data/derived/shrub_records.csv"))
    p.add_argument("--site-spectra",
                   default="data/raw/ESS-DIVE-Spectra/site_extraction_spectra_{year} (1).csv")
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level,
                        format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
    return {"points": points, "extract": extract, "sync": sync, "link": link, "dryland": dryland,
            "pool": pool, "gain": gain, "dryland-points": dryland_points,
            "dryland-extract": dryland_extract}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
