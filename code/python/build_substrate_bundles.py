#!/usr/bin/env python
"""
build_substrate_bundles.py — unmixing stage 4f: soil-class sub-bundles for the
substrates the image pool misses (dark soil, mid soil, gravel/talus, rock
outcrop), from the drone Task B labelled pixels (docs/unmixing_plan.md,
"Stage 4f").

The stage-3 soil pool comes from the stage-1 rules, which select bright, bare
soil; the drone test shows those unmix correctly, while dark, rough and mixed
substrate leaks to NPV. The labelled substrate pixels supply the missing
spectra. Each label is pruned with the stage-4c rules on its own labelled
pixels (all domains together; there are few), with eligibility judged against
the other classes' pools of every domain: a candidate may model at most
--out-max of the NPV or GV spectra. That limit decides whether dark substrate
can enter the library at all, so `cv` sweeps it.

The labelled dark and rough pixels carry chlorophyll and liquid-water
absorption (moss, crust, sub-pixel plants the drone green screen misses at
1 m): on a 0 (in-situ soil) to 1 (median herb) scale, dark soil 0.33, rock
outcrop 0.23, gravel 0.16, vs an image soil pool p95 of 0.14. As soil
endmembers they would let soil absorb GV. --degreen removes from each pixel
the smallest fraction f of the domain's median herb spectrum g that brings
both depths to --degreen-target (about the image soil pool median):
s = (x - f g) / (1 - f), f <= 0.6; pixels that cannot reach it are dropped.

  build  sub-bundles from all labelled pixels (de-greened unless --no-degreen)
         -> endmember_library_<Y>_substrate_out<out-max>.csv
         (the base library plus rows with domain "all", class soil, subclass
         sub_<label>; consumers use domain == D or "all", minus stratum_only rows)
  cv     leave-one-site-out: sub-bundles built without a site, then that site's
         labelled pixels and drone cells unmixed (bundle NNLS, GV/NPV/soil) with
         the base and the augmented library, for each --out-max in --sweep.
         Writes substrate_cv_<Y>.csv (per pixel / cell) and logs the summary.

  python code/python/build_substrate_bundles.py build --out-max 0.10   # separable
  python code/python/build_substrate_bundles.py build --out-max 0.20   # overlaps NPV
  python code/python/build_substrate_bundles.py cv
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_cluster_review import green_depths  # noqa: E402
from build_endmember_library import load_pool, model, select  # noqa: E402
from prune_endmember_candidates import LIB_RANGE, band_mask, fill_bands  # noqa: E402

logger = logging.getLogger("build_substrate_bundles")
DOMAINS = ("ALMO", "CRBU", "UPTA")
MINERAL = ("soil_dark", "soil_mid", "soil_light", "gravel_talus", "rock_outcrop")
CLASSES = ("gv", "npv", "soil")


def load(a):
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    nb = len(wl)
    cols = [f"rfl1_band_{i + 1}" for i in range(nb)]
    bc = [f"b{i + 1:03d}" for i in range(nb)]
    p = pd.read_parquet(a.drone_dir / f"drone_aop_spectra_{a.year}.parquet")
    px = p[p.kind == "pixel"].merge(pd.read_csv(a.drone_dir / "pixels.csv")[["pixel_id", "site"]],
                                    left_on="key", right_on="pixel_id")
    cells = p[p.kind == "cell"].groupby(["key", "domain"])[cols].mean().reset_index()
    cl = pd.read_csv(a.drone_dir / f"drone_cells_{a.year}.csv")
    cl = cl[cl.n_points.notna()].copy()
    cl["dr_gv"] = cl.drone_gv_sunlit + cl.drone_dryland_shrub_sunlit
    cl["dr_npv"] = cl.drone_npv_sunlit
    cl["dr_soil"] = cl.drone_soil_sunlit + cl.drone_rock_sunlit
    cells = cells.merge(cl, left_on="key", right_on="cell_id", suffixes=("", "_c"))
    lib = pd.read_csv(a.dir / f"endmember_library_{a.year}.csv", low_memory=False)
    lib = lib[lib["class"].isin(CLASSES) & ~lib.stratum_only.astype(bool)]
    pools = {d: load_pool(argparse.Namespace(**{**vars(a), "domain": d}), d, wl)[:2] for d in DOMAINS}
    X = px[cols].to_numpy(float)
    mask = (band_mask(wl, LIB_RANGE) & ~fill_bands(X) & np.isfinite(X).all(0)
            & np.isfinite(lib[bc].to_numpy(float)).all(0))
    for d in DOMAINS:
        mask &= ~fill_bands(pools[d][1])
    return wl, cols, bc, px, cells, lib, pools, mask


def green_scale(a, wl, pools, cols):
    """(lo, hi) for the green proxies: in-situ soil median -> median herb candidate; and g per domain."""
    t = pd.read_csv(a.insitu)
    t = t[t["class"] == "soil"]
    tc, th = green_depths(t.filter(regex=r"^b\d{3}$").to_numpy(float), wl)
    herb = {d: np.nanmedian(X[(m.subclass == "herb").to_numpy()], axis=0) for d, (m, X) in pools.items()}
    H = np.concatenate([X[(m.subclass == "herb").to_numpy()] for m, X in pools.values()])
    hc, hh = green_depths(H, wl)
    return np.array([np.median(tc), np.median(th)]), np.array([np.median(hc), np.median(hh)]), herb


def green_proxy(X, wl, lo, hi):
    c, h = green_depths(X, wl)
    return np.maximum((c - lo[0]) / (hi[0] - lo[0]), (h - lo[1]) / (hi[1] - lo[1]))


def degreen(px: pd.DataFrame, cols, wl, gs, a, mask) -> pd.DataFrame:
    lo, hi, herb = gs
    X = px[cols].to_numpy(float)
    out, fs = [], []
    for x, dom in zip(X, px.domain):
        g = herb[dom]
        F = np.arange(0, 0.61, 0.01)
        Y = (x[None] - F[:, None] * g[None]) / (1 - F[:, None])
        okf = (green_proxy(Y, wl, lo, hi) <= a.degreen_target) & (Y[:, mask] > -0.005).all(1)
        if okf.any():
            j = int(np.argmax(okf))
            out.append(Y[j])
            fs.append(F[j])
        else:
            out.append(np.full_like(x, np.nan))
            fs.append(np.nan)
    d = px.copy()
    d[cols] = np.array(out)
    d = d.assign(degreen_f=fs)
    return d[d.degreen_f.notna()]


def other_pools(pools, mask):
    """NPV and GV spectra of every domain's pool (the out-CoB reference)."""
    R, k = [], []
    for m, X in pools.values():
        sel = m["class"].isin(["npv", "gv"]).to_numpy()
        R.append(X[sel][:, mask])
        k.append(m["class"].to_numpy()[sel])
    return np.concatenate(R), np.concatenate(k)


def bundles(px: pd.DataFrame, cols, bc, mask, ref, a, out_max: float) -> pd.DataFrame:
    """One pruned sub-bundle per label from the labelled pixels given."""
    Ro, ko = ref
    rows = []
    for lab in a.labels:
        g = px[px.label == lab]
        if g.empty:
            continue
        S = g[cols].to_numpy(np.float32)[:, mask]
        rm, ok, _ = model(S, S, a)
        np.fill_diagonal(ok, False)
        cov = ok & (rm <= a.rmse_max)
        if len(g) == 1:                          # a lone pixel covers its own (empty) pool
            cov = np.ones((1, 1), bool)
        ear = np.where(np.eye(len(g), dtype=bool), 0, rm).sum(1) / max(len(g) - 1, 1)
        ro, oko, _ = model(S, Ro, a)
        hit = oko & (ro <= a.rmse_max)
        out = {k: hit[:, ko == k].mean(1) for k in ("npv", "gv")}
        elig = np.maximum(out["npv"], out["gv"]) <= out_max
        for r, (i, cum) in enumerate(select(cov, ear, elig, a), 1):
            rows.append({"domain": "all", "class": "soil", "subclass": f"sub_{lab}",
                         "point_id": g.key.iat[i], "site": g.site.iat[i], "rank": r,
                         "stratum_only": False, "coverage_cum": cum, "n_pool": len(g),
                         "out_cob_npv": out["npv"][i], "out_cob_gv": out["gv"][i]}
                        | dict(zip(bc, g[cols].iloc[i].to_numpy(float))))
    return pd.DataFrame(rows)


def unmix(E: pd.DataFrame, X: np.ndarray, bc, ok) -> pd.DataFrame:
    A = E[bc].to_numpy(float).T[ok]
    cl = E["class"].to_numpy()
    out = []
    for x in X:
        w, r = nnls(A, x[ok])
        t = w.sum()
        out.append({k: w[cl == k].sum() / t for k in CLASSES} | {"shade": 1 - t})
    return pd.DataFrame(out)


def lib_for(lib, sub, dom):
    L = lib[lib.domain == dom]
    return L if sub is None or sub.empty else pd.concat([L, sub], ignore_index=True)


def build(a) -> int:
    wl, cols, bc, px, cells, lib, pools, mask = load(a)
    src = px[px.label.isin(a.labels)]
    if a.degreen:
        n0 = len(src)
        src = degreen(src, cols, wl, green_scale(a, wl, pools, cols), a, mask)
        logger.info("degreen: kept %d of %d substrate pixels", len(src), n0)
    sub = bundles(src, cols, bc, mask, other_pools(pools, mask), a, a.out_max)
    logger.info("sub-bundles (out-max %.2f): %s", a.out_max,
                sub.groupby("subclass").agg(k=("rank", "size"), pool=("n_pool", "first"),
                                            coverage=("coverage_cum", "max")).to_dict("index"))
    full = pd.read_csv(a.dir / f"endmember_library_{a.year}.csv", low_memory=False)
    out = a.dir / f"endmember_library_{a.year}_substrate_out{a.out_max:.2f}.csv"
    pd.concat([full, sub], ignore_index=True).to_csv(out, index=False)
    logger.info("Wrote %s (%d base + %d substrate rows)", out, len(full), len(sub))
    return 0


def cv(a) -> int:
    wl, cols, bc, px, cells, lib, pools, mask = load(a)
    ref = other_pools(pools, mask)
    gs = green_scale(a, wl, pools, cols)
    sub_px = px[px.label.isin(a.labels)]
    dg = degreen(sub_px, cols, wl, gs, a, mask)
    logger.info("degreen: kept %d of %d substrate pixels; median f by label %s", len(dg), len(sub_px),
                dg.groupby("label").degreen_f.median().round(2).to_dict())
    ok = mask.copy()
    px = px[px.label != "reject"]
    rows = []
    for site in sorted(px.site.unique()):
        train = sub_px[sub_px.site != site]
        train_dg = dg[dg.site != site]
        tp = px[px.site == site]
        tc = cells[cells.site == site]
        variants = ({"base": None}
                    | {f"raw_out{om:.2f}": bundles(train, cols, bc, mask, ref, a, om) for om in a.sweep}
                    | {f"dg_out{om:.2f}": bundles(train_dg, cols, bc, mask, ref, a, om) for om in a.sweep})
        for name, sub in variants.items():
            for kind, T in (("pixel", tp), ("cell", tc)):
                if T.empty:
                    continue
                for dom, g in T.groupby("domain"):
                    r = unmix(lib_for(lib, sub, dom), g[cols].to_numpy(float), bc, ok)
                    r["variant"], r["kind"], r["site"], r["domain"] = name, kind, site, dom
                    r["key"] = g.key.to_numpy()
                    if kind == "pixel":
                        r["label"] = g.label.to_numpy()
                    else:
                        for k in CLASSES:
                            r[f"dr_{k}"] = g[f"dr_{k}"].to_numpy()
                        r["is_plot"] = g.site_number.notna().to_numpy()
                    rows.append(r)
    R = pd.concat(rows, ignore_index=True)
    R.to_csv(a.dir / f"substrate_cv_{a.year}.csv", index=False)
    pd.set_option("display.width", 220)
    P = R[R.kind == "pixel"]
    P = P.assign(soil_share=P.soil / (P.soil + P.npv))
    logger.info("held-out labelled pixels, mean fractions by label:\n%s",
                P.pivot_table(index="label", columns="variant", values=["soil", "npv"]).round(2).to_string())
    M = P[P.label.isin(MINERAL)]
    logger.info("held-out mineral pixels: median soil share of non-green / share < 0.5:\n%s",
                M.groupby("variant").soil_share.agg(["median", lambda s: (s < 0.5).mean()]).round(2).to_string())
    Cc = R[(R.kind == "cell") & R.is_plot.fillna(False).astype(bool)]
    s = Cc.groupby("variant").apply(lambda g: pd.Series(
        {f"{k}_{m}": v for k in CLASSES for m, v in
         (("bias", (g[k] - g[f"dr_{k}"]).mean()), ("r", np.corrcoef(g[k], g[f"dr_{k}"])[0, 1]))}
        | {"n": len(g)}))
    logger.info("held-out plot cells vs drone (bias, r):\n%s", s.round(3).to_string())
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cmd", choices=["build", "cv"])
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--drone-dir", type=Path, default=Path("data/derived/drone_review"))
    p.add_argument("--labels", nargs="+", default=["soil_dark", "soil_mid", "gravel_talus", "rock_outcrop"],
                   help="Task B labels to build sub-bundles for (soil_light is already in the pool)")
    p.add_argument("--out-max", type=float, default=0.02, help="build: max NPV/GV out-CoB (4c rule)")
    p.add_argument("--no-degreen", dest="degreen", action="store_false",
                   help="build: keep the green component (raw pixels; costs GV)")
    p.add_argument("--degreen-target", type=float, default=0.06,
                   help="green proxy to reach (0 = in-situ soil, 1 = median herb; image soil pool median 0.06)")
    p.add_argument("--insitu", type=Path, default=Path("data/derived/endmembers/insitu_targets_2025_neon.csv"))
    p.add_argument("--sweep", type=float, nargs="+", default=[0.02, 0.05, 0.10, 1.0],
                   help="cv: out-max values to compare (1.0 = no separability rule)")
    # the 4c rules (build_endmember_library.py defaults)
    p.add_argument("--n-max", type=int, default=2000)
    p.add_argument("--rmse-max", type=float, default=0.015)
    p.add_argument("--f-min", type=float, default=0.2)
    p.add_argument("--f-max", type=float, default=1.05)
    p.add_argument("--k-max", type=int, default=15)
    p.add_argument("--coverage", type=float, default=0.95)
    p.add_argument("--min-gain", type=float, default=0.01)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level,
                        format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
    return {"build": build, "cv": cv}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
