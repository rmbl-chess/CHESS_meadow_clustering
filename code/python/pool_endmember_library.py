#!/usr/bin/env python
"""
pool_endmember_library.py — unmixing stage 4e: cross-year library variants for
a domain with two AOP years (default CRBU 2025 + 2018; docs/unmixing_plan.md,
"Stage 4e"). Inputs are the stage-4c/4d per-year libraries and pools; the
target-year spectra are already divided by the 4d radiometric gain, so both
years sit on the base-year scale.

Three modes, each written as one full library per year so unmixing experiments
can swap them:

  none    each year keeps its own bundles (the 4c/4d libraries, unchanged)
  class   the --pooled subclasses share one bundle across years; the rest stay
          per-year (default: the subclasses that passed the 4d pooling test,
          plus soil_alpine; conifer and snow stay per-year)
  total   every subclass shares one bundle

A shared bundle is re-pruned from the union of both years' picks for that
subclass, with the 4c rules on both years' pools combined: a candidate is
eligible if it models <= --out-max of the other classes' spectra (both years),
and greedy selection maximizes coverage (RMSE <= --rmse-max) of the combined
pool, each year's pool subsampled to the same size (--no-balance to skip). Stratum-only rows (dryland_shrub) stay per-year in every mode.

Outputs (in --dir):
  endmember_library_<D>_<mode>_<Y>.csv     b001... spectra; source_year, pooled
  endmember_pooling_variants_<D>.csv        per mode x subclass x year: k and the
                                            coverage of that year's pool

  python code/python/pool_endmember_library.py
  python code/python/pool_endmember_library.py --pooled soil_bare soil_open   # other class set
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_endmember_library import load_pool, model, select  # noqa: E402
from prune_endmember_candidates import LIB_RANGE, band_mask, fill_bands  # noqa: E402

logger = logging.getLogger("pool_endmember_library")
POOLED = ("soil_bare", "soil_open", "soil_alpine", "lichen_rock", "litter", "water",
          "deciduous_tree", "shrub")
MODES = ("none", "class", "total")


def year_args(a, year: int) -> argparse.Namespace:
    return argparse.Namespace(**{**vars(a), "year": year})


def load(a):
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.years[0]}_wavelengths.csv")["wavelength_nm"].to_numpy()
    bc = [f"b{i + 1:03d}" for i in range(len(wl))]
    libs, pools = {}, {}
    for y in a.years:
        L = pd.read_csv(a.dir / f"endmember_library_{y}.csv", low_memory=False)
        libs[y] = L[L.domain.isin([a.domain, "all"])].copy()
        libs[y]["source_year"] = y
        m, R, _ = load_pool(year_args(a, y), a.domain, wl)
        pools[y] = (m.assign(source_year=y), R)
    mask = band_mask(wl, LIB_RANGE)
    for y in a.years:
        mask &= ~fill_bands(pools[y][1])
        mask &= np.isfinite(libs[y][bc].to_numpy(float)).all(0)
    return wl, bc, libs, pools, mask


def shared_bundle(sub: str, libs, pools, bc, mask, a) -> pd.DataFrame:
    """Re-prune the union of both years' picks for one subclass on the combined pools."""
    C = pd.concat([libs[y][(libs[y].subclass == sub) & ~libs[y].stratum_only.astype(bool)]
                   for y in a.years], ignore_index=True)
    if C.empty:
        return C
    E = C[bc].to_numpy(np.float32)[:, mask]
    m = pd.concat([pools[y][0] for y in a.years], ignore_index=True)
    R = np.concatenate([pools[y][1] for y in a.years])[:, mask]
    own = (m.subclass == sub).to_numpy()
    if not a.no_balance:                        # equal pool size per year, so neither year dominates
        n = min(int((own & (m.source_year == y)).sum()) for y in a.years)
        rng = np.random.default_rng(a.seed)
        keep = np.zeros(len(m), bool)
        for y in a.years:
            i = np.flatnonzero(own & (m.source_year == y).to_numpy())
            keep[rng.choice(i, n, replace=False) if len(i) > n else i] = True
        own = keep
    cls = C["class"].iat[0]
    other = (m["class"] != cls).to_numpy()
    rm, ok, _ = model(E, R[own], a)
    cov = ok & (rm <= a.rmse_max)
    ear = rm.mean(1)
    ro, oko, _ = model(E, R[other], a)
    out = (oko & (ro <= a.rmse_max)).mean(1)
    picks = select(cov, ear, out <= a.out_max, a)
    keep = C.iloc[[i for i, _ in picks]].copy()
    keep["rank"] = np.arange(1, len(keep) + 1)
    keep["coverage_cum"] = [c for _, c in picks]
    keep["out_cob"] = out[[i for i, _ in picks]]
    keep["pooled"] = True
    logger.info("  shared %-15s %2d picks (%s) -> k=%2d coverage %.2f of %d (%s)", sub, len(C),
                C.source_year.value_counts().to_dict(), len(keep),
                picks[-1][1] if picks else 0.0, int(own.sum()),
                keep.source_year.value_counts().to_dict())
    return keep


def coverage(E: np.ndarray, X: np.ndarray, a) -> float:
    if len(E) == 0 or len(X) == 0:
        return np.nan
    rm, ok, _ = model(E, X, a)
    return float((ok & (rm <= a.rmse_max)).any(0).mean())


def run(a) -> int:
    wl, bc, libs, pools, mask = load(a)
    subs = sorted(set().union(*[set(pools[y][0].subclass) for y in a.years]))
    unknown = set(a.pooled) - set(subs)
    if unknown:
        raise ValueError(f"--pooled names unknown subclasses: {sorted(unknown)}")
    logger.info("%s %s: %d bands; class mode pools %s", a.domain, a.years, mask.sum(), a.pooled)
    shared = {s: shared_bundle(s, libs, pools, bc, mask, a) for s in subs}
    rows = []
    for mode in MODES:
        pooled = {"none": set(), "class": set(a.pooled), "total": set(subs)}[mode]
        for y in a.years:
            own = libs[y].copy()
            own["pooled"] = False
            L = pd.concat([own[~own.subclass.isin(pooled) | own.stratum_only.astype(bool)]]
                          + [shared[s] for s in sorted(pooled)], ignore_index=True)
            lead = ["domain", "class", "subclass", "point_id", "source_year", "pooled", "rank",
                    "stratum_only", "coverage_cum"]
            L = L[[c for c in lead if c in L] + [c for c in L.columns if c not in lead and c not in bc] + bc]
            out = a.dir / f"endmember_library_{a.domain}_{mode}_{y}.csv"
            L.to_csv(out, index=False)
            m, R = pools[y]
            for s in subs:
                E = L[(L.subclass == s) & ~L.stratum_only.astype(bool)][bc].to_numpy(np.float32)[:, mask]
                X = R[(m.subclass == s).to_numpy()][:, mask]
                rows.append(dict(mode=mode, year=y, subclass=s, pooled=s in pooled, k=len(E),
                                 n_pool=len(X), coverage=coverage(E, X, a)))
            logger.info("%-5s %d: %d endmembers (%d shared) -> %s", mode, y, len(L),
                        int(L.pooled.sum()), out.name)
    T = pd.DataFrame(rows)
    T.round(4).to_csv(a.dir / f"endmember_pooling_variants_{a.domain}.csv", index=False)
    W = T.pivot_table(index="subclass", columns=["mode", "year"], values="coverage")
    K = T.pivot_table(index="subclass", columns=["mode", "year"], values="k")
    pd.set_option("display.width", 220)
    logger.info("coverage of each year's pool:\n%s\nk:\n%s", W.round(2).to_string(),
                K.astype(int).to_string())
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--domain", default="CRBU")
    p.add_argument("--years", type=int, nargs=2, default=[2025, 2018])
    p.add_argument("--pooled", nargs="+", default=list(POOLED),
                   help="subclasses sharing one bundle in 'class' mode")
    p.add_argument("--no-balance", action="store_true",
                   help="prune shared bundles on the raw combined pool (larger year dominates)")
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    # the 4c rules (build_endmember_library.py defaults)
    p.add_argument("--n-max", type=int, default=2000)
    p.add_argument("--rmse-max", type=float, default=0.015)
    p.add_argument("--f-min", type=float, default=0.2)
    p.add_argument("--f-max", type=float, default=1.05)
    p.add_argument("--out-max", type=float, default=0.02)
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
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
