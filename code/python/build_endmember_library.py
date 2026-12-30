#!/usr/bin/env python
"""
build_endmember_library.py — unmixing stage 4c: prune the reviewed candidates
(endmember_review_<Y>.parquet, review_keep) to per-domain endmember bundles
with the VIPER metrics (docs/unmixing_plan.md).

Pools are domain x subclass, after the review relabels (deciduous_tree /
herb_alpine -> shrub, soil_* -> rock). Each pool is sampled to --n-max
candidates, stratified by stage-4a cluster. Per candidate e and target x the
model is the 2-endmember VIPER model, x ~ f * e + shade:
  f = x.e / e.e, clipped to [--f-min, --f-max]; rmse = |x - f e| / sqrt(bands)
  in_cob     targets of the pool modelled (rmse <= --rmse-max, f unclipped)
  out_cob    share of other-CLASS targets in the domain modelled (confusion:
             e.g. a litter spectrum that also models soil)
  ear        mean rmse to the pool (EAR), masa = mean spectral angle (MASA)
Selection per pool, greedy coverage: among candidates with out_cob <=
--out-max, take the one covering the most not-yet-covered pool targets (ties:
lowest EAR); stop at --k-max, at --coverage of the pool, or when a pick adds
< --min-gain of the pool.

Plus the dryland_shrub sub-bundle (not image-pool based): the median of 2025
crown-footprint means of the dryland genera (ESS-DIVE site extraction),
flagged stratum_only — a forced extra GV endmember inside the dryland-shrub
stratum only (see "Dryland-shrub endmember" in the plan). The hybrid in-situ
litter arm (insitu_litter_hybrid_<Y>.csv) is not pruned; stage 5 adds it.

Strata (2026-12-30, from the drone Task C test; see the plan): `stratum` says
where a row applies; stratum_only = stratum != "" keeps it out of the general
bundle that consumers build.
  canopy         wood, wood_crown: snags (CHM >= 2 m). On ground pixels they
                 modelled rock and mixed substrate as NPV.
  dryland_shrub  the crown-median row above.
Canopy green purity (2026-12-30): canopy-stratum candidates (wood, wood_crown)
are dropped when live foliage shows. Chlorophyll (~680 nm) and leaf-water
(~1200 nm) band depths are scaled 0 = median in-situ wood target, 1 = median
conifer candidate of the same pool; the larger of the two must be <=
--canopy-green-max (0.20; <= 0 disables). Kept crown pixels had a median of 0.20
under the NDVI <= 0.4 stage-1 rule alone.
lichen_rock is class soil (in situ it is lichen-crusted rock: drone pixels 76%
rock, 18% lichen, 0 litter); --lichen-npv restores class npv.
Ground wood (opt-in, --ground-wood): wood_ground, selected (same greedy coverage) from drone-verified
pixels (Task B "wood" labels + Task C pixels with sunlit NPV >= 0.8 and wood >=
0.5), pooled over domains because they are few, then written into every
domain's bundle (src_domain = where the pixel is). Eligibility: models <=
--out-max of the Task C pure mineral pixels. 2025 only (drone spectra). Off by
default: on Task C (leave-one-site-out) it raised the NPV bias +0.12 -> +0.22;
the drone wood pixels act as mixture spectra, as the snags did.

Outputs (data/derived/endmembers/):
  endmember_library_<Y>.csv          selected endmembers: domain, class,
                                     subclass, point_id, rank, metrics,
                                     cumulative pool coverage, b001...
  endmember_library_metrics_<Y>.parquet  metrics for every sampled candidate
  endmember_library_<Y>_pools.csv    per pool: n, k, coverage, and the share of
                                     each other class the bundle models

  python code/python/build_endmember_library.py
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_cluster_review import green_depths  # noqa: E402
from prune_endmember_candidates import LIB_RANGE, band_mask, fill_bands  # noqa: E402

logger = logging.getLogger("build_endmember_library")

RELABEL = {"shrub": ("gv", "shrub"), "rock": ("soil", "rock")}
CLASS_OVERRIDE = {"lichen_rock": "soil"}
STRATUM = {"wood": "canopy", "wood_crown": "canopy"}
INSITU = Path("data/derived/endmembers/insitu_targets_2025_neon.csv")
DRYLAND_GENERA = ("Artemisia", "Chrysothamnus", "Ericameria", "Purshia")
DRYLAND_HERBACEOUS = ("frigida", "dracunculus", "campestris")


def bundle_review(m: pd.DataFrame, a, dom: str) -> pd.DataFrame:
    """Apply the manual bundle-member decisions (build_bundle_review.py apply):
    drop removes the candidate; a relabel to a known subclass moves it."""
    f = Path(f"data/small_reference/bundle_review_{a.year}.csv")
    if getattr(a, "no_bundle_review", False) or not f.exists():
        return m
    d = pd.read_csv(f)
    d = d[d.domain == dom]
    drop = set(d.point_id[d.decision == "drop"])
    m = m[~m.point_id.isin(drop)].copy()
    sub_cls = m.groupby("subclass")["class"].first().to_dict()
    mv = d[(d.decision != "drop") & d.relabel.isin(sub_cls)].set_index("point_id").relabel
    hit = m.point_id.isin(mv.index)
    m.loc[hit, "subclass"] = m.point_id[hit].map(mv)
    m.loc[hit, "class"] = m.subclass[hit].map(sub_cls)
    if drop or hit.any():
        logger.info("%s: bundle review dropped %d, relabelled %d candidates", dom, len(drop), int(hit.sum()))
    return m


def load_pool(a, dom: str, wl: np.ndarray) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    m = pd.read_parquet(a.dir / f"endmember_review_{a.year}.parquet",
                        columns=["point_id", "domain", "class", "subclass", "cluster",
                                 "review_keep", "review_relabel", "dem"])
    m = m[m.review_keep & (m.domain == dom)].copy()
    rl = m.review_relabel.map(RELABEL)
    has = rl.notna()
    m.loc[has, "class"] = rl[has].str[0]
    m.loc[has, "subclass"] = rl[has].str[1]
    if not getattr(a, "lichen_npv", False):
        for sub, c in CLASS_OVERRIDE.items():
            m.loc[m.subclass == sub, "class"] = c
    m = bundle_review(m, a, dom)
    rng = np.random.default_rng(a.seed)
    parts = []
    for _, g in m.groupby("subclass"):
        if len(g) <= a.n_max:
            parts.append(g)
            continue
        # proportional per cluster, at least min(cluster size, 10)
        w = g.cluster.value_counts()
        n = np.maximum(np.minimum(w, 10), np.round(w / w.sum() * a.n_max)).astype(int)
        parts += [c.sample(min(len(c), n[k]), random_state=int(rng.integers(1 << 31)))
                  for k, c in g.groupby("cluster")]
    m = pd.concat(parts).reset_index(drop=True)
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    s = pd.read_parquet(a.dir / f"endmember_spectra_{dom}_{a.year}.parquet", columns=["point_id"] + cols)
    s = s[s.point_id.isin(m.point_id)]
    m = m.merge(s, on="point_id")
    R = m[cols].to_numpy(np.float32)
    m = m.drop(columns=cols)
    m, R = canopy_purity(m, R, a, wl, dom)
    return m, R, cols


def canopy_purity(m: pd.DataFrame, R: np.ndarray, a, wl: np.ndarray, dom: str):
    lim = getattr(a, "canopy_green_max", 0.20)
    can = m.subclass.isin(list(STRATUM)).to_numpy()
    con = m.subclass.eq("conifer").to_numpy()
    if lim is None or lim <= 0 or not can.any() or not con.any():
        return m, R
    t = pd.read_csv(getattr(a, "insitu", INSITU))
    lo = np.median(np.column_stack(green_depths(
        t[t.subclass == "wood"].filter(regex=r"^b\d{3}$").to_numpy(float), wl)), axis=0)
    c, h = green_depths(R.astype(float), wl)
    hi = np.array([np.nanmedian(c[con]), np.nanmedian(h[con])])
    g = np.maximum((c - lo[0]) / (hi[0] - lo[0]), (h - lo[1]) / (hi[1] - lo[1]))
    drop = can & ~(g <= lim)
    if drop.any():
        logger.info("%s: canopy green purity (<= %.2f) dropped %s", dom, lim,
                    m[drop].groupby("subclass").size().to_dict())
    keep = ~drop
    return m[keep].reset_index(drop=True), R[keep]


def model(E: np.ndarray, X: np.ndarray, a) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """rmse, in-bounds flag and angle (deg) of x ~ f e for every (e, x)."""
    ee = (E * E).sum(1)[:, None]
    xx = (X * X).sum(1)[None, :]
    ex = E @ X.T
    f = ex / ee
    fc = np.clip(f, a.f_min, a.f_max)
    nb = E.shape[1]
    rmse = np.sqrt(np.maximum(xx - 2 * fc * ex + fc * fc * ee, 0) / nb)
    ang = np.degrees(np.arccos(np.clip(ex / np.sqrt(ee * xx), -1, 1)))
    return rmse, (f >= a.f_min) & (f <= a.f_max), ang


def select(cov: np.ndarray, ear: np.ndarray, eligible: np.ndarray, a) -> list[tuple[int, float]]:
    n = cov.shape[1]
    covered = np.zeros(n, bool)
    picks: list[tuple[int, float]] = []
    cand = np.flatnonzero(eligible)
    while len(picks) < a.k_max and len(cand):
        gain = (cov[cand] & ~covered).sum(1)
        best = gain.max()
        if best < max(1, a.min_gain * n):
            break
        tie = cand[gain == best]
        i = int(tie[np.argmin(ear[tie])])
        covered |= cov[i]
        picks.append((i, covered.mean()))
        cand = cand[cand != i]
        if covered.mean() >= a.coverage:
            break
    return picks


def dryland_bundle(a, wl: np.ndarray, cols: list[str]) -> pd.DataFrame:
    sr = pd.read_csv(a.shrub_records)
    dry = sr[(sr.Year == a.year) & sr.genus.isin(DRYLAND_GENERA)
             & ~sr.species.isin(DRYLAND_HERBACEOUS)]
    rc = [f"rfl_band_{i + 1}" for i in range(len(wl))]
    x = pd.read_csv(a.site_spectra, usecols=["site_number", "site_type", "domain"] + rc)
    x = x[(x.site_type == "Shrub") & x.site_number.isin(dry.site_number)]
    crowns = x.groupby(["site_number", "domain"])[rc].mean()
    med = np.median(crowns.to_numpy(float), axis=0)
    g = dry.drop_duplicates("site_number").set_index("site_number").genus
    logger.info("dryland_shrub: median of %d crown footprints (%s)", len(crowns),
                g.reindex(crowns.index.get_level_values(0)).value_counts().to_dict())
    row = dict(domain="all", **{"class": "gv"}, subclass="dryland_shrub",
               point_id=f"crowns_{a.year}_median", rank=1, stratum="dryland_shrub", stratum_only=True,
               n_crowns=len(crowns))
    return pd.DataFrame([row | dict(zip(cols, med))])


def ground_wood_bundle(a, wl: np.ndarray, cols: list[str], domains: list[str]) -> pd.DataFrame:
    """Drone-verified ground wood, selected once from the pooled pixels, copied to each domain."""
    d = a.drone_dir
    fs = [d / f"drone_aop_spectra_{a.year}.parquet", d / f"drone_pixels_{a.year}.csv",
          d / f"drone_substrate_{a.year}.csv", d / f"drone_substrate_spectra_{a.year}.parquet"]
    if not a.ground_wood or not all(f.exists() for f in fs):
        logger.info("wood_ground: skipped (%s)", "no --ground-wood" if not a.ground_wood
                    else f"no drone spectra for {a.year}")
        return pd.DataFrame()
    sp = pd.read_parquet(fs[0])
    px = pd.read_csv(fs[1])
    b = sp[sp.kind == "pixel"].merge(px[px.label == "wood"][["pixel_id", "site"]],
                                     left_on="key", right_on="pixel_id")
    c = pd.read_csv(fs[2])
    c = c[c.n_points == 16]
    sl = 1 - c.drone_shadow - c.drone_other
    npv, wood = (c.drone_litter + c.drone_wood) / sl, c.drone_wood / sl
    mineral = c[(c.drone_soil + c.drone_rock + c.drone_lichen) / sl >= 0.8]
    c = c[(npv >= 0.8) & (wood >= 0.5)]
    cs = pd.read_parquet(fs[3])
    pool = pd.concat([b[["key", "domain", "site"] + cols],
                      cs.merge(c[["sub_id", "site"]], left_on="key", right_on="sub_id")[
                          ["key", "domain", "site"] + cols]], ignore_index=True)
    R_all = pool[cols].to_numpy(np.float32)
    Xo = cs.set_index("key").loc[mineral.sub_id, cols].to_numpy(np.float32)
    mask = band_mask(wl, LIB_RANGE) & ~fill_bands(R_all) & np.isfinite(R_all).all(0) & np.isfinite(Xo).all(0)
    R = R_all[:, mask]
    rm, ok, _ = model(R, R, a)
    np.fill_diagonal(ok, False)
    cov = ok & (rm <= a.rmse_max)
    n = len(R) - 1
    ear = np.where(np.eye(len(R), dtype=bool), 0, rm).sum(1) / max(n, 1)
    ro, oko, _ = model(R, Xo[:, mask], a)
    out = (oko & (ro <= a.rmse_max)).mean(1)
    picks = select(cov, ear, out <= a.out_max, a)
    logger.info("wood_ground: pool %d drone pixels (%s; %d sites), %d eligible -> k=%d coverage %.2f",
                len(pool), pool.domain.value_counts().to_dict(), pool.site.nunique(),
                int((out <= a.out_max).sum()), len(picks), picks[-1][1] if picks else 0.0)
    rows = []
    for r, (i, cum) in enumerate(picks, 1):
        base = dict(**{"class": "npv"}, subclass="wood_ground", point_id=pool.key[i], rank=r,
                    stratum="", stratum_only=False, coverage_cum=cum, ear=ear[i], out_cob=out[i],
                    src_domain=pool.domain[i], site=pool.site[i], n_pool=len(pool))
        rows += [base | dict(domain=dom) | dict(zip(cols, R_all[i])) for dom in domains]
    return pd.DataFrame(rows)


def run(a: argparse.Namespace) -> int:
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    lib, metrics, pools = [], [], []
    for dom in a.domains:
        m, R_all, cols = load_pool(a, dom, wl)
        mask = band_mask(wl, LIB_RANGE) & ~fill_bands(R_all)
        R = R_all[:, mask]
        cls = m["class"].to_numpy()
        logger.info("%s: %d sampled candidates in %d pools, %d bands", dom, len(m),
                    m.subclass.nunique(), mask.sum())
        for sub, idx in m.groupby("subclass").indices.items():
            c = cls[idx[0]]
            rm, ok, ang = model(R[idx], R[idx], a)
            np.fill_diagonal(ok, False)        # an endmember does not count itself
            cov = ok & (rm <= a.rmse_max)
            n = len(idx) - 1
            off = np.eye(len(idx), dtype=bool)
            ear = np.where(off, 0, rm).sum(1) / max(n, 1)
            masa = np.where(off, 0, ang).sum(1) / max(n, 1)
            other = np.flatnonzero(cls != c)
            ro, oko, _ = model(R[idx], R[other], a)
            out_cls = {k: ((oko & (ro <= a.rmse_max))[:, cls[other] == k]).mean(1)
                       for k in np.unique(cls[other])}
            out = ((oko & (ro <= a.rmse_max))).mean(1)
            mt = m.iloc[idx][["point_id", "domain", "class", "subclass", "cluster", "dem"]].copy()
            mt["ear"], mt["masa"], mt["in_cob"] = ear, masa, cov.sum(1)
            mt["in_cob_share"] = cov.sum(1) / max(n, 1)
            mt["out_cob"] = out
            for k, v in out_cls.items():
                mt[f"out_cob_{k}"] = v
            elig = out <= a.out_max
            picks = select(cov, ear, elig, a)
            mt["selected_rank"] = 0
            for r, (i, cum) in enumerate(picks, 1):
                mt.iloc[i, mt.columns.get_loc("selected_rank")] = r
                lib.append(mt.iloc[i].to_dict() | dict(rank=r, coverage_cum=cum,
                                                        stratum=STRATUM.get(sub, ""),
                                                        stratum_only=sub in STRATUM)
                           | dict(zip(cols, R_all[idx[i]])))
            metrics.append(mt)
            sel = [i for i, _ in picks]
            bundle_cov = {f"models_{k}": float(((oko & (ro <= a.rmse_max))[sel][:, cls[other] == k]
                                                ).any(0).mean()) if sel else np.nan
                          for k in np.unique(cls[other])}
            pools.append(dict(domain=dom, **{"class": c}, subclass=sub, n=len(idx), k=len(sel),
                              eligible=int(elig.sum()),
                              coverage=picks[-1][1] if picks else 0.0,
                              ear_sel=float(ear[sel].mean()) if sel else np.nan,
                              ear_pool=float(np.median(ear))) | bundle_cov)
            p = pools[-1]
            logger.info("  %-15s n=%5d eligible %5d -> k=%2d coverage %.2f  bundle also models: %s",
                        sub, p["n"], p["eligible"], p["k"], p["coverage"],
                        {k[7:]: round(v, 2) for k, v in p.items()
                         if k.startswith("models_") and v and v > 0.01})
    L = pd.DataFrame(lib)
    L = pd.concat([L, ground_wood_bundle(a, wl, cols, a.domains)], ignore_index=True)
    if not a.no_dryland and a.shrub_records.exists() and a.site_spectra.exists():
        L = pd.concat([L, dryland_bundle(a, wl, cols)], ignore_index=True)
    lead = ["domain", "class", "subclass", "point_id", "rank", "stratum", "stratum_only", "coverage_cum",
            "ear", "masa", "in_cob", "in_cob_share", "out_cob", "cluster", "dem"]
    rest = [c for c in L.columns if c not in lead and not c.startswith("rfl1_band_")]
    L = L[[c for c in lead if c in L] + rest + cols]
    L = L.rename(columns={c: f"b{i + 1:03d}" for i, c in enumerate(cols)})
    out = a.dir / f"endmember_library_{a.year}.csv"
    L.round(6).to_csv(out, index=False)
    pd.concat(metrics).to_parquet(a.dir / f"endmember_library_metrics_{a.year}.parquet")
    P = pd.DataFrame(pools)
    P.round(4).to_csv(a.dir / f"endmember_library_{a.year}_pools.csv", index=False)
    logger.info("Wrote %s: %d endmembers (%s)", out, len(L),
                L.groupby("class").size().to_dict())
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--domains", nargs="+", default=["ALMO", "CRBU", "UPTA"])
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--n-max", type=int, default=2000, help="Candidates sampled per pool.")
    p.add_argument("--rmse-max", type=float, default=0.015, help="CoB RMSE limit (reflectance).")
    p.add_argument("--f-min", type=float, default=0.2, help="Min endmember fraction (max shade 0.8).")
    p.add_argument("--f-max", type=float, default=1.05)
    p.add_argument("--out-max", type=float, default=0.02,
                   help="Max share of other-class spectra a candidate may model.")
    p.add_argument("--k-max", type=int, default=15)
    p.add_argument("--coverage", type=float, default=0.95)
    p.add_argument("--min-gain", type=float, default=0.01)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--no-bundle-review", action="store_true",
                   help="Ignore data/small_reference/bundle_review_<Y>.csv (manual member decisions).")
    p.add_argument("--no-dryland", action="store_true",
                   help="Skip the dryland_shrub crown median (link_endmember_library.py "
                        "dryland adds a linked one for another year).")
    p.add_argument("--canopy-green-max", type=float, default=0.20,
                   help="Max green proxy (0 = in-situ wood, 1 = median conifer) for canopy candidates; <= 0 off.")
    p.add_argument("--insitu", type=Path, default=INSITU)
    p.add_argument("--lichen-npv", action="store_true", help="Keep lichen_rock in class npv (pre 2026-12-30).")
    p.add_argument("--ground-wood", action="store_true",
                   help="Add the drone-verified wood_ground bundle (off: it raised the Task C NPV bias).")
    p.add_argument("--drone-dir", type=Path, default=Path("data/derived/drone_review"))
    p.add_argument("--shrub-records", type=Path, default=Path("data/derived/shrub_records.csv"))
    p.add_argument("--site-spectra", type=Path,
                   default=Path("data/raw/ESS-DIVE-Spectra/site_extraction_spectra_2025 (1).csv"))
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level,
                        format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
