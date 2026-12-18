#!/usr/bin/env python
"""
prune_endmember_candidates.py — unmixing stage 4a: automated pruning of the
stage-3 candidate spectra before human review (docs/unmixing_plan.md).

Spectrum = the candidate pixel (rfl1_band_*), not the 3x3 mean: endmembers
are pixels.

Bands: library range 400-2400 nm minus the water windows, AND minus NEON's
bad-band fill. The store holds -0.01 in every pixel at 384-399, 1360-1405,
1801-1966 and 2452-2512 nm; 1951-1966 sit outside the usual water window, and
left in they dominated every spectral angle (candidates looked ~7.7 deg from
every in-situ target whatever their class; with them dropped it is 2-4 deg).
Fill bands are detected from the data (-0.01 in > 99% of candidates).

Per candidate (domain x subclass groups):
  qc_neg        > 5% of library bands below -0.005 reflectance (not water)
  outlier       spectral angle to the group median spectrum > median + 3 MAD
  impure        3x3 purity angle (sa3_mean) > group median + 3 MAD
                (not wood_crown: mapped crowns are small by nature)
  insitu_*      nearest 2025 in-situ ASD target by spectral angle on the
                library bands up to 2290 nm (proximal spectra stop at 2296 nm)
  insitu_margin angle to the nearest target of an unexpected family minus
                angle to the nearest expected one (> 0 = expected is closer)
  cr_*          second opinion for NPV / soil: nearest target by angle between
                SWIR-2 absorption depths (1 - continuum-removed reflectance,
                2000-2290 nm; cellulose/lignin 2100, clay 2200). Not valid for
                GV canopies (conifers match litter/wood: no conifer canopy
                targets).
  conflict      the subclass should not match (EXPECTED) the full-spectrum
                family AND, for NPV / soil, not the cr_ family either. Each test
                alone misfires where the other is strong: soils with a little
                green match in-situ litter on the full spectrum (margin ~0.4
                deg, CAI < 0, cr_ says mineral 95%); ALMO dry wood matches soil
                on the full spectrum while cr_ says NPV 96%.
  insitu_ambiguous  exactly one of the two tests disagrees (kept; reported per
                cluster for review)
  auto_keep     none of the flags, and not shade_check (diagnostic only)
Then within each group, auto_keep candidates are clustered (PCA 10 + k-means on
library-band reflectance, brightness kept) for cluster-level review:
  cluster, cluster_dist, exemplar_rank (1 = nearest the centroid)

Outputs (data/derived/endmembers/):
  endmember_prune_<Y>.parquet          per candidate: attributes + flags + cluster
  endmember_clusters_<Y>.csv           per cluster summary, exemplar point ids
  endmember_cluster_spectra_<Y>.parquet per cluster p10 / p50 / p90 spectra

Run locally:
  python code/python/prune_endmember_candidates.py
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

logger = logging.getLogger("prune_endmember_candidates")

WATER_BANDS = ((1340, 1450), (1800, 1950))
LIB_RANGE = (400, 2400)          # same band rule as the products (drop >2400 nm)
INSITU_MAX = 2290                # proximal in-situ spectra stop at 2296 nm
INSITU_CR = (2000, 2290)         # continuum-removed second-opinion window
FILL = -0.01                     # NEON bad-band fill after scaling

# in-situ subclass -> material family
FAMILY = {"leaf": "gv", "canopy": "gv",
          "litter": "npv", "mixed_pv": "npv", "wood": "npv",
          "lichen": "lichen", "lichen_on_rock": "lichen", "rock_lichen": "lichen",
          "soil": "mineral", "gravel": "mineral", "rock": "mineral"}
# candidate subclass -> in-situ families it may match. Lichen matches litter on
# every index in situ, so NPV candidates may match either; lichen_rock is
# labelled by its match, not tested.
EXPECTED = {
    **{s: {"gv"} for s in ("conifer", "deciduous_tree", "herb", "herb_alpine", "shrub")},
    **{s: {"npv", "lichen"} for s in ("litter", "litter_alpine", "wood", "wood_crown")},
    "lichen_rock": {"npv", "lichen", "mineral"},
    **{s: {"mineral"} for s in ("soil_open", "soil_bare", "soil_alpine")},
}


def band_mask(wl: np.ndarray, lo_hi: tuple[float, float]) -> np.ndarray:
    m = (wl >= lo_hi[0]) & (wl <= lo_hi[1])
    for a, b in WATER_BANDS:
        m &= ~((wl >= a) & (wl <= b))
    return m


def unit_rows(x: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(x, axis=1, keepdims=True)
    return x / np.where(n > 0, n, np.nan)


def angles_deg(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Spectral angle (degrees) between every row of a and every row of b."""
    return np.degrees(np.arccos(np.clip(unit_rows(a) @ unit_rows(b).T, -1, 1)))


def absorption_depth(X: np.ndarray, wl: np.ndarray, lo_hi: tuple[float, float]) -> np.ndarray:
    """1 - reflectance / upper-convex-hull continuum, per row, inside lo_hi."""
    m = (wl >= lo_hi[0]) & (wl <= lo_hi[1])
    w, Y = wl[m], np.asarray(X, float)[:, m]
    out = np.zeros_like(Y)
    for i, y in enumerate(Y):
        if not np.all(np.isfinite(y)) or y.max() <= 0:
            out[i] = np.nan
            continue
        hull: list[int] = []
        for j in range(len(w)):
            while len(hull) >= 2:
                a, b = hull[-2], hull[-1]
                if (y[b] - y[a]) * (w[j] - w[a]) <= (y[j] - y[a]) * (w[b] - w[a]):
                    hull.pop()
                else:
                    break
            hull.append(j)
        out[i] = 1 - y / np.interp(w, w[hull], y[hull])
    return out + 1e-6        # a featureless spectrum has no direction


def mad_flag(x: pd.Series, k: float = 3.0) -> pd.Series:
    med = x.median()
    mad = 1.4826 * (x - med).abs().median()
    return x > med + k * max(mad, 1e-6)


def fill_bands(R: np.ndarray) -> np.ndarray:
    """Bands holding the bad-band fill value in > 99% of pixels."""
    return np.isclose(R, FILL, atol=1e-6).mean(0) > 0.99


def load_insitu(path: Path, wl: np.ndarray) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    t = pd.read_csv(path)
    t = t[t["subclass"].isin(FAMILY)].reset_index(drop=True)
    spec = t.filter(regex=r"^b\d{3}$").to_numpy(float)
    if spec.shape[1] != len(wl):
        raise SystemExit(f"{path}: {spec.shape[1]} bands vs {len(wl)} AOP bands")
    if np.isnan(absorption_depth(spec, wl, INSITU_CR)).any():
        raise SystemExit("in-situ targets have NaN inside the comparison window")
    meta = t[["target_id", "mode", "class", "subclass"]].copy()
    meta["family"] = meta["subclass"].map(FAMILY)
    if np.isnan(spec[:, band_mask(wl, (LIB_RANGE[0], INSITU_MAX))]).any():
        raise SystemExit("in-situ targets have NaN inside 400-2290 nm")
    return meta, spec, absorption_depth(spec, wl, INSITU_CR)


def insitu_match(R: np.ndarray, subclasses: pd.Series, tmeta: pd.DataFrame,
                 T: np.ndarray, prefix: str = "insitu") -> pd.DataFrame:
    A = angles_deg(R, T)
    best = np.nanargmin(A, axis=1)
    out = pd.DataFrame({
        f"{prefix}_target": tmeta["target_id"].to_numpy()[best],
        f"{prefix}_material": tmeta["subclass"].to_numpy()[best],
        f"{prefix}_family": tmeta["family"].to_numpy()[best],
        f"{prefix}_angle": A[np.arange(len(A)), best],
    })
    if prefix != "insitu":
        return out
    out.insert(3, "insitu_mode", tmeta["mode"].to_numpy()[best])
    fam = tmeta["family"].to_numpy()
    margin = np.full(len(A), np.nan)
    for sub, exp in EXPECTED.items():
        rows = np.flatnonzero(subclasses.to_numpy() == sub)
        if len(rows) == 0:
            continue
        inn, outt = np.isin(fam, list(exp)), ~np.isin(fam, list(exp))
        if inn.any() and outt.any():
            margin[rows] = A[np.ix_(rows, np.flatnonzero(outt))].min(1) - \
                A[np.ix_(rows, np.flatnonzero(inn))].min(1)
    out["insitu_margin"] = margin
    exp_ok = [f in EXPECTED.get(s, {f}) for s, f in zip(subclasses, out["insitu_family"])]
    out["conflict"] = ~np.asarray(exp_ok) & subclasses.isin(EXPECTED).to_numpy()
    return out


def cluster_group(R: np.ndarray, seed: int, k_max: int) -> tuple[np.ndarray, np.ndarray, int]:
    n = len(R)
    k = int(np.clip(np.sqrt(n / 8), 2, k_max)) if n >= 6 else 1
    if k == 1:
        return np.zeros(n, int), np.zeros(n), 1
    X = PCA(n_components=min(10, n - 1, R.shape[1]), random_state=seed).fit_transform(R)
    km = KMeans(n_clusters=k, n_init=4, random_state=seed).fit(X)
    dist = np.linalg.norm(X - km.cluster_centers_[km.labels_], axis=1)
    return km.labels_, dist, k


def run(a: argparse.Namespace) -> int:
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    tmeta, T_full, T_cr = load_insitu(a.insitu, wl)
    logger.info("%d in-situ targets (%s)", len(tmeta), tmeta["family"].value_counts().to_dict())

    cols1 = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    frames, cl_rows, cl_spec = [], [], []
    for dom in a.domains:
        df = pd.read_parquet(a.dir / f"endmember_spectra_{dom}_{a.year}.parquet")
        R_all = df[cols1].to_numpy(np.float32)
        df = df.drop(columns=[c for c in df.columns if c.startswith(("rfl1_", "rfl3_"))])
        good = ~fill_bands(R_all)
        m_lib = band_mask(wl, LIB_RANGE) & good
        m_ins = band_mask(wl, (LIB_RANGE[0], INSITU_MAX)) & good
        R = R_all[:, m_lib]
        drop = np.flatnonzero(band_mask(wl, LIB_RANGE) & ~good)
        logger.info("%s: %d candidates; %d library bands (%d in-situ); fill bands dropped "
                    "inside the library range: %s", dom, len(df), m_lib.sum(), m_ins.sum(),
                    np.round(wl[drop]).astype(int).tolist())

        df["qc_neg"] = ((R < -0.005).mean(1) > 0.05) & ~df["subclass"].isin(["water", "shade_check"])
        df["sa_median"] = np.nan
        for sub, idx in df.groupby("subclass").indices.items():
            med = np.nanmedian(R[idx], axis=0, keepdims=True)
            df.loc[df.index[idx], "sa_median"] = angles_deg(R[idx], med)[:, 0]
        g = df.groupby("subclass")
        df["outlier"] = g["sa_median"].transform(mad_flag).astype(bool)
        df["impure"] = g["sa3_mean"].transform(mad_flag).astype(bool) & ~df["subclass"].eq("wood_crown")

        ref = df["subclass"].isin(EXPECTED).to_numpy()
        ins = insitu_match(R_all[:, m_ins], df["subclass"], tmeta, T_full[:, m_ins])
        cr_ref = ref & df["class"].isin(["npv", "soil"]).to_numpy()
        D = np.ones((len(df), T_cr.shape[1]))
        D[cr_ref] = absorption_depth(R_all[cr_ref], wl, INSITU_CR)
        cr = insitu_match(np.nan_to_num(D, nan=1.0), df["subclass"], tmeta, T_cr, prefix="cr")
        df = pd.concat([df.reset_index(drop=True), ins, cr], axis=1)
        df.loc[~ref, [c for c in ins.columns if c != "conflict"]] = np.nan
        df.loc[~cr_ref, list(cr.columns)] = np.nan
        full_bad = df["conflict"].to_numpy()
        cr_bad = np.array([cr_ref[i] and f not in EXPECTED.get(s, set())
                           for i, (s, f) in enumerate(zip(df["subclass"], df["cr_family"]))])
        df["conflict"] = full_bad & (cr_bad | ~cr_ref)
        df["insitu_ambiguous"] = cr_ref & (full_bad ^ cr_bad)
        df["auto_keep"] = ~(df.qc_neg | df.outlier | df.impure | df.conflict) & \
            ~df["subclass"].eq("shade_check")

        df["cluster"], df["cluster_dist"], df["exemplar_rank"] = -1, np.nan, np.nan
        for sub, idx in df[df.auto_keep].groupby("subclass").indices.items():
            rows = df.index[df.auto_keep][idx]
            lab, dist, k = cluster_group(R[rows], a.seed, a.k_max)
            df.loc[rows, "cluster"] = lab
            df.loc[rows, "cluster_dist"] = dist
            df.loc[rows, "exemplar_rank"] = pd.Series(dist, index=rows).groupby(lab).rank(method="first")
            for c in range(k):
                r = rows[lab == c]
                sub_df = df.loc[r]
                ex = sub_df.nsmallest(a.n_exemplars, "cluster_dist")["point_id"].tolist()
                mats = sub_df["insitu_material"].value_counts(normalize=True)
                cl_rows.append(dict(
                    domain=dom, cls=sub_df["class"].iat[0], subclass=sub, cluster=c,
                    n=len(r), dem_median=round(sub_df["dem"].median()),
                    top_landcover=sub_df["landcover"].mode().iat[0],
                    l2_median=round(float(np.median(np.linalg.norm(R[r], axis=1))), 2),
                    sa3_median=round(sub_df["sa3_mean"].median(), 2),
                    insitu_top=mats.index[0] if len(mats) else "",
                    insitu_top_share=round(mats.iloc[0], 2) if len(mats) else np.nan,
                    insitu_angle_median=round(sub_df["insitu_angle"].median(), 2),
                    ambiguous_share=round(sub_df["insitu_ambiguous"].mean(), 2),
                    exemplars=" ".join(map(str, ex))))
                q = np.nanpercentile(R_all[r], [10, 50, 90], axis=0)
                for lab_q, v in zip(("p10", "p50", "p90"), q):
                    cl_spec.append(dict(domain=dom, subclass=sub, cluster=c, stat=lab_q,
                                        **{f"b{i + 1:03d}": float(x) for i, x in enumerate(v)}))
        frames.append(df)

        s = df.groupby("subclass").agg(
            n=("auto_keep", "size"), qc_neg=("qc_neg", "sum"), outlier=("outlier", "sum"),
            impure=("impure", "sum"), conflict=("conflict", "sum"),
            ambiguous=("insitu_ambiguous", "sum"), keep=("auto_keep", "sum"),
            clusters=("cluster", lambda c: c[c >= 0].nunique()))
        logger.info("%s summary:\n%s", dom, s.to_string())

    out = pd.concat(frames, ignore_index=True)
    out.to_parquet(a.dir / f"endmember_prune_{a.year}.parquet", index=False)
    cl = pd.DataFrame(cl_rows).rename(columns={"cls": "class"})
    cl.to_csv(a.dir / f"endmember_clusters_{a.year}.csv", index=False)
    pd.DataFrame(cl_spec).to_parquet(a.dir / f"endmember_cluster_spectra_{a.year}.parquet", index=False)
    logger.info("Wrote prune table (%d rows, %d auto_keep) and %d clusters",
                len(out), int(out.auto_keep.sum()), len(cl))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--domains", nargs="+", default=["CRBU", "ALMO", "UPTA"])
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--insitu", type=Path,
                   default=Path("data/derived/endmembers/insitu_targets_2025_neon.csv"))
    p.add_argument("--k-max", type=int, default=15, help="Max clusters per domain x subclass.")
    p.add_argument("--n-exemplars", type=int, default=5)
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
