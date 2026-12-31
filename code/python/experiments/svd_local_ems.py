#!/usr/bin/env python
"""Local substrate / vegetation / dark (SVD) endmembers from the 2025 mosaics (objective 5, round 1, E12).

sample : random 500 x 500 px blocks per domain (seeded), random pixels per block, 2025 AOP icechunk store.
apex   : snow (NDSI > 0.4) and no-data out; PCA of the pooled sample (library band mask); the S, V, D apexes are
         the convex-hull vertices in PC1-PC3 space spanning the largest triangle (N-FINDR, Winter 1999, with p = 3);
         each EM is the mean spectrum of the k pixels nearest its apex. Labels: V = highest NDVI, D = darkest,
         S = the third. Repeated on bootstrap halves of the sample for the EM-sensitivity metric.

  python code/python/experiments/svd_local_ems.py sample   # -> data/derived/experiments/E12/svd_sample_2025.parquet
  python code/python/experiments/svd_local_ems.py apex     # -> data/derived/experiments/E12/svd_local_ems_2025.csv
"""
import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from prune_endmember_candidates import LIB_RANGE, band_mask  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
log = logging.getLogger("svd_local_ems")
OUT = Path("data/derived/experiments/E12")
WL = Path("data/derived/endmembers/endmember_spectra_2025_wavelengths.csv")


def sample(a) -> int:
    from extract_year_effect_spectra import NO_DATA_SENTINEL, open_aop_store
    rng = np.random.default_rng(a.seed)
    parts = []
    for dom in ("ALMO", "CRBU", "UPTA"):
        da = open_aop_store(dom, 2025).reflectance.transpose("wavelength", "northing", "easting")
        ni, nj = da.sizes["northing"] // 500, da.sizes["easting"] // 500
        blocks = rng.permutation([(i, j) for i in range(ni) for j in range(nj)])
        got = 0
        for bi, bj in blocks:
            if got >= a.blocks:
                break
            ii = bi * 500 + rng.integers(0, 500, a.pixels)
            jj = bj * 500 + rng.integers(0, 500, a.pixels)
            probe = np.asarray(da.isel(wavelength=60, northing=xr.DataArray(ii[:50], dims="p"),
                                       easting=xr.DataArray(jj[:50], dims="p")).values)
            if (probe > NO_DATA_SENTINEL).mean() < 0.5:
                continue
            X = np.asarray(da.isel(northing=xr.DataArray(ii, dims="p"), easting=xr.DataArray(jj, dims="p")).values,
                           np.float32).T
            ok = (X > NO_DATA_SENTINEL).all(1)
            parts.append(pd.concat([pd.DataFrame(dict(domain=dom, block=f"{bi}_{bj}", i=ii[ok], j=jj[ok])),
                                    pd.DataFrame(X[ok], columns=[f"b{k + 1:03d}" for k in range(X.shape[1])])],
                                   axis=1))
            got += 1
            log.info("%s block %d,%d: %d valid pixels (%d/%d)", dom, bi, bj, ok.sum(), got, a.blocks)
    OUT.mkdir(parents=True, exist_ok=True)
    S = pd.concat(parts, ignore_index=True)
    S.to_parquet(OUT / "svd_sample_2025.parquet", index=False)
    log.info("wrote %d pixels", len(S))
    return 0


def indices(X, wl):
    b = lambda w: X[:, int(np.argmin(abs(wl - w)))]  # noqa: E731
    with np.errstate(divide="ignore", invalid="ignore"):
        return (b(860) - b(660)) / (b(860) + b(660)), (b(560) - b(1650)) / (b(560) + b(1650))


def apexes(X: np.ndarray, Z: np.ndarray, k: int, ndvi: np.ndarray) -> tuple[np.ndarray, list[int]]:
    from itertools import combinations

    from scipy.spatial import ConvexHull
    hv = ConvexHull(Z).vertices
    best, tri = -1.0, None
    for p, q, r in combinations(hv, 3):
        ar = np.linalg.norm(np.cross(Z[q] - Z[p], Z[r] - Z[p]))
        if ar > best:
            best, tri = ar, (p, q, r)
    E, idx = [], []
    for v in tri:
        nn = np.argsort(np.linalg.norm(Z - Z[v], axis=1))[:k]
        E.append(X[nn].mean(0))
        idx.append(v)
    E = np.array(E)
    nd = np.array([ndvi[i] for i in idx])
    br = E.mean(1)
    iv = int(np.argmax(nd))
    rest = [i for i in range(3) if i != iv]
    i_d = rest[int(np.argmin(br[rest]))]
    i_s = [i for i in rest if i != i_d][0]
    return E[[i_s, iv, i_d]], [idx[i_s], idx[iv], idx[i_d]]


def apex(a) -> int:
    from sklearn.decomposition import PCA
    wl = pd.read_csv(WL).wavelength_nm.to_numpy()
    S = pd.read_parquet(OUT / "svd_sample_2025.parquet")
    bc = [c for c in S.columns if c[0] == "b" and c[1:].isdigit()]
    X = S[bc].to_numpy(float)
    ndvi, ndsi = indices(X, wl)
    keep = (ndsi <= 0.4) & np.isfinite(ndvi)
    S, X, ndvi = S[keep].reset_index(drop=True), X[keep], ndvi[keep]
    m = band_mask(wl, LIB_RANGE) & (X > -0.005).all(0)
    log.info("sample: %d pixels after the snow mask; %d bands", len(X), m.sum())
    pca = PCA(3, random_state=0).fit(X[:, m])
    Z = pca.transform(X[:, m])
    E, idx = apexes(X, Z, a.k, ndvi)
    rows = [dict(em=n, draw="all", **{f"b{i + 1:03d}": v for i, v in enumerate(e)}) for n, e in zip("SVD", E)]
    rng = np.random.default_rng(a.seed)
    for r in range(a.draws):                                  # EM sensitivity: bootstrap halves of the blocks
        blk = S.block.unique()
        pick = S.block.isin(rng.choice(blk, len(blk) // 2, replace=False)).to_numpy()
        Eb, _ = apexes(X[pick], Z[pick], a.k, ndvi[pick])
        rows += [dict(em=n, draw=f"half{r + 1}", **{f"b{i + 1:03d}": v for i, v in enumerate(e)})
                 for n, e in zip("SVD", Eb)]
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "svd_local_ems_2025.csv", index=False)
    log.info("apex pixels: %s; EM mean reflectance S %.3f V %.3f D %.3f; PCA var %s", S.loc[idx, "domain"].tolist(),
             E[0].mean(), E[1].mean(), E[2].mean(), np.round(pca.explained_variance_ratio_, 3).tolist())
    return 0


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cmd", choices=["sample", "apex"])
    p.add_argument("--blocks", type=int, default=30, help="valid blocks per domain")
    p.add_argument("--pixels", type=int, default=1500, help="random pixels per block")
    p.add_argument("--k", type=int, default=50, help="pixels averaged at each apex")
    p.add_argument("--draws", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    return sample(a) if a.cmd == "sample" else apex(a)


if __name__ == "__main__":
    sys.exit(main())
