#!/usr/bin/env python
"""
build_benchmarks.py — assemble the unmixing benchmark sets that need new work
(docs/unmixing_plan.md, "Metrics, thresholds and benchmarks"). Outputs go to
data/derived/benchmarks/ (gitignored); the splits are committed in
data/small_reference/benchmark_site_split.csv and dead_crowns_2025.csv.

  crowns   B6: every 2025 AOP pixel >= --min-cover inside a dead crown shifted
           into the AOP frame (all 392 crowns, any NDVI), with spectra from the
           icechunk store (extract_endmember_spectra.py, local).
             dead_crown_pixels_2025.parquet  site, fid, species, split, usable
                                              crown, cover, chm, ndvi, rfl1_*
  stable   B8: CRBU 2018 <-> 2025 stable-ground pairs from data already on disk.
           Raw 2018 spectra: divide by endmember_gain_CRBU_2018.csv before use.
             bare     year-effect v2 non-vegetated points, NDVI < 0.2 both years
                      (240; independent of the gain fit, which used linked minerals)
             conifer  linked 4d pairs of 2025 conifer candidates (alive in 2025:
                      NDVI >= 0.78, CHM >= 3, so alive in 2018), homogeneous 3x3 in
                      both years. NOT filtered by linked_keep, whose angle cut
                      would remove real noise along with change.
           Split dev / test by a 1 km checkerboard.
             stable_ground_CRBU.parquet  kind, point_id, x, y, split, s25_*, s18_*

  python code/python/build_benchmarks.py crowns
  crowns18 the B6 pixels in CRBU re-read from the 2018 AOP store (raw; divide by
           the gain before use): the objective-4 known-change set (most of these
           trees died after 2018).
             dead_crown_pixels_2018_CRBU.parquet

  python code/python/build_benchmarks.py stable
  python code/python/build_benchmarks.py crowns18
"""

from __future__ import annotations

import argparse
import logging
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import shapely

sys.path.insert(0, str(Path(__file__).resolve().parent))
import refresh_crown_candidates as RC  # noqa: E402

logger = logging.getLogger("build_benchmarks")
OUT = Path("data/derived/benchmarks")


def crowns(a: argparse.Namespace) -> int:
    work = a.out / "crown_pixels"
    work.mkdir(parents=True, exist_ok=True)
    C = RC.load_crowns(a.crown_dir, a.crown_table)
    tab = pd.read_csv(a.crown_table).set_index(["site", "fid"])
    rows = []
    for c in C.itertuples():
        x0, y0, x1, y1 = c.geom.bounds
        for x in np.arange(np.floor(x0), np.ceil(x1)) + 0.5:
            for y in np.arange(np.floor(y0), np.ceil(y1)) + 0.5:
                f = c.geom.intersection(shapely.box(x - 0.5, y - 0.5, x + 0.5, y + 0.5)).area
                if f >= a.min_cover:
                    rows.append(dict(domain=c.domain, site=c.site, crown_fid=c.fid, species=c.species,
                                     x_utm=x, y_utm=y, cover=round(f, 3)))
    P = pd.DataFrame(rows)
    t = tab.loc[list(zip(P.site, P.crown_fid))]
    P["split"] = t.split.to_numpy()
    P["usable_crown"] = t.usable.to_numpy()
    # a pixel can touch two crowns: keep its largest share
    P = P.sort_values("cover", ascending=False).drop_duplicates(["domain", "x_utm", "y_utm"])
    P["tile"] = [f"{int(x // 1000 * 1000)}_{int(y // 1000 * 1000)}" for x, y in zip(P.x_utm, P.y_utm)]
    P["point_id"] = np.arange(1, len(P) + 1)
    P["class"], P["subclass"] = "npv", "dead_crown_benchmark"
    P["ndvi"] = 9.0           # no stage-1 NDVI: |NDVI| > 1 is skipped by the extractor's alignment check
    logger.info("%d crown pixels >= %.2f inside (%s)", len(P), a.min_cover,
                P.groupby(["domain", "split"]).size().to_dict())
    doms = sorted(P.domain.unique())
    for dom in doms:
        RC.write_points_gpkg(P[P.domain == dom].drop(columns="domain").assign(domain=dom),
                             work / f"endmember_candidates_{dom}_{a.year}.gpkg")
    if not a.skip_extract:
        subprocess.run([sys.executable, str(Path(__file__).with_name("extract_endmember_spectra.py")),
                        "--domains", *doms, "--year", str(a.year), "--in-dir", str(work),
                        "--out-dir", str(work), "--workers", str(a.workers)], check=True)
    S = pd.concat([pd.read_parquet(work / f"endmember_spectra_{d}_{a.year}.parquet") for d in doms],
                  ignore_index=True)
    S = S.drop(columns=[c for c in S.columns if c.startswith("rfl3_")])
    S["usable_crown"] = S.usable_crown.astype(bool)          # sqlite round trip: 0 / 1
    if "crown_fid" not in S:      # parts extracted before the rename lost "fid" (the reader drops it)
        S = S.merge(P[["domain", "x_utm", "y_utm", "crown_fid"]], on=["domain", "x_utm", "y_utm"])
    out = a.out / f"dead_crown_pixels_{a.year}.parquet"
    S.to_parquet(out, index=False)
    u = S[S.usable_crown]
    logger.info("Wrote %s: %d pixels (%d in usable crowns; test %d / dev %d)", out, len(S), len(u),
                int((u.split == "test").sum()), int((u.split == "dev").sum()))
    return 0


def stable(a: argparse.Namespace) -> int:
    em, v2 = Path("data/derived/endmembers"), Path("data/derived/year_effect_v2")
    wl = pd.read_csv(em / "endmember_spectra_2025_wavelengths.csv").wavelength_nm.to_numpy()
    nb = len(wl)
    out = []
    D = pd.read_parquet(v2 / "year_effect_v2_spectra.parquet")
    wv = pd.read_csv(v2 / "year_effect_v2_spectra_wavelengths.csv").wavelength_nm.to_numpy()
    if len(wv) != nb or np.abs(wv - wl).max() > 0.5:
        raise SystemExit("year-effect v2 bands differ from the 2025 library bands")
    c1 = [f"rfl_band_{i + 1}" for i in range(nb)]
    x, y = D[D.year == 2018].set_index("point_id"), D[D.year == 2025].set_index("point_id")
    ids = x.index.intersection(y.index)
    x, y = x.loc[ids], y.loc[ids]
    bare = ((x.point_type == "non_vegetated") & (x.ndvi < 0.2) & (y.ndvi < 0.2)).to_numpy()
    out.append(pd.concat([pd.DataFrame(dict(kind="bare", point_id=ids[bare], x_utm=y.x_utm[bare].to_numpy(),
                                            y_utm=y.y_utm[bare].to_numpy())),
                          pd.DataFrame(y[c1].to_numpy(np.float32)[bare], columns=[f"s25_{i + 1}" for i in range(nb)]),
                          pd.DataFrame(x[c1].to_numpy(np.float32)[bare], columns=[f"s18_{i + 1}" for i in range(nb)])],
                         axis=1))
    pts = pd.read_parquet(em / "endmember_link_points_CRBU_2018.parquet")
    raw = pd.read_parquet(em / "endmember_link_spectra_CRBU_2018.parquet")
    rv = pd.read_parquet(em / f"endmember_review_{a.year}.parquet", columns=["domain", "point_id", "chm", "ndvi"])
    rv = rv[rv.domain == "CRBU"]
    c = pts[pts.subclass.eq("conifer")].merge(rv, on="point_id").merge(
        raw[["point_id", "sa3_mean"] + [f"rfl1_band_{i + 1}" for i in range(nb)]], on="point_id",
        suffixes=("", "_t"))
    c = c[(c.ndvi >= 0.78) & (c.chm >= 3) & (c.sa3_mean <= a.homog_max) & (c.sa3_mean_t <= a.homog_max)]
    out.append(pd.concat([pd.DataFrame(dict(kind="conifer", point_id=c.point_id.to_numpy(),
                                            x_utm=c.x_utm.to_numpy(), y_utm=c.y_utm.to_numpy())),
                          pd.DataFrame(c[[f"base_band_{i + 1}" for i in range(nb)]].to_numpy(np.float32),
                                       columns=[f"s25_{i + 1}" for i in range(nb)]),
                          pd.DataFrame(c[[f"rfl1_band_{i + 1}" for i in range(nb)]].to_numpy(np.float32),
                                       columns=[f"s18_{i + 1}" for i in range(nb)])], axis=1))
    S = pd.concat(out, ignore_index=True)
    S.insert(4, "split", np.where(((S.x_utm // 1000) + (S.y_utm // 1000)) % 2 == 0, "dev", "test"))
    a.out.mkdir(parents=True, exist_ok=True)
    f = a.out / "stable_ground_CRBU.parquet"
    S.to_parquet(f, index=False)
    logger.info("Wrote %s: %s", f, S.groupby(["kind", "split"]).size().to_dict())
    return 0


def crowns18(a: argparse.Namespace) -> int:
    import xarray as xr
    from extract_year_effect_spectra import NO_DATA_SENTINEL, open_aop_store
    d = pd.read_parquet(a.out / "dead_crown_pixels_2025.parquet", columns=["domain", "point_id", "x_utm", "y_utm"])
    d = d[d.domain == "CRBU"].reset_index(drop=True)
    da = open_aop_store("CRBU", 2018).reflectance.transpose("wavelength", "northing", "easting")
    E, N = da.easting.values, da.northing.values
    j, i = np.searchsorted(E, d.x_utm.values), np.searchsorted(-N, -d.y_utm.values)
    ok = (j < len(E)) & (i < len(N))
    ok[ok] = (np.abs(E[j[ok]] - d.x_utm[ok]) < 0.01) & (np.abs(N[i[ok]] - d.y_utm[ok]) < 0.01)
    d, i, j = d[ok].reset_index(drop=True), i[ok], j[ok]
    nb = da.sizes["wavelength"]
    out = []
    for (bi, bj), g in d.groupby([i // 500, j // 500]):
        k = g.index.to_numpy()
        Xb = np.asarray(da.isel(northing=xr.DataArray(i[k], dims="p"), easting=xr.DataArray(j[k], dims="p")).values,
                        np.float32).T
        Xb[Xb <= NO_DATA_SENTINEL] = np.nan
        out.append(pd.concat([g[["point_id"]].reset_index(drop=True),
                              pd.DataFrame(Xb, columns=[f"rfl1_band_{b + 1}" for b in range(nb)])], axis=1))
        logger.info("  block %s: %d pixels", (bi, bj), len(g))
    R = pd.concat(out, ignore_index=True)
    f = a.out / "dead_crown_pixels_2018_CRBU.parquet"
    R.to_parquet(f, index=False)
    logger.info("Wrote %s: %d CRBU crown pixels re-read in 2018 (of %d)", f, len(R), int(ok.size))
    return 0


def stable9(a: argparse.Namespace) -> int:
    """The 9 raw 1 m pixels (3 x 3) around every stable-ground point, one year per call, so change can be
    scored per pixel (centre) and per 3 x 3 m block (mean of the 9 unmixed fractions)."""
    import xarray as xr
    from extract_year_effect_spectra import NO_DATA_SENTINEL, open_aop_store
    S = pd.read_parquet(a.out / "stable_ground_CRBU.parquet", columns=["kind", "point_id", "x_utm", "y_utm", "split"])
    da = open_aop_store("CRBU", a.stable_year).reflectance.transpose("wavelength", "northing", "easting")
    E, N = da.easting.values, da.northing.values
    j = np.abs(E[None, :] - S.x_utm.values[:, None]).argmin(1)
    i = np.abs(N[None, :] - S.y_utm.values[:, None]).argmin(1)
    ok = (np.abs(E[j] - S.x_utm) < 0.6) & (np.abs(N[i] - S.y_utm) < 0.6)
    nb = da.sizes["wavelength"]
    out = []
    for n_blk, ((bi, bj), g) in enumerate(S[ok].groupby([i[ok] // 500, j[ok] // 500])):
        if n_blk % a.shards != a.shard:
            continue
        k = g.index.to_numpy()
        di, dj = np.repeat([-1, 0, 1], 3), np.tile([-1, 0, 1], 3)
        ii, jj = (i[k][:, None] + di[None]).ravel(), (j[k][:, None] + dj[None]).ravel()
        X = np.asarray(da.isel(northing=xr.DataArray(ii, dims="p"), easting=xr.DataArray(jj, dims="p")).values,
                       np.float32).T
        X[X <= NO_DATA_SENTINEL] = np.nan
        out.append(pd.concat([pd.DataFrame(dict(point_id=np.repeat(g.point_id.values, 9),
                                                pix=np.tile(np.arange(9), len(k)))),
                              pd.DataFrame(X, columns=[f"b{b + 1}" for b in range(nb)])], axis=1))
        logger.info("%d block %s: %d points", a.stable_year, (bi, bj), len(k))
    R = pd.concat(out, ignore_index=True)
    f = a.out / f"stable_ground_CRBU_3x3_{a.stable_year}" / f"part{a.shard}.parquet"
    f.parent.mkdir(parents=True, exist_ok=True)
    R.to_parquet(f, index=False)
    logger.info("Wrote %s: %d points x 9 pixels (pix 4 = centre)", f, R.point_id.nunique())
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--log-level", default="INFO")
    sp = p.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("crowns")
    c.add_argument("--crown-dir", type=Path, default=RC.CROWN_DIR)
    c.add_argument("--crown-table", type=Path, default=Path("data/small_reference/dead_crowns_2025.csv"))
    c.add_argument("--min-cover", type=float, default=0.5)
    c.add_argument("--skip-extract", action="store_true")
    sp.add_parser("crowns18")
    st = sp.add_parser("stable")
    st.add_argument("--homog-max", type=float, default=2.0, help="sa3_mean (deg) for a homogeneous 3x3.")
    s9 = sp.add_parser("stable9")
    s9.add_argument("--stable-year", type=int, choices=[2018, 2025], required=True)
    s9.add_argument("--shard", type=int, default=0)
    s9.add_argument("--shards", type=int, default=1)
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    return {"crowns": crowns, "stable": stable, "crowns18": crowns18, "stable9": stable9}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
