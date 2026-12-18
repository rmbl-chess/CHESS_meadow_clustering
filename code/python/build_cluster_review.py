#!/usr/bin/env python
"""
build_cluster_review.py — unmixing stage 4b: cluster review page for the
stage-4a endmember clusters (docs/unmixing_plan.md), and applying the
decisions it exports.

  build   writes data/derived/endmembers/review/
            index.html   the page (from code/python/review/cluster_review.html)
            data.js      clusters, p10/p50/p90 spectra, nearest in-situ
                         targets, exemplar metadata
            chips/       true-colour chips (640/550/460 nm) from the 2025 AOP
                         reflectance around each exemplar; resumable
          Open index.html in a browser. Decisions save in the browser
          (localStorage) and export as CSV.
  apply   merges exported decisions CSVs into the prune table:
            endmember_review_<Y>.parquet  prune table + review_decision,
                                          review_relabel, review_keep,
                                          keep_basis
          Litter (--purity-subclasses) is kept by spectrum, not review: brown
          litter and brown soil look alike in true colour. A candidate is kept
          when its chlorophyll (680 nm) and liquid-water (1200 nm) band depths
          are both within --litter-gv-max of the in-situ litter, on a scale
          where the median accepted herb is 1.

Exemplars per cluster: --n-core nearest the centroid (what the cluster is)
and --n-edge farthest from it (how wide it is).

  python code/python/build_cluster_review.py build
  python code/python/build_cluster_review.py apply decisions_*.csv
"""

from __future__ import annotations

import argparse
import json
import logging
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prune_endmember_candidates import (  # noqa: E402
    FAMILY, INSITU_MAX, LIB_RANGE, angles_deg, band_mask, fill_bands)

logger = logging.getLogger("build_cluster_review")

TEMPLATE = Path(__file__).resolve().parent / "review" / "cluster_review.html"
RGB_NM = (640, 550, 460)
UPSCALE = 5
CHL_SHOULDERS, CHL_CENTRE = (550, 750), (640, 700)
H2O_SHOULDERS, H2O_CENTRE = (1080, 1265), (1150, 1220)


def chip_png(da, wl, x, y, half, path: Path, stretch_max: float) -> bool:
    from PIL import Image, ImageDraw
    bi = [int(np.argmin(np.abs(wl - w))) for w in RGB_NM]
    sub = da.isel(wavelength=bi).sel(northing=slice(y + half + 0.1, y - half - 0.1),
                                     easting=slice(x - half - 0.1, x + half + 0.1))
    if sub.sizes["northing"] == 0 or sub.sizes["easting"] == 0:
        return False
    a = np.asarray(sub.transpose("northing", "easting", "wavelength").values, np.float32)
    nodata = np.all(a <= -9000, axis=2)
    a = np.clip(a / stretch_max, 0, 1) ** (1 / 1.8)          # fixed stretch: comparable across chips
    img = (a * 255).astype(np.uint8)
    img[nodata] = (40, 40, 40)
    r = int(round(sub["northing"].values[0] - y))
    c = int(round(x - sub["easting"].values[0]))
    im = Image.fromarray(img).resize((img.shape[1] * UPSCALE, img.shape[0] * UPSCALE),
                                     Image.NEAREST)
    d = ImageDraw.Draw(im)
    u = UPSCALE
    # 3x3 box only: its centre is the pixel, left unobscured
    d.rectangle([(c - 1) * u - 1, (r - 1) * u - 1, (c + 2) * u, (r + 2) * u], outline=(255, 0, 255))
    tmp = path.with_suffix(".tmp.png")
    im.save(tmp, optimize=True)
    tmp.replace(path)
    return True


def make_chips(ex: pd.DataFrame, out: Path, year: int, half: int, workers: int) -> None:
    from extract_year_effect_spectra import open_aop_store
    out.mkdir(parents=True, exist_ok=True)
    for dom, g in ex.groupby("domain"):
        todo = [r for r in g.itertuples(index=False)
                if not (out / f"{dom}_{r.point_id}.png").exists()]
        logger.info("%s chips: %d to make (%d done)", dom, len(todo), len(g) - len(todo))
        if not todo:
            continue
        ds = open_aop_store(dom, year)
        da, wl = ds.reflectance, np.asarray(ds.wavelength.values, float)

        def work(r):
            smax = 1.0 if r.subclass == "snow" else 0.25
            for attempt in range(3):
                try:
                    return chip_png(da, wl, r.x_utm, r.y_utm, half,
                                    out / f"{dom}_{r.point_id}.png", smax)
                except Exception as e:                      # noqa: BLE001
                    logger.warning("chip %s %s retry %d: %s", dom, r.point_id, attempt + 1, e)
                    time.sleep(5 * (attempt + 1))
            return False

        t0, ok = time.time(), 0
        with ThreadPoolExecutor(workers) as pool:
            for k, res in enumerate(pool.map(work, todo), 1):
                ok += bool(res)
                if k % 100 == 0 or k == len(todo):
                    el = (time.time() - t0) / 60
                    logger.info("  %s %d/%d chips (%.1f min, ~%.0f min left)", dom, k, len(todo),
                                el, el / k * (len(todo) - k))
        if ok < len(todo):
            logger.warning("%s: %d chips failed; rerun build to retry", dom, len(todo) - ok)


def num(v, nd):
    """Rounded float, or None for NaN (JSON has no NaN)."""
    return None if v is None or not np.isfinite(v) else round(float(v), nd)


def r4(v):
    return [None if not np.isfinite(x) else round(float(x), 4) for x in v]


def build(a: argparse.Namespace) -> int:
    d = a.dir
    wl = pd.read_csv(d / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    prune = pd.read_parquet(d / f"endmember_prune_{a.year}.parquet")
    clusters = pd.read_csv(d / f"endmember_clusters_{a.year}.csv")
    cspec = pd.read_parquet(d / f"endmember_cluster_spectra_{a.year}.parquet")
    t = pd.read_csv(a.insitu)
    t = t[t["subclass"].isin(FAMILY)].reset_index(drop=True)
    T = t.filter(regex=r"^b\d{3}$").to_numpy(float)
    bcols = [f"b{i + 1:03d}" for i in range(len(wl))]

    # fill bands from the cluster medians (any fill shows as -0.01 in p50)
    p50 = cspec[cspec.stat == "p50"][bcols].to_numpy(float)
    good = ~fill_bands(p50)
    m_lib = band_mask(wl, LIB_RANGE) & good
    m_ins = band_mask(wl, (LIB_RANGE[0], INSITU_MAX)) & good
    lib_idx = np.flatnonzero(m_lib)

    kept = prune[prune.cluster >= 0].copy()
    core = kept[kept.exemplar_rank <= a.n_core].assign(role="core")
    edge = (kept.sort_values("cluster_dist", ascending=False)
            .groupby(["domain", "subclass", "cluster"]).head(a.n_edge).assign(role="edge"))
    ex = pd.concat([core, edge]).drop_duplicates(["domain", "point_id"])
    logger.info("%d clusters, %d exemplars", len(clusters), len(ex))

    out = a.out
    out.mkdir(parents=True, exist_ok=True)
    if not a.skip_chips:
        make_chips(ex, out / "chips", a.year, a.chip_half, a.workers)

    spec = {(r.domain, r.subclass, int(r.cluster), r.stat): r for r in cspec.itertuples(index=False)}
    used_targets: set[int] = set()
    cl_out = []
    for c in clusters.itertuples(index=False):
        key = (c.domain, c.subclass, int(c.cluster))
        q = {s: np.array([getattr(spec[key + (s,)], b) for b in bcols], float)
             for s in ("p10", "p50", "p90")}
        ang = angles_deg(q["p50"][m_ins][None], T[:, m_ins])[0]
        near = np.argsort(ang)[:3]
        used_targets.update(near.tolist())
        e = ex[(ex.domain == c.domain) & (ex.subclass == c.subclass) & (ex.cluster == c.cluster)]
        e = e.sort_values(["role", "cluster_dist"])
        cl_out.append(dict(
            id=f"{c.domain}|{c.subclass}|{int(c.cluster)}", domain=c.domain, cls=c[1],
            subclass=c.subclass, cluster=int(c.cluster), n=int(c.n), dem=int(c.dem_median),
            landcover=c.top_landcover, l2=num(c.l2_median, 2), sa3=num(c.sa3_median, 2),
            insitu_top=c.insitu_top if isinstance(c.insitu_top, str) else "",
            insitu_top_share=num(c.insitu_top_share, 2), ambiguous=num(c.ambiguous_share, 2),
            p10=r4(q["p10"][lib_idx]), p50=r4(q["p50"][lib_idx]), p90=r4(q["p90"][lib_idx]),
            near=[dict(t=int(i), angle=round(float(ang[i]), 2)) for i in near],
            ex=[dict(pid=int(r.point_id), role=r.role, x=r.x_utm, y=r.y_utm,
                     lc=r.landcover, dem=num(r.dem, 0), chm=num(r.chm, 1),
                     ndvi=num(r.ndvi, 3), cai=num(r.cai, 3),
                     mat=r.insitu_material if isinstance(r.insitu_material, str) else "",
                     amb=bool(r.insitu_ambiguous), sa3=num(r.sa3_mean, 2))
                for r in e.itertuples(index=False)]))
    targets = {int(i): dict(id=t.target_id[i], mode=t["mode"][i], material=t.subclass[i],
                            family=FAMILY[t.subclass[i]], spec=r4(T[i][lib_idx]))
               for i in sorted(used_targets)}
    data = dict(year=a.year, built=time.strftime("%Y-%m-%d %H:%M"),
                wl=[round(float(w), 1) for w in wl[lib_idx]],
                subclasses=sorted(prune.subclass.unique().tolist()),
                clusters=cl_out, targets=targets, chip_half=a.chip_half, upscale=UPSCALE)
    (out / "data.js").write_text("window.REVIEW_DATA = " + json.dumps(data, separators=(",", ":"), allow_nan=False)
                                 + ";\n")
    shutil.copy(TEMPLATE, out / "index.html")
    logger.info("Wrote %s (open in a browser)", out / "index.html")
    return 0


def band_depth(R: np.ndarray, wl: np.ndarray, shoulders: tuple[float, float],
               centre: tuple[float, float]) -> np.ndarray:
    """Max depth below the straight-line continuum between two shoulder bands."""
    il, ih = (int(np.argmin(np.abs(wl - w))) for w in shoulders)
    idx = np.flatnonzero((wl >= centre[0]) & (wl <= centre[1]))
    rl, rh = R[:, [il]], R[:, [ih]]
    cont = rl + (rh - rl) * (wl[idx] - wl[il]) / (wl[ih] - wl[il])
    return np.nanmax(1 - R[:, idx] / cont, axis=1)


def green_depths(R: np.ndarray, wl: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Chlorophyll (red well, 550-750 nm continuum) and liquid-water (1200 nm,
    1080-1265 nm continuum) band depths: both near zero for dead material."""
    return (band_depth(R, wl, CHL_SHOULDERS, CHL_CENTRE),
            band_depth(R, wl, H2O_SHOULDERS, H2O_CENTRE))


def litter_purity(m: pd.DataFrame, a: argparse.Namespace, wl: np.ndarray) -> pd.DataFrame:
    """Green-contamination proxies for the --purity-subclasses candidates.

    Each depth is scaled linearly from 0 (median in-situ litter target) to 1
    (median accepted herb candidate): a rough green-vegetation fraction. A
    candidate is pure when both proxies are <= --litter-gv-max.
    """
    t = pd.read_csv(a.insitu)
    t = t[t["subclass"] == "litter"]
    tc, th = green_depths(t.filter(regex=r"^b\d{3}$").to_numpy(float), wl)
    herb = m.subclass.isin(["herb", "herb_alpine"]) & m.auto_keep & m.review_decision.eq("accept")
    want = m.subclass.isin(a.purity_subclasses) & m.auto_keep
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    parts = []
    for dom in m.domain.unique():
        sel = m[(m.domain == dom) & (want | herb)][["domain", "point_id"]]
        s = pd.read_parquet(a.dir / f"endmember_spectra_{dom}_{a.year}.parquet",
                            columns=["point_id"] + cols)
        s = s[s.point_id.isin(sel.point_id)]
        c, h = green_depths(s[cols].to_numpy(float), wl)
        parts.append(pd.DataFrame(dict(domain=dom, point_id=s.point_id.to_numpy(),
                                       chl_depth=c, h2o_depth=h)))
    d = m[["domain", "point_id"]].merge(pd.concat(parts), on=["domain", "point_id"], how="left")
    lo = np.array([np.median(tc), np.median(th)])
    hi = np.array([d.chl_depth[herb.to_numpy()].median(), d.h2o_depth[herb.to_numpy()].median()])
    logger.info("green proxies: 0 = in-situ litter (n=%d; chl %.3f, h2o %.3f), "
                "1 = accepted herb (n=%d; chl %.3f, h2o %.3f)",
                len(t), lo[0], lo[1], int(herb.sum()), hi[0], hi[1])
    d["gv_chl"] = (d.chl_depth - lo[0]) / (hi[0] - lo[0])
    d["gv_h2o"] = (d.h2o_depth - lo[1]) / (hi[1] - lo[1])
    d["litter_pure"] = (want.to_numpy() & d.gv_chl.le(a.litter_gv_max)
                        & d.gv_h2o.le(a.litter_gv_max))
    d.loc[~want.to_numpy(), ["chl_depth", "h2o_depth", "gv_chl", "gv_h2o"]] = np.nan
    return d.drop(columns=["domain", "point_id"])


def apply(a: argparse.Namespace) -> int:
    prune = pd.read_parquet(a.dir / f"endmember_prune_{a.year}.parquet")
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    dec = pd.concat([pd.read_csv(f).assign(source=str(f)) for f in a.decisions], ignore_index=True)
    dec["saved_at"] = pd.to_datetime(dec["saved_at"])
    dec = dec.sort_values("saved_at").drop_duplicates(["domain", "subclass", "cluster"], keep="last")
    logger.info("%d cluster decisions: %s", len(dec), dec.decision.value_counts().to_dict())
    m = prune.merge(dec[["domain", "subclass", "cluster", "decision", "relabel", "note", "reviewer"]]
                    .rename(columns={"decision": "review_decision", "relabel": "review_relabel",
                                     "note": "review_note", "reviewer": "review_reviewer"}),
                    on=["domain", "subclass", "cluster"], how="left")
    m["review_keep"] = m.auto_keep & m.review_decision.eq("accept")
    m["keep_basis"] = np.where(m.review_keep, "review", "")
    # litter can't be told from soil in true colour: keep the least-green
    # candidates by spectrum instead (unless the reviewer rejected the cluster)
    if a.purity_subclasses:
        m = pd.concat([m, litter_purity(m, a, wl)], axis=1)
        pure = m.litter_pure & ~m.review_decision.eq("reject")
        m.loc[m.subclass.isin(a.purity_subclasses), "review_keep"] = pure
        m.loc[pure, "keep_basis"] = "litter_purity"
    m.to_parquet(a.dir / f"endmember_review_{a.year}.parquet", index=False)
    s = m[m.cluster >= 0].groupby(["subclass"]).agg(
        clusters=("cluster", "nunique"), auto_keep=("auto_keep", "sum"),
        reviewed_candidates=("review_decision", lambda x: x.notna().sum()),
        review_keep=("review_keep", "sum"))
    logger.info("Wrote %s\n%s", a.dir / f"endmember_review_{a.year}.parquet", s.to_string())
    logger.info("review_keep by domain:\n%s",
                m[m.review_keep].groupby(["domain", "class"]).size().unstack(0).to_string())
    pending = m[(m.cluster >= 0) & m.review_decision.isna()][["domain", "subclass", "cluster"]] \
        .drop_duplicates()
    logger.info("%d clusters not yet reviewed", len(pending))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--log-level", default="INFO")
    sp = p.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("--out", type=Path, default=Path("data/derived/endmembers/review"))
    b.add_argument("--insitu", type=Path,
                   default=Path("data/derived/endmembers/insitu_targets_2025_neon.csv"))
    b.add_argument("--n-core", type=int, default=5)
    b.add_argument("--n-edge", type=int, default=3)
    b.add_argument("--chip-half", type=int, default=20, help="Chip half-width in metres.")
    b.add_argument("--workers", type=int, default=12)
    b.add_argument("--skip-chips", action="store_true")
    ap = sp.add_parser("apply")
    ap.add_argument("decisions", type=Path, nargs="+")
    ap.add_argument("--insitu", type=Path,
                    default=Path("data/derived/endmembers/insitu_targets_2025_neon.csv"))
    ap.add_argument("--purity-subclasses", nargs="*", default=["litter", "litter_alpine"],
                    help="Kept by the spectral green-contamination test, not review "
                         "(rejected clusters stay out). Empty to disable.")
    ap.add_argument("--litter-gv-max", type=float, default=0.10,
                    help="Max green proxy (0 = in-situ litter, 1 = accepted herb) on both "
                         "the chlorophyll and the 1200 nm water depth.")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level,
                        format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
    return build(a) if a.cmd == "build" else apply(a)


if __name__ == "__main__":
    sys.exit(main())
