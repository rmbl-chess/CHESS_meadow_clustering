#!/usr/bin/env python
"""
build_bundle_review.py — unmixing stage 4c review: manual curation of the
selected bundle members (endmember_library_<Y>.csv), one member at a time
(docs/unmixing_plan.md, "Bundle member review").

  build   writes data/derived/endmembers/bundle_review/
            index.html  the page (from code/python/review/bundle_review.html)
            data.js     members of --classes, ranked by priority; spectra, pool
                        bands, nearest other-class candidate, in-situ match
            chips/      per member: AOP true colour (41 m context, 11 m zoom),
                        CAI zoom; drone RGB + CHM (5 m, 1 cm) where the member
                        is inside a drone footprint
          Decisions save in the browser and export as CSV.
  apply   merges exported CSVs (newest per member wins) into the committed
          data/small_reference/bundle_review_<Y>.csv. load_pool
          (build_endmember_library.py) reads it: "drop" removes the candidate
          from its pool, a relabel to a known subclass moves it. Rebuild the
          library afterwards; replacements show up as pending on the next build.

Priority = the wrong-class signal a member absorbs when the drone-labelled
pixels and drone cells are unmixed with the library (bundle NNLS, GV/NPV/soil):
  pixels  sum of the member's share over labelled pixels of another class
          (mineral labels -> soil, litter/wood -> npv)
  cells   sum over cells (dryland strata excluded) of the member's share of
          its class's excess over the drone fraction
It only orders the queue. Decide from the imagery and spectrum, not from it.

  python code/python/build_bundle_review.py build                 # NPV first
  python code/python/build_bundle_review.py build --classes soil
  python code/python/build_bundle_review.py apply ~/Downloads/bundle_decisions_*.csv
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
from scipy.optimize import nnls

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_substrate_bundles as S  # noqa: E402
from build_cluster_review import green_depths, num, r4  # noqa: E402
from prune_endmember_candidates import angles_deg  # noqa: E402

logger = logging.getLogger("build_bundle_review")
TEMPLATE = Path(__file__).resolve().parent / "review" / "bundle_review.html"
DECISIONS = Path("data/small_reference/bundle_review_{year}.csv")
LABEL_CLASS = {**{k: "soil" for k in S.MINERAL}, "litter": "npv", "wood": "npv"}
CONTRAST = {"npv": "soil", "soil": "npv", "gv": "npv"}
RGB_NM, CAI_NM = (640, 550, 460), (2000, 2100, 2200)
CTX_HALF, ZOOM_HALF, CTX_UP, ZOOM_UP = 20, 5, 5, 19
DRYLAND_STRATA = ("dryland_chm", "dryland_plot_hi", "dryland_plot_lo")
META = ["x_utm", "y_utm", "source", "landcover", "chm", "dem", "slope", "cos_i", "sunlit",
        "ndvi", "cai", "ndli", "sa3_mean", "shade_n3", "insitu_target", "insitu_material",
        "insitu_angle", "insitu_ambiguous", "cluster"]


# ---------------------------------------------------------------- priority

def priority(lib, px, cells, cols, bc, mask) -> pd.DataFrame:
    """Wrong-class share each member takes over labelled pixels and drone cells."""
    lab = px[px.label.isin(LABEL_CLASS)].copy()
    lab["lcls"] = lab.label.map(LABEL_CLASS)
    cells = cells[~cells.stratum.isin(DRYLAND_STRATA)]
    out = []
    for dom, L in lib.groupby("domain"):
        A = L[bc].to_numpy(float).T[mask]
        cl = L["class"].to_numpy()
        tp, tc = np.zeros(len(L)), np.zeros(len(L))
        for x, c in zip(lab[lab.domain == dom][cols].to_numpy(float), lab.lcls[lab.domain == dom]):
            w = nnls(A, x[mask])[0]
            tp += np.where(cl != c, w / w.sum(), 0)
        C = cells[cells.domain == dom]
        for x, (_, r) in zip(C[cols].to_numpy(float), C.iterrows()):
            s = nnls(A, x[mask])[0]
            s = s / s.sum()
            for k in S.CLASSES:
                pred = s[cl == k].sum()
                if pred > 0:
                    tc += np.where(cl == k, s * max(0.0, pred - r[f"dr_{k}"]) / pred, 0)
        out.append(L[["domain", "point_id"]].assign(take_px=tp, take_cell=tc))
    P = pd.concat(out, ignore_index=True)
    P["priority"] = P.take_px + P.take_cell
    return P


# ---------------------------------------------------------------- chips

def _png(img: np.ndarray, up: int, centre: tuple[int, int], path: Path, box: int) -> None:
    from PIL import Image, ImageDraw
    r, c = centre
    im = Image.fromarray(img).resize((img.shape[1] * up, img.shape[0] * up), Image.NEAREST)
    d = ImageDraw.Draw(im)
    h = box // 2
    d.rectangle([(c - h) * up - 1, (r - h) * up - 1, (c + h + 1) * up, (r + h + 1) * up],
                outline=(255, 0, 255))
    tmp = path.with_suffix(".tmp.png")
    im.save(tmp, optimize=True)
    tmp.replace(path)


def cai_rgb(cai: np.ndarray) -> np.ndarray:
    """Diverging: soil-like (CAI < 0) brown, NPV-like (> 0) teal, -0.03..+0.05."""
    from matplotlib import colormaps
    v = np.clip((cai + 0.03) / 0.08, 0, 1)
    rgb = (colormaps["BrBG"](v)[..., :3] * 255).astype(np.uint8)
    rgb[~np.isfinite(cai)] = 40
    return rgb


def aop_chips(da, wl, x, y, out: Path, key: str) -> bool:
    bi = [int(np.argmin(np.abs(wl - w))) for w in RGB_NM + CAI_NM]
    h = CTX_HALF
    sub = da.isel(wavelength=bi).sel(northing=slice(y + h + 0.1, y - h - 0.1),
                                     easting=slice(x - h - 0.1, x + h + 0.1))
    if sub.sizes["northing"] == 0 or sub.sizes["easting"] == 0:
        return False
    a = np.asarray(sub.transpose("northing", "easting", "wavelength").values, np.float32)
    nodata = np.all(a <= -9000, axis=2)
    a[nodata] = np.nan
    r = int(round(sub["northing"].values[0] - y))
    c = int(round(x - sub["easting"].values[0]))
    rgb = (np.clip(np.nan_to_num(a[..., :3], nan=0) / 0.25, 0, 1) ** (1 / 1.8) * 255).astype(np.uint8)
    rgb[nodata] = (40, 40, 40)
    _png(rgb, CTX_UP, (r, c), out / f"{key}_ctx.png", 3)
    z = ZOOM_HALF
    r0, c0 = max(r - z, 0), max(c - z, 0)
    _png(rgb[r0:r + z + 1, c0:c + z + 1], ZOOM_UP, (r - r0, c - c0), out / f"{key}_zoom.png", 1)
    cai = 0.5 * (a[..., 3] + a[..., 5]) - a[..., 4]
    _png(cai_rgb(cai[r0:r + z + 1, c0:c + z + 1]), ZOOM_UP, (r - r0, c - c0),
         out / f"{key}_cai.png", 1)
    return True


def make_chips(M: pd.DataFrame, out: Path, year: int, workers: int) -> None:
    from extract_year_effect_spectra import open_aop_store
    out.mkdir(parents=True, exist_ok=True)
    for dom, g in M.groupby("domain"):
        todo = [r for r in g.itertuples(index=False) if not (out / f"{r.key}_cai.png").exists()]
        logger.info("%s AOP chips: %d to make (%d done)", dom, len(todo), len(g) - len(todo))
        if not todo:
            continue
        ds = open_aop_store(dom, year)
        da, wl = ds.reflectance, np.asarray(ds.wavelength.values, float)

        def work(r, da=da, wl=wl):
            for attempt in range(3):
                try:
                    return aop_chips(da, wl, r.x_utm, r.y_utm, out, r.key)
                except Exception as e:                      # noqa: BLE001  transient S3 stalls
                    logger.warning("chip %s retry %d: %s", r.key, attempt + 1, str(e)[:100])
                    time.sleep(5 * (attempt + 1))
            return False

        with ThreadPoolExecutor(workers) as pool:
            ok = sum(bool(v) for v in pool.map(work, todo))
        if ok < len(todo):
            logger.warning("%s: %d chips failed; rerun build to retry", dom, len(todo) - ok)


def drone_sites(M: pd.DataFrame, drone_dir: Path) -> pd.Series:
    """Drone site containing each member (None outside every footprint)."""
    import shapely

    import build_drone_review as B
    site = pd.Series([None] * len(M), index=M.index, dtype=object)
    try:
        names = B.sites()
    except Exception as e:                                  # noqa: BLE001  Drive not mounted
        logger.warning("drone mosaics unavailable (%s): no drone chips", e)
        return site
    for s in names:
        inside = shapely.contains_xy(B.footprint(s), M.x_utm.to_numpy(), M.y_utm.to_numpy())
        site[inside] = s
    return site


def make_drone_chips(M: pd.DataFrame, out: Path, drone_dir: Path) -> None:
    import build_drone_review as B
    info = pd.read_csv(drone_dir / "sites.csv").set_index("site")
    g = M[M.drone_site.notna()]
    for r in g.itertuples(index=False):
        p_rgb, p_chm = out / f"{r.key}_drgb.jpg", out / f"{r.key}_dchm.jpg"
        if p_rgb.exists() and p_chm.exists():
            continue
        i = info.loc[r.drone_site]
        try:
            B.chip(r.drone_site, r.x_utm, r.y_utm, (i.offset_e, i.offset_n), p_rgb, p_chm,
                   B.UAS / "RGB" / i.rgb, B.UAS / "CHM" / i.chm)
        except Exception as e:                              # noqa: BLE001
            logger.warning("drone chip %s: %s", r.key, e)
    logger.info("drone chips: %d members inside a drone footprint", len(g))


# ---------------------------------------------------------------- build

def build(a: argparse.Namespace) -> int:
    la = argparse.Namespace(**{**vars(a), "n_max": 2000, "seed": 0})
    wl, cols, bc, px, cells, lib, pools, mask = S.load(la)
    lib = lib[pd.to_numeric(lib.point_id, errors="coerce").notna()].copy()   # image candidates only
    lib["point_id"] = lib.point_id.astype("int64")
    P = priority(lib, px, cells, cols, bc, mask)
    # stratum-restricted members (canopy snags) aren't in the ground bundles the drone test
    # unmixes with: review them too, queued last with zero priority
    full = pd.read_csv(a.dir / f"endmember_library_{a.year}.csv", low_memory=False)
    st = full[full.get("stratum", pd.Series("", index=full.index)).fillna("").eq("canopy")
              & full["class"].isin(a.classes)].copy()
    if len(st):
        st["point_id"] = st.point_id.astype("int64")
        lib = pd.concat([lib, st], ignore_index=True)
        P = pd.concat([P, st[["domain", "point_id"]].assign(take_px=0.0, take_cell=0.0, priority=0.0)],
                      ignore_index=True)
    meta = pd.read_parquet(a.dir / f"endmember_review_{a.year}.parquet",
                           columns=["domain", "point_id"] + META)
    sel = lib[lib["class"].isin(a.classes)]
    sel = sel.drop(columns=[c for c in META if c in sel.columns])     # take them from the review table
    M = sel.merge(P, on=["domain", "point_id"]).merge(meta, on=["domain", "point_id"], how="left")
    M["key"] = M.domain + "_" + M.point_id.astype(str)
    M = M.sort_values("priority", ascending=False).reset_index(drop=True)
    M["prank"] = np.arange(1, len(M) + 1)
    logger.info("%d members of %s; priority top 10:\n%s", len(M), a.classes,
                M.head(10)[["key", "subclass", "take_px", "take_cell"]].round(2).to_string())

    out = a.out
    out.mkdir(parents=True, exist_ok=True)
    M["drone_site"] = drone_sites(M, a.drone_dir)
    if not a.skip_chips:
        make_chips(M, out / "chips", a.year, a.workers)
        make_drone_chips(M, out / "chips", a.drone_dir)

    # spectra: member, its pool's p10/p50/p90, the nearest other-class candidate
    lib_idx = np.flatnonzero(mask)
    t = pd.read_csv(a.insitu)
    T = t.set_index("target_id").filter(regex=r"^b\d{3}$")
    lit = t[t.subclass == "litter"].filter(regex=r"^b\d{3}$").to_numpy(float)
    lo = np.array([np.median(v) for v in green_depths(lit, wl)])
    H = np.concatenate([X[(m.subclass == "herb").to_numpy()] for m, X in pools.values()])
    hi = np.array([np.median(v) for v in green_depths(H, wl)])
    E = M[bc].to_numpy(float)
    gc, gh = green_depths(E, wl)
    M["green"] = np.maximum((gc - lo[0]) / (hi[0] - lo[0]), (gh - lo[1]) / (hi[1] - lo[1]))

    pool_band, members, mates = {}, [], {}
    for (dom, sub), g in lib.groupby(["domain", "subclass"]):
        mates[f"{dom}|{sub}"] = (dom + "_" + g.sort_values("rank").point_id.astype(str)).tolist()
    for r, e in zip(M.to_dict("records"), E):
        m, X = pools[r["domain"]]
        pk = f"{r['domain']}|{r['subclass']}"
        if pk not in pool_band:
            Xs = X[(m.subclass == r["subclass"]).to_numpy()]
            q = np.nanpercentile(Xs, [10, 50, 90], axis=0) if len(Xs) else np.full((3, len(wl)), np.nan)
            pool_band[pk] = dict(n=int(len(Xs)), p10=r4(q[0][lib_idx]), p50=r4(q[1][lib_idx]),
                                 p90=r4(q[2][lib_idx]))
        oc = CONTRAST[r["class"]]
        io = np.flatnonzero((m["class"] == oc).to_numpy())
        ang = angles_deg(e[mask][None], X[io][:, mask])[0]
        j = int(np.argmin(ang))
        tgt = r["insitu_target"] if isinstance(r["insitu_target"], str) and r["insitu_target"] in T.index else None
        g = r.get
        members.append(dict(
            key=r["key"], domain=r["domain"], cls=r["class"], subclass=r["subclass"],
            pid=int(r["point_id"]), rank=int(r["rank"]), prank=int(r["prank"]),
            take_px=num(r["take_px"], 2), take_cell=num(r["take_cell"], 2),
            x=num(r["x_utm"], 1), y=num(r["y_utm"], 1), source=r["source"], lc=r["landcover"],
            chm=num(r["chm"], 1), dem=num(r["dem"], 0), slope=num(r["slope"], 0),
            cos_i=num(r["cos_i"], 2), ndvi=num(r["ndvi"], 3), cai=num(r["cai"], 3),
            ndli=num(r["ndli"], 3), sa3=num(r["sa3_mean"], 2), green=num(r["green"], 2),
            out_soil=num(g("out_cob_soil", np.nan), 3), out_npv=num(g("out_cob_npv", np.nan), 3),
            out_gv=num(g("out_cob_gv", np.nan), 3),
            mat=r["insitu_material"] if isinstance(r["insitu_material"], str) else "",
            mat_angle=num(r["insitu_angle"], 1),
            amb=bool(r["insitu_ambiguous"]) if pd.notna(r["insitu_ambiguous"]) else False,
            drone=r["drone_site"] or "", spec=r4(e[lib_idx]),
            other=dict(cls=oc, subclass=m.subclass.iat[io[j]], angle=round(float(ang[j]), 2),
                       spec=r4(X[io[j]][lib_idx])),
            insitu=dict(id=tgt, spec=r4(T.loc[tgt].to_numpy(float)[lib_idx])) if tgt else None))

    prior = []
    f = Path(str(DECISIONS).format(year=a.year))
    if f.exists():
        prior = pd.read_csv(f).fillna("").to_dict("records")
    subs = sorted(set().union(*[set(m.subclass) for m, _ in pools.values()]))
    data = dict(year=a.year, built=time.strftime("%Y-%m-%d %H:%M"), classes=a.classes,
                wl=[round(float(w), 1) for w in wl[lib_idx]], members=members, pools=pool_band,
                mates=mates, subclasses=subs, prior=prior, first_pass=a.first_pass,
                chip=dict(ctx=2 * CTX_HALF + 1, zoom=2 * ZOOM_HALF + 1))
    (out / "data.js").write_text("window.BUNDLE_DATA = " + json.dumps(data, separators=(",", ":"),
                                                                      allow_nan=False) + ";\n")
    shutil.copy(TEMPLATE, out / "index.html")
    logger.info("Wrote %s (%d members; open in a browser)", out / "index.html", len(members))
    return 0


# ---------------------------------------------------------------- apply

def apply(a: argparse.Namespace) -> int:
    f = Path(str(DECISIONS).format(year=a.year))
    parts = [pd.read_csv(p) for p in a.decisions] + ([pd.read_csv(f)] if f.exists() else [])
    D = pd.concat(parts, ignore_index=True)
    D["saved_at"] = pd.to_datetime(D.saved_at, utc=True, format="ISO8601")
    D = (D.sort_values("saved_at").drop_duplicates(["domain", "point_id"], keep="last")
         .sort_values(["domain", "subclass", "point_id"]))
    D["saved_at"] = D.saved_at.dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    if "reason" not in D:                                   # exports before the reason field
        D["reason"] = ""
    D = D[["domain", "class", "subclass", "point_id", "decision", "reason"]
          + [c for c in D.columns if c not in ("domain", "class", "subclass", "point_id", "decision", "reason")]]
    f.parent.mkdir(parents=True, exist_ok=True)
    D.to_csv(f, index=False)
    logger.info("Wrote %s: %d members %s; by subclass:\n%s", f, len(D), D.decision.value_counts().to_dict(),
                D.groupby(["subclass", "decision"]).size().unstack(fill_value=0).to_string())
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--log-level", default="INFO")
    sp = p.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("--classes", nargs="+", default=["npv"])
    b.add_argument("--out", type=Path, default=Path("data/derived/endmembers/bundle_review"))
    b.add_argument("--drone-dir", type=Path, default=Path("data/derived/drone_review"))
    b.add_argument("--insitu", type=Path, default=Path("data/derived/endmembers/insitu_targets_2025_neon.csv"))
    b.add_argument("--first-pass", type=int, default=35, help="Members flagged as the first pass.")
    b.add_argument("--workers", type=int, default=8)
    b.add_argument("--skip-chips", action="store_true")
    ap = sp.add_parser("apply")
    ap.add_argument("decisions", type=Path, nargs="+")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    return build(a) if a.cmd == "build" else apply(a)


if __name__ == "__main__":
    sys.exit(main())
