#!/usr/bin/env python
"""
refresh_crown_candidates.py — redo the stage-1 `wood_crown` candidates with the
drone-delineated dead crowns shifted into the AOP frame (docs/unmixing_plan.md,
"Dead crowns"), and swap them into the stage-4 review table without re-running
stages 1-4b for every other candidate (which would renumber point_ids and void
the cluster and bundle reviews).

The crown polygons were digitized on the drone mosaics, which sit 1.3-2.3 m off
the AOP grid; stage 1 used them unshifted. The shift per crown is in
data/small_reference/dead_crowns_2025.csv (drone -> AOP offset of its site).

  candidates  stage-1 code (`_tile_candidates`, crown branch only) on the tiles
              the shifted crowns touch: sunlit, NDVI <= 0.4, CHM >= 2, pixel
              centre inside a crown. Adds crown_site / crown_fid / crown_species
              and crown_cover (largest share of the pixel inside one crown).
              New point_ids from --id-base, so they never collide.
  spectra     extract_endmember_spectra.py on just these points (local reads).
  flags       the 4a tests (negative reflectance, outlier vs the new pool,
              in-situ and continuum-removed matches -> auto_keep). No cluster
              review: review_keep = auto_keep & crown_cover >= --min-cover, the
              crown polygon being the evidence (keep_basis crown_aop_frame).
              Crowns at the locked test sites (benchmark_site_split.csv) never
              enter the library (keep_basis locked_test_crown).
  swap        old wood_crown rows stay in the review table with review_keep
              False and keep_basis superseded_crown_frame; new rows and their
              spectra are appended. Backups of both files go to --work/backup
              the first time. Rerunning replaces the rows it added before.

Then rebuild the library (build_endmember_library.py) and its dependants.

  python code/python/refresh_crown_candidates.py
"""

from __future__ import annotations

import argparse
import json
import logging
import shutil
import sqlite3
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import shapely

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prune_endmember_candidates as PR  # noqa: E402
import select_endmember_candidates as S1  # noqa: E402

logger = logging.getLogger("refresh_crown_candidates")

CROWN_DIR = Path("/Users/ian/Library/CloudStorage/GoogleDrive-ibreckhe@gmail.com/My Drive/"
                 "BreckheimerLab2025/Projects/CHESS/Data/tree_mortality/Json_Files")
TILE = S1.TILE


def load_crowns(crown_dir: Path, table: Path) -> pd.DataFrame:
    """Every crown, shifted into the AOP frame (ogr2ogr: no Python OGR / PROJ needed)."""
    t = pd.read_csv(table).set_index(["site", "fid"])
    rows = []
    for f in sorted(crown_dir.glob("*_Crowns.shp")):
        site = f.name.replace("_Crowns.shp", "")
        gj = subprocess.run(["ogr2ogr", "-f", "GeoJSON", "/vsistdout/", str(f), "-dim", "XY"],
                            check=True, capture_output=True, text=True).stdout
        for fid, ft in enumerate(json.loads(gj)["features"]):
            r = t.loc[(site, fid)]
            g = shapely.make_valid(shapely.geometry.shape(ft["geometry"]))
            rows.append(dict(site=site, fid=fid, domain=r.domain, species=r.species,
                             geom=shapely.affinity.translate(g, r.shift_e, r.shift_n)))
    C = pd.DataFrame(rows)
    logger.info("%d crowns from %d sites, shifted into the AOP frame", len(C), C.site.nunique())
    return C


def tiles_for(geoms) -> list[tuple[int, int]]:
    out = set()
    for g in geoms:
        x0, y0, x1, y1 = g.bounds
        for E in range(int(x0 // TILE) * TILE, int(x1 // TILE) * TILE + 1, TILE):
            for N in range(int(y0 // TILE) * TILE, int(y1 // TILE) * TILE + 1, TILE):
                out.add((E, N))
    return sorted(out)


def candidates(C: pd.DataFrame, dom: str, a) -> pd.DataFrame:
    g = C[C.domain == dom]
    ns = argparse.Namespace(spacing=1, per_tile=10_000, _crowns=list(g.geom))
    rules, S1.RULES = S1.RULES, {}            # crown branch only
    try:
        with S1.rasterio.Env(**S1.GDAL_ENV), ThreadPoolExecutor(a.workers) as ex:
            parts = list(ex.map(lambda t: S1.tile_candidates(dom, a.year, *t, ns, []),
                                tiles_for(g.geom)))
    finally:
        S1.RULES = rules
    df = pd.concat([p for p in parts if len(p) and "_failed" not in p], ignore_index=True)
    df = df[df.source == "crown"].reset_index(drop=True)
    tree = shapely.STRtree(list(g.geom))
    cov, who = [], []
    for x, y in zip(df.x_utm, df.y_utm):
        px = shapely.box(x - 0.5, y - 0.5, x + 0.5, y + 0.5)
        hits = tree.query(px, predicate="intersects")
        areas = [g.geom.iloc[i].intersection(px).area for i in hits]
        k = int(np.argmax(areas)) if len(areas) else None
        cov.append(max(areas) if areas else 0.0)
        who.append(g.iloc[hits[k]] if k is not None else None)
    df["crown_cover"] = np.round(cov, 3)
    df["crown_site"] = [w.site if w is not None else None for w in who]
    df["crown_fid"] = [int(w.fid) if w is not None else -1 for w in who]
    df["crown_species"] = [w.species if w is not None else None for w in who]
    df = df.rename(columns={"class_": "class"})
    df.insert(0, "point_id", np.arange(a.id_base, a.id_base + len(df)))
    df.insert(1, "domain", dom)
    df.insert(2, "year", a.year)
    df["rule_version"] = S1.RULE_VERSION + "+crown_aop_frame"
    logger.info("%s: %d crown pixels in %d tiles (cover >= %.2f: %d)", dom, len(df),
                df.tile.nunique(), a.min_cover, int((df.crown_cover >= a.min_cover).sum()))
    return df


def write_points_gpkg(df: pd.DataFrame, path: Path) -> None:
    """Minimal GeoPackage for extract_endmember_spectra.read_candidates (attributes only)."""
    path.unlink(missing_ok=True)
    con = sqlite3.connect(path)
    con.execute("CREATE TABLE gpkg_contents (table_name TEXT PRIMARY KEY, data_type TEXT)")
    con.execute("INSERT INTO gpkg_contents VALUES ('candidates', 'features')")
    df.to_sql("candidates", con, index=False)
    con.commit()
    con.close()


def flags(df: pd.DataFrame, a, wl: np.ndarray) -> pd.DataFrame:
    """Stage-4a tests (prune_endmember_candidates.run), for the new crown pool."""
    tmeta, T_full, T_cr = PR.load_insitu(a.insitu, wl)
    cols1 = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    out = []
    for _, d in df.groupby("domain"):
        d = d.reset_index(drop=True)
        R_all = d[cols1].to_numpy(np.float32)
        good = ~PR.fill_bands(R_all)
        m_lib = PR.band_mask(wl, PR.LIB_RANGE) & good
        m_ins = PR.band_mask(wl, (PR.LIB_RANGE[0], PR.INSITU_MAX)) & good
        R = R_all[:, m_lib]
        d["qc_neg"] = (R < -0.005).mean(1) > 0.05
        d["sa_median"] = PR.angles_deg(R, np.nanmedian(R, axis=0, keepdims=True))[:, 0]
        d["outlier"] = PR.mad_flag(d["sa_median"]).astype(bool)
        d["impure"] = False                                  # wood_crown is exempt in 4a
        ins = PR.insitu_match(R_all[:, m_ins], d["subclass"], tmeta, T_full[:, m_ins])
        D = PR.absorption_depth(R_all, wl, PR.INSITU_CR)
        cr = PR.insitu_match(np.nan_to_num(D, nan=1.0), d["subclass"], tmeta, T_cr, prefix="cr")
        d = pd.concat([d, ins, cr], axis=1)
        full_bad = d["conflict"].copy()
        cr_bad = ~d["cr_family"].isin(PR.EXPECTED["wood_crown"])
        d["conflict"] = full_bad & cr_bad
        d["insitu_ambiguous"] = full_bad.ne(cr_bad)
        d["auto_keep"] = ~(d.qc_neg | d.outlier | d.impure | d.conflict)
        out.append(d)
    d = pd.concat(out, ignore_index=True)
    d["cluster"], d["cluster_dist"], d["exemplar_rank"] = -1, np.nan, np.nan
    d["review_decision"] = np.where(d.auto_keep & (d.crown_cover >= a.min_cover), "accept", "reject")
    d["review_relabel"] = None
    d["review_note"] = "crown_cover " + d.crown_cover.astype(str)
    d["review_reviewer"] = "auto"
    d["review_keep"] = d.review_decision.eq("accept")
    d["keep_basis"] = np.where(d.review_keep, "crown_aop_frame", "")
    return d


def lock_test_crowns(rv: pd.DataFrame, C: pd.DataFrame, test: set) -> pd.DataFrame:
    """Any kept candidate whose pixel touches a test-site dead crown leaves the library."""
    T = C[C.site.isin(test)]
    tree = shapely.STRtree(list(T.geom))
    k = rv.review_keep.fillna(False).astype(bool)
    px = shapely.box(rv.x_utm[k] - 0.5, rv.y_utm[k] - 0.5, rv.x_utm[k] + 0.5, rv.y_utm[k] + 0.5)
    hit = np.array([len(tree.query(b, predicate="intersects")) > 0 for b in px], bool)
    idx = rv.index[k][hit]
    rv.loc[idx, "review_keep"] = False
    rv.loc[idx, "keep_basis"] = "locked_test_crown"
    logger.info("%d other kept candidates touch a test-site crown: dropped (%s)", len(idx),
                rv.loc[idx].groupby("subclass").size().to_dict())
    return rv


def swap(new: pd.DataFrame, a, cols_spec: list[str], C: pd.DataFrame, test: set) -> None:
    d = a.dir
    rv_path = d / f"endmember_review_{a.year}.parquet"
    bk = a.work / "backup"
    if not bk.exists():
        bk.mkdir(parents=True)
        shutil.copy2(rv_path, bk / rv_path.name)
        for dom in new.domain.unique():
            p = d / f"endmember_spectra_{dom}_{a.year}.parquet"
            shutil.copy2(p, bk / p.name)
        logger.info("backed up the review table and spectra to %s", bk)
    rv = pd.read_parquet(rv_path)
    rv = rv[~((rv.point_id >= a.id_base) & rv.subclass.eq("wood_crown"))]     # previous refresh
    old = rv.subclass.eq("wood_crown")
    rv.loc[old, "review_keep"] = False
    rv.loc[old, "keep_basis"] = "superseded_crown_frame"
    add = new.drop(columns=[c for c in new.columns if c.startswith(("rfl1_", "rfl3_"))])
    rv = pd.concat([rv, add[[c for c in add.columns if c in rv.columns or c.startswith("crown_")]]],
                   ignore_index=True)
    rv = lock_test_crowns(rv, C, test)
    rv.to_parquet(rv_path, index=False)
    logger.info("review table: %d old wood_crown superseded; %d new (%d review_keep)", int(old.sum()),
                len(add), int(add.review_keep.sum()))
    for dom, g in new.groupby("domain"):
        p = d / f"endmember_spectra_{dom}_{a.year}.parquet"
        s = pd.read_parquet(p)
        s = s[~((s.point_id >= a.id_base) & s.subclass.eq("wood_crown"))]
        s = pd.concat([s, g[[c for c in s.columns if c in g.columns]]], ignore_index=True)
        s.to_parquet(p, index=False)
        logger.info("%s: spectra +%d", p.name, len(g))


def run(a: argparse.Namespace) -> int:
    a.work.mkdir(parents=True, exist_ok=True)
    C = load_crowns(a.crown_dir, a.crown_table)
    gp = []
    for dom in a.domains:
        if not (C.domain == dom).any():
            continue
        df = candidates(C, dom, a)
        write_points_gpkg(df, a.work / f"endmember_candidates_{dom}_{a.year}.gpkg")
        gp.append(dom)
    if not a.skip_extract:
        subprocess.run([sys.executable, str(Path(__file__).with_name("extract_endmember_spectra.py")),
                        "--domains", *gp, "--year", str(a.year), "--in-dir", str(a.work),
                        "--out-dir", str(a.work), "--workers", str(a.workers)], check=True)
    wl = pd.read_csv(a.dir / f"endmember_spectra_{a.year}_wavelengths.csv")["wavelength_nm"].to_numpy()
    cols1 = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    new = pd.concat([pd.read_parquet(a.work / f"endmember_spectra_{d}_{a.year}.parquet") for d in gp],
                    ignore_index=True)
    new = flags(new, a, wl)
    # crowns at the locked test sites score objective 3; they must not become endmembers
    test = set(pd.read_csv(a.site_split).query("split == 'test'").site)
    lock = new.crown_site.isin(test)
    new.loc[lock, "review_keep"] = False
    new.loc[lock, "keep_basis"] = "locked_test_crown"
    logger.info("%d pixels from crowns at locked test sites kept out of the library", int(lock.sum()))
    summary = new.groupby(["domain", "crown_species"]).agg(
        pixels=("point_id", "size"), crowns=("crown_fid", "nunique"),
        auto_keep=("auto_keep", "sum"), test=("keep_basis", lambda v: v.eq("locked_test_crown").sum()),
        keep=("review_keep", "sum")).reset_index()
    logger.info("new wood_crown candidates:\n%s", summary.to_string(index=False))
    if a.dry_run:
        logger.info("--dry-run: review table and spectra unchanged")
        return 0
    swap(new, a, cols1, C, test)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--domains", nargs="+", default=["ALMO", "CRBU", "UPTA"])
    p.add_argument("--dir", type=Path, default=Path("data/derived/endmembers"))
    p.add_argument("--work", type=Path, default=Path("data/derived/endmembers/crown_refresh"))
    p.add_argument("--crown-dir", type=Path, default=CROWN_DIR)
    p.add_argument("--crown-table", type=Path, default=Path("data/small_reference/dead_crowns_2025.csv"))
    p.add_argument("--site-split", type=Path, default=Path("data/small_reference/benchmark_site_split.csv"))
    p.add_argument("--insitu", type=Path, default=Path("data/derived/endmembers/insitu_targets_2025_neon.csv"))
    p.add_argument("--min-cover", type=float, default=0.75, help="Pixel share inside one crown to keep.")
    p.add_argument("--id-base", type=int, default=900_001, help="First new point_id (per domain).")
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--skip-extract", action="store_true", help="Reuse spectra already in --work.")
    p.add_argument("--dry-run", action="store_true", help="Stop before changing the review table.")
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
