#!/usr/bin/env python
"""
mosaic_aop_products.py — assemble the staged 1 km tiles written by
generate_aop_products.py into the shared single-file COG per
(product, domain, year), and upload it next to product_metadata.json.

  <dest>/tiles/<product>_<ver>/<D>/<Y>/*.tif  ->  <dest>/<product>_<ver>/<D>_<Y>_<product>_<ver>.tif

The tiles are read over HTTPS (public bucket) through a VRT, so only the
output COG touches the Hub disk (--tmp-dir); it is uploaded (multipart) and
deleted. If the estimated output does not fit in --tmp-dir, or with
--per-band, each band is written as its own COG instead
(<D>_<Y>_<product>_<ver>_<band>.tif) so peak disk is one band.

COG settings: BAND interleave, ZSTD, 512 blocks, BIGTIFF, internal
overviews (AVERAGE; NEAREST for qa, whose line_idx / sunlit are
categorical). Band names and scale/offset carry through from the tiles.

Hub usage (repo root):
  python code/python/mosaic_aop_products.py --year 2025 --domains CRBU
  # add --delete-tiles once the COGs are checked

Required: gdal_translate / gdalbuildvrt on PATH, boto3, rasterio
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import rasterio

sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_acquisition_covariates import GDAL_ENV  # noqa: E402
from generate_aop_products import Dest, tile_dir  # noqa: E402

logger = logging.getLogger("mosaic_aop_products")
OVERVIEW_RESAMPLING = {"qa": "NEAREST"}


def listing(dest: Dest, rel_dir: str) -> dict[str, int]:
    """tile name -> size in bytes."""
    if not dest.s3:
        d = dest.root / rel_dir
        return {p.name: p.stat().st_size for p in d.glob("*.tif")} if d.exists() else {}
    out = {}
    pag = dest.client.get_paginator("list_objects_v2")
    for page in pag.paginate(Bucket=dest.bucket, Prefix=dest.key(rel_dir) + "/"):
        for o in page.get("Contents", []):
            if o["Key"].endswith(".tif"):
                out[o["Key"].rsplit("/", 1)[-1]] = o["Size"]
    return out


def gdal_env() -> dict:
    return {**os.environ, **{k: str(v) for k, v in GDAL_ENV.items()},
            "GDAL_CACHEMAX": "2048", "VSI_CACHE": "TRUE"}


def build_vrt(dest: Dest, rel_dir: str, names: list[str], vrt: Path) -> list[str]:
    lst = vrt.with_suffix(".txt")
    lst.write_text("\n".join(dest.url(f"{rel_dir}/{n}") for n in names))
    res = subprocess.run(["gdalbuildvrt", "-overwrite", "-input_file_list", str(lst), str(vrt)],
                         capture_output=True, text=True, env=gdal_env())
    if res.returncode != 0:
        raise RuntimeError(f"gdalbuildvrt: {res.stderr.strip()}")
    # copy band names / scale / offset from the first tile (gdalbuildvrt may drop them)
    with rasterio.open(dest.url(f"{rel_dir}/{names[0]}")) as src:
        descr, scales, offsets = src.descriptions, src.scales, src.offsets
    tree = ET.parse(vrt)
    for band, de, sc, of in zip(tree.getroot().findall("VRTRasterBand"), descr, scales, offsets):
        for tag, val in (("Description", de), ("Offset", repr(of)), ("Scale", repr(sc))):
            if tag != "Description" and sc == 1 and of == 0:
                continue
            el = band.find(tag)
            if el is None:
                el = ET.SubElement(band, tag)
            el.text = str(val)
    tree.write(vrt)
    return [d or f"b{i + 1}" for i, d in enumerate(descr)]


def translate(vrt: Path, out: Path, resampling: str, bands: list[int] | None) -> None:
    cmd = ["gdal_translate", str(vrt), str(out), "-of", "COG",
           "-co", "INTERLEAVE=BAND", "-co", "COMPRESS=ZSTD", "-co", "LEVEL=9",
           "-co", "PREDICTOR=YES", "-co", "BLOCKSIZE=512", "-co", "BIGTIFF=YES",
           "-co", "OVERVIEWS=IGNORE_EXISTING", "-co", f"OVERVIEW_RESAMPLING={resampling}",
           "-co", "NUM_THREADS=ALL_CPUS", "--config", "GDAL_NUM_THREADS", "ALL_CPUS"]
    for b in bands or []:
        cmd += ["-b", str(b)]
    t0 = time.time()
    res = subprocess.run(cmd, capture_output=True, text=True, env=gdal_env())
    if res.returncode != 0:
        raise RuntimeError(f"gdal_translate: {res.stderr.strip()[-2000:]}")
    logger.info("  %s %.1f GB in %.1f min", out.name, out.stat().st_size / 1e9,
                (time.time() - t0) / 60)


def run(a: argparse.Namespace) -> int:
    dest = Dest(a.dest)
    dest.check_write()
    tmp = Path(a.tmp_dir); tmp.mkdir(parents=True, exist_ok=True)
    rc = 0
    for prod in a.products:
        pdir = f"{prod}_{a.version}"
        spec = {"dir": pdir}
        for dom in a.domains:
            rel = tile_dir(spec, dom, a.year)
            tiles = listing(dest, rel)
            if not tiles:
                logger.warning("%s %s %d: no staged tiles under %s", prod, dom, a.year, rel)
                continue
            stem = f"{dom}_{a.year}_{prod}_{a.version}"
            done = set() if a.overwrite else set(listing(dest, pdir))
            if f"{stem}.tif" in done:
                logger.info("%s exists at destination; skipping (--overwrite to redo)", stem)
                continue
            need = 1.4 * sum(tiles.values())                # tiles + overviews + slack
            free = shutil.disk_usage(tmp).free
            per_band = (a.per_band == "yes" or (a.per_band == "auto" and need > 0.9 * free)
                        # an interrupted per-band run resumes with the bands not yet uploaded
                        or any(n.startswith(f"{stem}_") for n in done))
            logger.info("%s: %d tiles, ~%.1f GB est., %.1f GB free -> %s", stem, len(tiles),
                        need / 1e9, free / 1e9, "per-band COGs" if per_band else "one COG")
            try:
                vrt = tmp / f"{stem}.vrt"
                names = build_vrt(dest, rel, sorted(tiles), vrt)
                rs = OVERVIEW_RESAMPLING.get(prod, "AVERAGE")
                jobs = ([(tmp / f"{stem}_{n}.tif", [i + 1]) for i, n in enumerate(names)]
                        if per_band else [(tmp / f"{stem}.tif", None)])
                jobs = [j for j in jobs if j[0].name not in done]
                for out, bands in jobs:
                    translate(vrt, out, rs, bands)
                    dest.put(out, f"{pdir}/{out.name}", "image/tiff")
                    logger.info("  uploaded %s", dest.url(f"{pdir}/{out.name}"))
                    out.unlink()
                if a.delete_tiles and dest.s3:
                    keys = [{"Key": dest.key(f"{rel}/{n}")} for n in tiles]
                    keys += [{"Key": dest.key(f"{rel}/{n}")}            # .empty markers
                             for n in dest.existing(rel) if n.endswith(".empty")]
                    for i in range(0, len(keys), 1000):
                        dest.client.delete_objects(Bucket=dest.bucket,
                                                   Delete={"Objects": keys[i:i + 1000]})
                    logger.info("  deleted %d staged tiles", len(keys))
            except Exception as e:                                # noqa: BLE001
                logger.error("%s failed: %s", stem, e)
                rc = 1
            finally:
                for f in tmp.glob(f"{stem}*"):
                    f.unlink(missing_ok=True)
    return rc


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--domains", nargs="+", default=["CRBU"])
    p.add_argument("--products", nargs="+", default=["pca", "indices", "uncertainty", "qa"],
                   choices=["pca", "indices", "uncertainty", "qa"])
    p.add_argument("--dest", default="s3://rmbl-chess-data/AOP/spectrometer/derived")
    p.add_argument("--version", default="v1")
    p.add_argument("--tmp-dir", default="/tmp/aop_mosaic")
    p.add_argument("--per-band", choices=["auto", "yes", "no"], default="auto")
    p.add_argument("--delete-tiles", action="store_true",
                   help="delete the staged tiles after a successful upload (S3 only)")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--log-level", default="INFO")
    return p


def main() -> int:
    a = build_parser().parse_args()
    logging.basicConfig(level=a.log_level, format="%(asctime)s  %(levelname)-7s  %(message)s",
                        datefmt="%H:%M:%S")
    # botocore at DEBUG logs signed requests, including temporary credentials
    for noisy in ("botocore", "boto3", "s3transfer", "urllib3"):
        logging.getLogger(noisy).setLevel(max(logging.INFO, logging.getLogger().level))
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
