#!/usr/bin/env python
"""Ingest the 2025 CHESS in-situ ASD spectra (unmixing stage 3b).

Source: Kanaley et al. 2025, ESS-DIVE doi:10.15485/2997555. Three modes:
  cp   contact probe (lamp)      endmember materials: NPV, soil, rock, gravel
  lc   leaf clip (lab)           needles, cones, stems, senescing leaves, flowers
  prx  proximal, sunlit, 8 deg   25 meadow plots (9-20 spectra each) + pure surfaces;
                                 truncated at 2300 nm by the authors (noisy above)

Steps:
  1. Download and unzip the three packages into data/raw/ (skipped if present).
  2. Join the published per-file reflectance (rfl_*/*.csv) to metadata_*.csv.
     Two problems in the published tables are repaired here:
     - The authors' processor globbed `<tag>*.asd`, so tag `X` also swallowed
       `X_lab_*` / `X_rock_*` files and processed them a second time against the
       wrong white reference. Only rows whose tag equals the file's own stem are kept.
     - Some series were saved under a neighbouring tag (the 1112 / 1113 plots as
       `..._1111_000NN`, the 1115 pure surfaces as `..._1115_000NN`). Unmatched
       metadata rows fall back to an unclaimed file with the same date, sampling
       area and file number, but only when exactly one such file exists.
  3. Group consecutive metadata rows with the same tag, sample type, species and
     notes into targets. Within each target, flag replicates with cosine
     similarity < 0.985 to the target median (the authors' threshold), outside
     water bands. Plot replicates are kept regardless (they sample a mixed plot).
  4. Map targets to unmixing classes (rule table below; override with
     --overrides CSV: target_id, class, subclass).
  5. Resample target means to the NEON 2025 bands (Gaussian SRF from
     data/small_reference/neon_aop_2025_wavelengths.csv). Bands the ASD mode does
     not cover come out NaN.

The ASD splice steps at 1000 / 1800 nm are < 0.3% (checked on all spectra), so
no jump correction is applied on top of the authors' processing.

Outputs (data/derived/endmembers/):
  insitu_spectra_2025.parquet       one row per spectrum, 1 nm, with target_id + QC
  insitu_targets_2025.csv           one row per target: metadata, class, n, QC
  insitu_targets_2025_neon.csv      target means on NEON 2025 bands (b001..b426)
"""
from __future__ import annotations

import argparse
import logging
import re
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

logger = logging.getLogger("ingest_insitu")

OBJ = "https://data.ess-dive.lbl.gov/catalog/d1/mn/v2/object/"
PACKAGES = {  # ESS-DIVE object ids, package version of 2026-03-27
    "cp": "ess-dive-76027040b64a71f-20250807T184514756",
    "lc": "ess-dive-42f61811b8d5db6-20250807T184514759",
    "prx": "ess-dive-517ee695b6073c9-20250807T184514766",
}
RAW = Path("data/raw/ESS-DIVE-Spectra-InSitu-2025")
# Exact band centres / FWHM from the AOP store. Not the ESS-DIVE wavelengths_2025.csv:
# it stores um to 3 significant figures, so SWIR centres are rounded to 10 nm
# (errors up to +-5 nm, neighbouring bands sharing a centre).
NEON_WL = Path("data/small_reference/neon_aop_2025_wavelengths.csv")
PCA = Path("data/derived/aop_classifier_pca.csv")
OUT = Path("data/derived/endmembers")
WATER = [(1343, 1449), (1804, 1970)]   # the authors' bad-band windows
COSSIM_MIN = 0.985


# ---------------------------------------------------------------------------
def fetch(raw: Path) -> None:
    raw.mkdir(parents=True, exist_ok=True)
    for mode, oid in PACKAGES.items():
        if (raw / mode / f"metadata_{mode}.csv").exists():
            continue
        z = raw / f"{mode}.zip"
        logger.info("downloading %s", mode)
        urllib.request.urlretrieve(OBJ + oid, z)
        with zipfile.ZipFile(z) as f:
            f.extractall(raw, members=[m for m in f.namelist() if not m.startswith("__MACOSX")])
        z.unlink()


def load_mode(raw: Path, mode: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Metadata rows (targets only) joined to one reflectance row each."""
    r = pd.concat([pd.read_csv(f) for f in sorted((raw / mode / f"rfl_{mode}").glob("*.csv"))],
                  ignore_index=True)
    wl = [c for c in r.columns if c[0].isdigit()]
    x = r.asd_file.str.extract(r"^(.*)_(\d+)\.asd$")
    r = r.assign(stem=x[0], fn=x[1].astype(int))
    n0 = len(r)
    r = r[r.asd_basename == r.stem]            # drop rows from another tag's glob
    if r.duplicated(["stem", "fn"]).any():
        raise SystemExit(f"{mode}: duplicate files remain after the tag filter")
    logger.info("%s: %d reflectance rows, %d kept (others were glob duplicates)", mode, n0, len(r))

    m = pd.read_csv(raw / mode / f"metadata_{mode}.csv")
    m = m[~m.sample_type.isin(["WR", "BR"])].reset_index(drop=True)
    m["meta_row"] = np.arange(len(m))
    j = m.merge(r[["stem", "fn"]].assign(rfl_row=r.index),
                left_on=["asd_basename", "asd_filenumber"], right_on=["stem", "fn"], how="left")

    # fallback for series saved under a neighbouring tag: an unclaimed file with the
    # same date_area prefix and file number. Prefer a stem that prefixes the tag
    # (1115 for 1115_pv), else the nearest earlier site (1111 for 1112 / 1113).
    claimed = set(j.rfl_row.dropna().astype(int))
    pre = lambda s: "_".join(s.split("_")[:2])
    def site(s):
        m_ = re.match(r"^\d{8}_[^_]+_(\d{4})", s)
        return int(m_.group(1)) if m_ else None
    free = r[~r.index.isin(claimed)].assign(pre=lambda d: d.stem.map(pre))
    n_fb = 0
    for i in j.index[j.rfl_row.isna()]:
        bn = j.at[i, "asd_basename"]
        c = free[(free.pre == pre(bn)) & (free.fn == j.at[i, "asd_filenumber"])]
        if len(c) > 1:
            p_ = c[c.stem.map(lambda s: bn.startswith(s + "_"))]
            if len(p_):
                c = p_
            elif site(bn) is not None:
                s_ = c.stem.map(site)
                c = c[s_ == s_[s_ < site(bn)].max()] if (s_ < site(bn)).any() else c.iloc[0:0]
        if len(c) == 1:
            j.at[i, "rfl_row"] = c.index[0]; j.at[i, "stem"] = c.stem.iloc[0]
            free = free.drop(c.index); n_fb += 1
    miss = j.rfl_row.isna()
    logger.info("%s: %d targets spectra, %d matched by name, %d by fallback, %d unmatched",
                mode, len(j), len(j) - miss.sum() - n_fb, n_fb, miss.sum())
    if miss.any():   # not in the published reflectance (author outlier rejection or no file)
        logger.info("  not in published reflectance: %s", j[miss].groupby("asd_basename").asd_filenumber
                    .agg(list).to_dict())
    j = j[~miss].copy()
    j["rfl_row"] = j.rfl_row.astype(int)
    spec = r.loc[j.rfl_row, wl].reset_index(drop=True)
    spec.columns = [int(float(c)) for c in wl]
    j = j.reset_index(drop=True).assign(mode=mode, asd_file=r.loc[j.rfl_row, "asd_file"].values)
    return j, spec


# ---------------------------------------------------------------------------
def classify(row) -> tuple[str, str]:
    """(class, subclass) for one target. 'exclude' = not a library material."""
    st = str(row.sample_type)
    txt = f"{row.species if pd.notna(row.species) else ''} {row.notes if pd.notna(row.notes) else ''}".lower()
    if st in ("bad",) or "bad measurement" in txt:
        return "exclude", "bad"
    if st == "plot":
        return "plot", "plot"
    if st == "flower" or re.search(r"petal|flower|seed head|sepal", txt):
        return "exclude", "flower"
    if st == "PV":
        return "gv", "canopy" if row["mode"] == "prx" else "leaf"
    if st == "soil":
        return "soil", "soil"
    if st == "rock":
        return "soil", "rock_lichen" if "lichen" in txt else "rock"
    if st == "misc":
        return ("soil", "gravel") if "gravel" in txt else ("exclude", "misc")
    if st == "NPV":
        if "lichen" in txt:
            return "npv", "lichen_on_rock" if "rock" in txt else "lichen"
        if "cowpie" in txt:
            return "exclude", "dung"
        if re.search(r"some pv|mixed npv and pv|green underneath|green/|red phase|^ *red", txt):
            return "npv", "mixed_pv"
        if re.search(r"wood|bark|branch|stem|cone|needle|snag", txt):
            return "npv", "wood"
        return "npv", "litter"
    return "exclude", st


def targets(meta: pd.DataFrame) -> pd.Series:
    key = meta[["mode", "asd_basename", "sample_type", "species", "notes", "site_number"]] \
        .astype(str).fillna("").agg("|".join, axis=1)
    # plots: one target per site visit (notes vary per replicate)
    is_plot = meta.sample_type == "plot"
    key[is_plot] = meta.loc[is_plot, ["mode", "date", "site_number"]].astype(str) \
        .agg("|".join, axis=1)
    return (key != key.shift()).cumsum().map(lambda i: f"T{i:04d}")


def srf_matrix(asd_wl: np.ndarray, centers: np.ndarray, fwhm: np.ndarray) -> np.ndarray:
    sd = fwhm / (2 * np.sqrt(2 * np.log(2)))
    w = np.exp(-0.5 * ((asd_wl[None, :] - centers[:, None]) / sd[:, None]) ** 2)
    # a band is valid only if the ASD range covers +-1.5 FWHM of it
    ok = (centers - 1.5 * fwhm >= asd_wl.min()) & (centers + 1.5 * fwhm <= asd_wl.max())
    w[~ok] = np.nan
    return w / w.sum(1, keepdims=True)


# ---------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, default=RAW)
    ap.add_argument("--out-dir", type=Path, default=OUT)
    ap.add_argument("--overrides", type=Path, default=Path("data/small_reference/insitu_class_overrides.csv"))
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)-7s %(message)s", datefmt="%H:%M:%S")

    fetch(a.raw)
    metas, specs = zip(*(load_mode(a.raw, m) for m in PACKAGES))
    meta = pd.concat(metas, ignore_index=True)
    spec = pd.concat(specs, ignore_index=True)          # prx columns stop at 2300 -> NaN beyond
    wl = np.array(spec.columns, dtype=float)
    meta["target_id"] = targets(meta)

    # replicate QC: cosine similarity to the target median, outside water bands
    good = np.ones(wl.size, bool)
    for lo, hi in WATER:
        good &= ~((wl >= lo) & (wl <= hi))
    S = spec.values
    meta["cossim"] = np.nan
    for t, idx in meta.groupby("target_id").groups.items():
        X = S[idx][:, good]
        col = ~np.isnan(X).any(0)
        X = X[:, col]
        med = np.median(X, 0)
        meta.loc[idx, "cossim"] = X @ med / (np.linalg.norm(X, axis=1) * np.linalg.norm(med))
    # plot replicates sample different parts of a mixed 1 x 1 m plot on purpose,
    # so the test applies to endmember targets only; cossim is kept for both
    meta["qc_ok"] = (meta.cossim >= COSSIM_MIN) | (meta.sample_type == "plot")

    # targets
    first = meta.groupby("target_id").first()
    cls = first.apply(classify, axis=1, result_type="expand")
    cls.columns = ["class", "subclass"]
    T = first[["mode", "date", "sampling_area", "site_number", "sample_type", "species",
               "notes", "asd_basename"]].join(cls)
    T["n_spectra"] = meta.groupby("target_id").size()
    T["n_used"] = meta[meta.qc_ok].groupby("target_id").size().reindex(T.index).fillna(0).astype(int)
    T["class_source"] = "rule"
    if a.overrides.exists():
        ov = pd.read_csv(a.overrides).set_index("target_id")
        hit = T.index.intersection(ov.index)
        T.loc[hit, ["class", "subclass"]] = ov.loc[hit, ["class", "subclass"]].values
        T.loc[hit, "class_source"] = "override"
        logger.info("applied %d class overrides", len(hit))

    # target means (QC-passing replicates; all of them if none pass) -> NEON bands
    means = []
    for t in T.index:
        idx = meta.index[(meta.target_id == t) & meta.qc_ok]
        if len(idx) == 0:
            idx = meta.index[meta.target_id == t]
        means.append(np.nanmean(S[idx], 0) if len(idx) > 1 else S[idx[0]])
    M = np.vstack(means)
    nw = pd.read_csv(NEON_WL)
    c_nm, f_nm = nw.wavelength_nm.values, nw.fwhm_nm.values
    W = srf_matrix(wl, c_nm, f_nm)
    R = np.where(np.isnan(M), 0, M) @ np.nan_to_num(W).T
    cover = (~np.isnan(M)).astype(float) @ np.nan_to_num(W).T   # weight on measured wavelengths
    R[(cover < 0.99) | np.isnan(W).any(1)[None, :]] = np.nan
    bands = [f"b{int(b):03d}" for b in nw.band_number]
    neon = pd.DataFrame(R, index=T.index, columns=bands)
    if PCA.exists():
        keep = set(pd.read_csv(PCA).band_number.astype(int))
        logger.info("NEON bands: %d total, %d in the classifier set; %d classifier bands lack "
                    "prx coverage (> 2300 nm)", len(bands), len(keep),
                    int(sum(int(b[1:]) in keep and c > 2300 for b, c in zip(bands, c_nm))))

    a.out_dir.mkdir(parents=True, exist_ok=True)
    pd.concat([meta.drop(columns=["stem", "fn", "rfl_row", "geometry"], errors="ignore"),
               spec.add_prefix("w")], axis=1).to_parquet(a.out_dir / "insitu_spectra_2025.parquet")
    T.to_csv(a.out_dir / "insitu_targets_2025.csv")
    T[["mode", "class", "subclass"]].join(neon).to_csv(a.out_dir / "insitu_targets_2025_neon.csv",
                                                     float_format="%.5f")
    logger.info("%d spectra, %d targets; %d replicates fail QC", len(meta), len(T), (~meta.qc_ok).sum())
    print(T.groupby(["mode", "class", "subclass"]).agg(targets=("n_spectra", "size"),
                                                        spectra=("n_used", "sum")).to_string())


if __name__ == "__main__":
    main()
