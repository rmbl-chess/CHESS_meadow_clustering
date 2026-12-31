"""class_features.py — unmixing / SMR features for the I1 classifier feature-set benchmark.

Reads data/derived/experiments/I1/{train_spectra_raw,paired_spectra}.csv (from code/joint/30_feature_set_export.R)
and writes, for the training sites and the CRBU paired points (2018 / gain and 2025):

  bundle_*  round-1 bundle NNLS fractions (gv, dryland, npv, soil, shade, rmse); dryland member always
            allowed, canopy members where CHM >= 2 m (training: site CHM; points: tree families)
  svd_*     unit-sum SVD fractions on the local apex EMs (E12) and their RMS misfit
  smrP_*    PCs of the SMR residual (x - F E, masked bands), fit on the 2025 meadow training rows
  smrL_*    the same, fit on the E12 landscape sample (2025, all domains)
  smrnP_*   PCs of the brightness-normalized residual ((x - F E) / ||x||), training fit
  idx_*     ndvi, ndwi, pri, red_edge_slope, cai, ndli (as code/joint/02) + linear CAI / clay depths

Usage: python code/python/experiments/class_features.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from unmix_scorecard import EM, Unmixer, feature_matrix, svd_invert  # noqa: E402
from prune_endmember_candidates import LIB_RANGE, band_mask  # noqa: E402

D = Path("data/derived/experiments/I1")
K = 30
TREE = {"conifer", "deciduous_tree"}


def indices(X: np.ndarray, wl: np.ndarray) -> pd.DataFrame:
    b = lambda w: X[:, int(np.argmin(abs(wl - w)))]  # noqa: E731
    w_at = lambda w: wl[int(np.argmin(abs(wl - w)))]  # noqa: E731
    with np.errstate(divide="ignore", invalid="ignore"):
        out = {
            "ndvi": (b(860) - b(660)) / (b(860) + b(660)),
            "ndwi": (b(860) - b(1240)) / (b(860) + b(1240)),
            "pri": (b(531) - b(570)) / (b(531) + b(570)),
            "red_edge_slope": (b(750) - b(700)) / (w_at(750) - w_at(700)),
            "cai": 0.5 * (b(2000) + b(2200)) - b(2100),
            "ndli": (np.log(1 / b(1754)) - np.log(1 / b(1680))) / (np.log(1 / b(1754)) + np.log(1 / b(1680))),
        }
    F = np.nan_to_num(X) @ feature_matrix(wl).T
    out["cai_depth"], out["clay_depth"] = F[:, 0], F[:, 1]
    return pd.DataFrame({f"idx_{k}": v for k, v in out.items()})


def pca_fit(R: np.ndarray, k: int = K):
    mu = R.mean(0)
    _, _, Vt = np.linalg.svd(R - mu, full_matrices=False)
    return mu, Vt[:k].T


def main() -> int:
    wl = pd.read_csv(EM / "endmember_spectra_2025_wavelengths.csv").wavelength_nm.to_numpy()
    nb = len(wl)
    g = pd.read_csv(EM / "endmember_gain_CRBU_2018.csv").sort_values("band_number").gain.to_numpy(float)
    T = pd.read_csv(D / "train_spectra_raw.csv")    # reflectance site means (30), not the L2 means
    P = pd.read_csv(D / "paired_spectra.csv")
    Xt = T[[f"rfl_band_{i + 1}" for i in range(nb)]].to_numpy(float)
    Xt[T.Year.eq(2018).to_numpy()] /= g                 # same 2018 correction as the unmixing
    # year_effect_paired.rds holds L2-normalized spectra; reflectance comes from the v2 parquet
    V = pd.read_parquet("data/derived/year_effect_v2/year_effect_v2_spectra.parquet",
                        columns=["point_id", "year"] + [f"rfl_band_{i + 1}" for i in range(nb)])
    bands = [f"rfl_band_{i + 1}" for i in range(nb)]
    by = {y: V[V.year.eq(y)].drop_duplicates("point_id").set_index("point_id")[bands] for y in (2018, 2025)}
    X18 = by[2018].reindex(P.point_id).to_numpy(float) / g
    X25 = by[2025].reindex(P.point_id).to_numpy(float)
    print(f"paired reflectance: {np.isfinite(X18).all(1).sum()} / {np.isfinite(X25).all(1).sum()} complete")

    U = Unmixer(pd.read_csv(EM / "endmember_library_2025.csv", low_memory=False), wl, 100.0, False)
    L = pd.read_csv("data/derived/experiments/E12/svd_local_ems_2025.csv")
    bc = [f"b{i + 1:03d}" for i in range(nb)]
    E = L[L.draw.eq("all")].set_index("em").loc[list("SVD"), bc].to_numpy(float)
    mask = band_mask(wl, LIB_RANGE) & np.isfinite(E).all(0) & np.isfinite(Xt).all(0)
    print(f"SVD mask: {mask.sum()} bands")

    def smr(X):
        F, rms = svd_invert(E, np.nan_to_num(X), mask)
        R = X[:, mask] - F @ E[:, mask]
        return F, rms, R, R / np.linalg.norm(X[:, mask], axis=1, keepdims=True)

    sets = {}
    tree_pts = P.family_map.isin(TREE).to_numpy()
    for name, X, dom, chm in (
        ("train", Xt, T.domain.to_numpy(), T.canopy_height_m.to_numpy(float)),
        ("p18", X18, np.full(len(P), "CRBU"), np.where(tree_pts, 10.0, 0.0)),
        ("p25", X25, np.full(len(P), "CRBU"), np.where(tree_pts, 10.0, 0.0)),
    ):
        B = U.run(X, dom, chm, np.ones(len(X), bool)).add_prefix("bundle_")
        F, rms, R, Rn = smr(X)
        S = pd.DataFrame(F, columns=["svd_S", "svd_V", "svd_D"]).assign(svd_rms=rms)
        sets[name] = dict(B=B, S=S, R=R, Rn=Rn, I=indices(X, wl))
        print(f"{name}: {len(X)} rows; bundle NaN {B.bundle_gv.isna().sum()}; "
              f"SVD rms median {np.median(rms):.4f}")

    fit_rows = ((T.Year == 2025) & (T.class_type == "meadow")).to_numpy()
    fits = {"smrP": pca_fit(sets["train"]["R"][fit_rows]), "smrnP": pca_fit(sets["train"]["Rn"][fit_rows])}
    cols = ["domain"] + bc
    Ls = pd.read_parquet("data/derived/experiments/E12/svd_sample_2025.parquet", columns=cols)
    Ls = Ls.sample(n=min(30000, len(Ls)), random_state=1)
    XL = Ls[bc].to_numpy(float)
    XL = XL[np.isfinite(XL[:, mask]).all(1) & (XL[:, mask].max(1) < 1.5)]
    fits["smrL"] = pca_fit(smr(XL)[2])
    print(f"landscape residual fit: {len(XL)} pixels")

    for name, s in sets.items():
        parts = [s["B"], s["S"], s["I"]]
        for key, (mu, W) in fits.items():
            R = s["Rn"] if key == "smrnP" else s["R"]
            parts.append(pd.DataFrame((R - mu) @ W, columns=[f"{key}_{j + 1:02d}" for j in range(K)]))
        out = pd.concat(parts, axis=1)
        meta = T.iloc[:, :9] if name == "train" else P[["pid"]]
        pd.concat([meta.reset_index(drop=True), out], axis=1).to_csv(D / f"features_{name}.csv", index=False)
    print(f"Wrote {D}/features_{{train,p18,p25}}.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
