#!/usr/bin/env python
"""
check_linked_year_gain.py — reconciles the stage-4d linked-pair 2018/2025 gain with the
year-effect v2 pairs (docs/unmixing_plan.md, "Year-effect reconciliation"): same tilt in
reflectance and L2 units, gain vs additive vs affine forms, and the gain on vegetation by
HLS LAI change at acquisition. Reads the linked review/spectra (run link with --no-gain
first: it expects RAW 2018 spectra) and data/derived/year_effect_v2/. Prints only.

  python code/python/check_linked_year_gain.py
"""
import numpy as np, pandas as pd
v2 = "data/derived/year_effect_v2/"; em = "data/derived/endmembers/"
wl = pd.read_csv(v2 + "year_effect_v2_spectra_wavelengths.csv").wavelength_nm.to_numpy()
nb = len(wl)
D = pd.read_parquet(v2 + "year_effect_v2_spectra.parquet")
meta = ["point_id", "year", "point_type", "family", "purpose", "ndvi", "sd3_mean", "x_utm", "y_utm"]
c1 = [f"rfl_band_{i+1}" for i in range(nb)]; c9 = [f"rfl9_band_{i+1}" for i in range(nb)]
a, b = D[D.year == 2018].set_index("point_id"), D[D.year == 2025].set_index("point_id")
ids = a.index.intersection(b.index); a, b = a.loc[ids], b.loc[ids]
bare = ((a.point_type == "non_vegetated") & (a.ndvi < 0.2) & (b.ndvi < 0.2)).to_numpy()
print("v2 paired", len(ids), "bare (non_veg, NDVI<0.2 both)", bare.sum(), "family bare:", (a.family == "bare").sum())
def clean(X):
    X = X.astype(float); X[(X < -0.005) | (X > 1.5)] = np.nan; return X
good = (wl > 400) & (wl < 2450) & ~((wl > 1340) & (wl < 1450)) & ~((wl > 1790) & (wl < 1960))
def bands(r, label):
    out = [label]
    for lo, hi in ((450, 520), (520, 600), (600, 700), (800, 900), (1000, 1300), (1500, 1750), (2000, 2200), (2200, 2400)):
        w = (wl >= lo) & (wl < hi) & good; out.append(f"{np.nanmedian(r[w]):.3f}")
    return "  ".join(out)
print("bands:            450-520  520-600  600-700  800-900  1000-1300 1500-1750 2000-2200 2200-2400")
for cols, nm in ((c1, "centre px"), (c9, "3x3 mean")):
    X8, X5 = clean(a[cols].to_numpy()[bare]), clean(b[cols].to_numpy()[bare])
    print(bands(np.nanmedian(X8 / X5, 0), f"v2 bare {nm} ratio"))
# per-point tilt distribution
X8, X5 = clean(a[c9].to_numpy()[bare]), clean(b[c9].to_numpy()[bare])
bl = (wl >= 450) & (wl < 520); s2 = (wl >= 2100) & (wl < 2300)
tilt = np.nanmedian(X8[:, bl] / X5[:, bl], 1) / np.nanmedian(X8[:, s2] / X5[:, s2], 1)
print("v2 bare per-point tilt blue/SWIR2: median %.3f IQR %.3f-%.3f" % tuple(np.nanpercentile(tilt, [50, 25, 75])))
# linked library minerals, same summary
rv = pd.read_parquet(em + "endmember_review_2018.parquet")
k = rv[rv.review_keep & rv.homog & rv.subclass.isin(["soil_bare", "soil_open", "soil_alpine", "rock"])]
cr = [f"rfl1_band_{i+1}" for i in range(nb)]
L8 = clean(pd.read_parquet(em + "endmember_spectra_CRBU_2018.parquet").set_index("point_id").loc[k.point_id][cr].to_numpy())
L5 = clean(pd.read_parquet(em + "endmember_spectra_CRBU_2025.parquet", columns=["point_id"] + cr).set_index("point_id").loc[k.point_id][cr].to_numpy())
print(bands(np.nanmedian(L8 / L5, 0), "linked minerals ratio"))
# L2-shape delta (2025 - 2018), the units of the committed correction
def l2(X):
    Y = np.where(good, X, np.nan); return Y / np.sqrt(np.nansum(Y**2, 1, keepdims=True))
tab = pd.read_csv("data/small_reference/year_effect_correction_2018_to_2025_by_ndvi.csv")
tab = tab[tab.ndvi_bin == "ndvi_lt_0.20"].sort_values("band_number").delta.to_numpy()
print(bands(tab, "committed table delta (L2)"))
print(bands(np.nanmedian(l2(X5) - l2(X8), 0), "v2 bare L2 delta"))
print(bands(np.nanmedian(l2(L5) - l2(L8), 0), "linked minerals L2 delta"))

print("\n--- does the mineral gain transfer to vegetation? median pair angle (deg) raw -> gain-corrected 2018")
G = np.nanmedian(L8 / L5, 0)                       # linked-mineral gain, reflectance ratio
def ang(A, B):
    m = good & np.isfinite(G)
    A, B = np.nan_to_num(A[:, m]), np.nan_to_num(B[:, m])
    c = (A * B).sum(1) / (np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1) + 1e-12)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))
S8all = pd.read_parquet(em + "endmember_spectra_CRBU_2018.parquet").set_index("point_id")
S5all = pd.read_parquet(em + "endmember_spectra_CRBU_2025.parquet", columns=["point_id"] + cr).set_index("point_id")
kk = rv[rv.review_keep & rv.homog]
for sub, g in kk.groupby("subclass"):
    if len(g) < 30: continue
    A8 = clean(S8all.loc[g.point_id][cr].to_numpy()); A5 = clean(S5all.loc[g.point_id][cr].to_numpy())
    r, c = ang(A8, A5), ang(A8 / G, A5)
    print(f"linked {sub:15s} n={len(g):5d}  {np.nanmedian(r):.2f} -> {np.nanmedian(c):.2f}  improved {np.mean(c < r):.2f}")
fam = a.family.to_numpy()
for f in ["bare", "dry_meadow", "mesic_meadow", "wet_meadow", "sagebrush", "riparian_shrub", "other_shrub", "deciduous_tree", "conifer"]:
    sel = (fam == f) & np.isin(a.purpose.to_numpy(), ["fit", "invariant", "v1_reextract"])
    if sel.sum() < 20: continue
    A8, A5 = clean(a[c9].to_numpy()[sel]), clean(b[c9].to_numpy()[sel])
    r, c = ang(A8, A5), ang(A8 / G, A5)
    print(f"v2 {f:15s} n={sel.sum():5d}  {np.nanmedian(r):.2f} -> {np.nanmedian(c):.2f}  improved {np.mean(c < r):.2f}")

print("\n--- affine model per band on linked minerals+lichen+litter (homog): 2018 = a + b*2025 (Theil-Sen-ish via binned medians)")
kf = rv[rv.review_keep & rv.homog & rv.subclass.isin(["soil_bare", "soil_open", "soil_alpine", "rock", "lichen_rock", "litter"])]
F8 = clean(S8all.loc[kf.point_id][cr].to_numpy()); F5 = clean(S5all.loc[kf.point_id][cr].to_numpy())
A_ = np.full(nb, np.nan); B_ = np.full(nb, np.nan)
for j in np.where(good)[0]:
    x, y = F5[:, j], F8[:, j]; ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 100: continue
    x, y = x[ok], y[ok]
    # robust line through binned medians of x
    q = np.quantile(x, np.linspace(0.02, 0.98, 13)); xb, yb = [], []
    for lo, hi in zip(q[:-1], q[1:]):
        s = (x >= lo) & (x < hi); xb.append(np.median(x[s])); yb.append(np.median(y[s]))
    B_[j], A_[j] = np.polyfit(xb, yb, 1)
for nm in (480, 560, 660, 860, 1250, 1650, 2200):
    j = np.argmin(abs(wl - nm)); print(f"  {nm} nm: a={A_[j]:+.4f}  b={B_[j]:.3f}   (gain {G[j]:.3f})")
pd.DataFrame({"wavelength_nm": wl, "a": A_, "b": B_, "gain": G}).to_csv(
    "output/linked_affine_fit.csv", index=False)
inv = lambda X: (X - A_) / B_
offs = lambda X: X - (np.nanmedian(F8 - F5, 0))     # pure additive offset
print("\nmedian pair angle: raw | gain | additive | affine ; share improved by affine")
for sub, g in kk.groupby("subclass"):
    if len(g) < 30: continue
    A8 = clean(S8all.loc[g.point_id][cr].to_numpy()); A5 = clean(S5all.loc[g.point_id][cr].to_numpy())
    r, gg, ad, af = ang(A8, A5), ang(A8 / G, A5), ang(offs(A8), A5), ang(inv(A8), A5)
    print(f"linked {sub:15s} {np.nanmedian(r):.2f} | {np.nanmedian(gg):.2f} | {np.nanmedian(ad):.2f} | {np.nanmedian(af):.2f} ; {np.mean(af < r):.2f}")
for f in ["bare", "dry_meadow", "mesic_meadow", "wet_meadow", "sagebrush", "riparian_shrub", "other_shrub", "deciduous_tree"]:
    sel = (fam == f) & np.isin(a.purpose.to_numpy(), ["fit", "invariant", "v1_reextract"])
    A8, A5 = clean(a[c9].to_numpy()[sel]), clean(b[c9].to_numpy()[sel])
    r, gg, ad, af = ang(A8, A5), ang(A8 / G, A5), ang(offs(A8), A5), ang(inv(A8), A5)
    print(f"v2 {f:15s} {np.nanmedian(r):.2f} | {np.nanmedian(gg):.2f} | {np.nanmedian(ad):.2f} | {np.nanmedian(af):.2f} ; {np.mean(af < r):.2f}")

print("\n--- vegetation by regional 2018-2025 peak-LAI change: median angle raw -> gain; share improved")
cov = pd.read_csv(v2 + "year_effect_paired_covariates.csv")
lai = [c for c in cov.columns if "lai" in c.lower()]

cv = cov.set_index("point_id")
vegf = ["dry_meadow", "mesic_meadow", "wet_meadow", "riparian_shrub", "other_shrub", "sagebrush"]
sel = np.isin(fam, vegf) & np.isin(a.purpose.to_numpy(), ["fit", "invariant", "v1_reextract"]) & a.index.isin(cv.index)
A8, A5 = clean(a[c9].to_numpy()[sel]), clean(b[c9].to_numpy()[sel])
r, gg = ang(A8, A5), ang(A8 / G, A5)
c = cv.loc[a.index[sel]]
dl = np.log(c.hls_lai_acq_30m_2018.to_numpy() / c.hls_lai_acq_30m_2025.to_numpy())
nir = (wl >= 800) & (wl < 900)
nir_res = np.nanmedian((A8 / G)[:, nir] / A5[:, nir], 1)      # post-gain 2018/2025 NIR ratio
T = pd.DataFrame(dict(fam=fam[sel], dl=dl, raw=r, gain=gg, nir_res=nir_res)).dropna()
T["dl_bin"] = pd.cut(T.dl, [-3, -0.4, -0.2, -0.1, 0.0, 0.1, 3])
out = T.groupby("dl_bin", observed=True).agg(n=("raw", "size"), raw=("raw", "median"), gain=("gain", "median"),
        improved=("gain", lambda s: float((s < T.loc[s.index, "raw"]).mean())), nir_ratio_after_gain=("nir_res", "median"))
print("log(LAI_acq 2018 / 2025) bins, veg families pooled:\n", out.round(3).to_string())
print("\ncorr(log LAI ratio, post-gain NIR ratio): %.2f" % np.corrcoef(T.dl, np.log(T.nir_res))[0, 1])
