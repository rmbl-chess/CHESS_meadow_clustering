"""dryland_class_prior.py — I2 (docs/integration_roadmap.md): does the classifier's community
information improve the supervised dryland cover model (objective 2), especially in ALMO?

Classifier-implied dryland cover of a sample:  class_dry = sum_c P(c | spectrum) * q_c
  q_c   dryland share of class c's field cover (class_taxon_lists.csv: summed mean cover of
        Artemisia tridentata / cana, Chrysothamnus, Ericameria, Purshia over all taxa; shrub
        classes Artemisia tridentata / Purshia tridentata = 1, other shrub classes 0)
  P     a spectral random-forest classifier on the joint training sites (60 classes; 20 PCs of the
        L2-normalized reflectance + the dryland model's spectral indices; no DOY / CHM, which the
        drone cells lack)
Leakage guard: for each dryland-model CV group, the classifier is refit without any training site
within BUFFER_M of that group's samples, and class_dry for the group comes from that fit (an
out-of-fold value for every dev sample).

Arms (leave-one-group-out on dev, as dryland_cover_model.py train): base (terrain), +class_dry,
class_dry without terrain. The frozen model is not touched; outputs go to data/derived/experiments/I2.

  python code/python/experiments/dryland_class_prior.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import dryland_cover_model as DM  # noqa: E402

OUT = Path("data/derived/experiments/I2")
I1 = Path("data/derived/experiments/I1")
BUFFER_M = 500.0
DRY_TAXA = ("Artemisia tridentata", "Artemisia cana", "Chrysothamnus", "Ericameria", "Purshia")
DRY_SHRUB_CLASSES = {"Artemisia tridentata", "Purshia tridentata"}
TERRAIN = ["elev", "slope", "northness", "eastness"]


def class_dry_share() -> pd.Series:
    T = pd.read_csv("data/derived/class_taxon_lists.csv")
    dry = T.taxon.str.startswith(DRY_TAXA)
    q = T[dry].groupby("final_label").mean_cover_pct.sum() / T.groupby("final_label").mean_cover_pct.sum()
    return q.reindex(T.final_label.unique()).fillna(0.0)


def main() -> int:
    from sklearn.decomposition import PCA
    from sklearn.ensemble import RandomForestClassifier

    OUT.mkdir(parents=True, exist_ok=True)
    wl, S, X, mask = DM.load(None)
    d = S.split.eq("dev").to_numpy()
    S, X = S[d].reset_index(drop=True), X[d]

    T = pd.read_csv(I1 / "train_spectra_raw.csv")
    nb = len(wl)
    g = pd.read_csv(DM.Path("data/derived/endmembers/endmember_gain_CRBU_2018.csv")).sort_values(
        "band_number").gain.to_numpy(float)
    Xt = T[[f"rfl_band_{i + 1}" for i in range(nb)]].to_numpy(float)
    Xt[T.Year.eq(2018).to_numpy()] /= g
    m2 = mask & np.isfinite(Xt).all(0)

    def design(Xr, pca):
        Z = Xr[:, m2] / np.linalg.norm(Xr[:, m2], axis=1, keepdims=True)
        return np.hstack([pca.transform(Z), DM.spectral_features(Xr, wl, m2).to_numpy()])

    q = class_dry_share()
    labels = T.final_label.to_numpy()
    qv = np.array([1.0 if c in DRY_SHRUB_CLASSES else q.get(c, 0.0) for c in np.unique(labels)])
    print("classes with q >= 0.10:", dict(zip(np.unique(labels)[qv >= 0.1], qv[qv >= 0.1].round(2))))

    fit25 = (T.Year.eq(2025) & T.class_type.eq("meadow")).to_numpy()
    Zfit = Xt[fit25][:, m2]
    pca = PCA(20, random_state=0).fit(Zfit / np.linalg.norm(Zfit, axis=1, keepdims=True))
    Ft = design(Xt, pca)
    Fs = design(X, pca)
    sx, sy = S.x.to_numpy(float), S.y_utm.to_numpy(float)
    tx, ty = T.x.to_numpy(float), T.y.to_numpy(float)

    class_dry = np.full(len(S), np.nan)
    excluded = []
    for grp in S.group.unique():
        te = S.group.eq(grp).to_numpy()
        dmin = np.min(np.hypot(tx[:, None] - sx[te][None], ty[:, None] - sy[te][None]), axis=1)
        keep = dmin > BUFFER_M
        excluded.append((grp, int((~keep).sum())))
        rf = RandomForestClassifier(n_estimators=500, random_state=0, n_jobs=-1).fit(Ft[keep], labels[keep])
        qc = np.array([1.0 if c in DRY_SHRUB_CLASSES else q.get(c, 0.0) for c in rf.classes_])
        class_dry[te] = rf.predict_proba(Fs[te]) @ qc
    print("training sites excluded per group (buffer %.0f m):" % BUFFER_M, dict(excluded))
    S["class_dry"] = class_dry

    arms = {"base": TERRAIN, "class_dry": TERRAIN + ["class_dry"], "class_dry_noterrain": ["class_dry"]}
    rows, preds = [], {}
    for arm, cov in arms.items():
        pred = np.full(len(S), np.nan)
        for grp in S.group.unique():
            te = S.group.eq(grp).to_numpy()
            m = DM.Model(12, 0).fit(X[~te], S.loc[~te, cov], S.y[~te].to_numpy(), wl, mask)
            pred[te] = m.predict(X[te], S.loc[te, cov])
        preds[arm] = pred
        rows.append(dict(arm=arm, subset="all dev", **DM.metrics(pred, S.y.to_numpy())))
        for key, sub in list(S.groupby("source")) + list(S.groupby("domain")):
            ix = sub.index.to_numpy()
            rows.append(dict(arm=arm, subset=key, **DM.metrics(pred[ix], S.y.to_numpy()[ix])))
    R = pd.DataFrame(rows)
    rr = DM.metrics(class_dry, S.y.to_numpy())
    print(f"class_dry alone as a predictor: r {rr['r']:.3f}, MAE {rr['mae']:.3f}, bias {rr['bias']:+.3f}, "
          f"none_mean {rr['none_mean']:.3f}")
    pd.set_option("display.width", 220)
    print(R[["arm", "subset", "n", "bias", "mae", "r", "slope", "none_mean", "none_gt010", "detect_gt20"]]
          .round(3).to_string(index=False))
    for arm, p in preds.items():
        S[f"pred_{arm}"] = p
    S.drop(columns=[c for c in S.columns if c.startswith("rfl")], errors="ignore").to_csv(
        OUT / "dryland_class_prior_cv.csv", index=False)
    R.to_csv(OUT / "dryland_class_prior_metrics.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
