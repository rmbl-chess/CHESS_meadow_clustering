#!/usr/bin/env python
"""GV that the unmixing assigns per unit of dryland-shrub cover (round 1, E11).

Dev Task A + Task D drone cells, unmixed without a dryland member (adopted scorecard defaults). Least squares
without intercept: unmixed GV = a * drone herbaceous GV share + c * drone dryland share. c is used to remove the
sage canopy's GV from herbaceous GV: herb = GV - c * D (D = supervised dryland cover).

  python code/python/experiments/dryland_gv_coef.py   # -> data/derived/experiments/E11/dryland_gv_coef.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import unmix_scorecard as U  # noqa: E402

OUT = Path("data/derived/experiments/E11")


def main() -> int:
    wl = pd.read_csv(U.EM / "endmember_spectra_2025_wavelengths.csv").wavelength_nm.to_numpy()
    cols = [f"rfl1_band_{i + 1}" for i in range(len(wl))]
    A = U.Unmixer(pd.read_csv(U.EM / "endmember_library_2025.csv", low_memory=False), wl, 100.0, False)
    parts = []
    sp = pd.read_parquet(U.DR / "drone_dryland_spectra_2025.parquet")
    c = pd.read_csv(U.DR / "drone_dryland_cells_2025.csv")
    parts.append((sp, c[c.split.eq("dev")].rename(columns={"dry_id": "cell_id"})))
    sp = pd.read_parquet(U.DR / "drone_aop_spectra_2025.parquet")
    sp = sp[sp.kind == "cell"]
    c = pd.read_csv(U.DR / "drone_cells_2025.csv")
    c = c[c.n_points.eq(25) & ~c.stratum.isin(["random", "dryland_chm"])]
    parts.append((sp, c))
    rows = []
    for sp, c in parts:
        sp = sp[sp.key.isin(c.cell_id)].reset_index(drop=True)
        chm = U.chm_at(sp.domain.to_numpy(), sp.x.to_numpy(), sp.y.to_numpy())
        F = A.run(sp[cols].to_numpy(float), sp.domain.to_numpy(), chm, np.zeros(len(sp), bool))
        F["key"], F["chm"] = sp.key, chm
        F = F[F.chm < U.HERB_M]
        G = F.groupby("key")[["gv", "npv", "soil"]].mean().reset_index().merge(c, left_on="key", right_on="cell_id")
        sl = (G.drone_gv_sunlit + G.drone_dryland_shrub_sunlit + G.drone_npv_sunlit + G.drone_soil_sunlit
              + G.drone_rock_sunlit)
        rows.append(pd.DataFrame(dict(key=G.key, site=G.site, gv=G.gv, herb=G.drone_gv_sunlit / sl,
                                      dry=G.drone_dryland_shrub_sunlit / sl)))
    D = pd.concat(rows, ignore_index=True).dropna()
    X = D[["herb", "dry"]].to_numpy()
    coef, *_ = np.linalg.lstsq(X, D.gv.to_numpy(), rcond=None)
    # site bootstrap for the uncertainty of c
    rng = np.random.default_rng(0)
    sites = D.site.unique()
    bs = []
    for _ in range(500):
        s = rng.choice(sites, len(sites))
        d = pd.concat([D[D.site == k] for k in s])
        bs.append(np.linalg.lstsq(d[["herb", "dry"]].to_numpy(), d.gv.to_numpy(), rcond=None)[0][1])
    OUT.mkdir(parents=True, exist_ok=True)
    R = pd.DataFrame([dict(a_herb=coef[0], c_dryland=coef[1], c_lo=np.quantile(bs, 0.05), c_hi=np.quantile(bs, 0.95),
                           n_cells=len(D), n_sites=len(sites), cells_with_dryland=int((D.dry > 0).sum()))])
    R.to_csv(OUT / "dryland_gv_coef.csv", index=False)
    print(R.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
