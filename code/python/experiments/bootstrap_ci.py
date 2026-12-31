#!/usr/bin/env python
"""Site-bootstrap 90% CIs for objective-1 improvements: dev v2 configuration vs the round-1 configuration.

Same plots in both (paired); resampling unit = site (2025) / 500 m block (2026).

  python code/python/experiments/bootstrap_ci.py   # -> data/derived/experiments/bootstrap_ci_obj1.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import unmix_scorecard as U  # noqa: E402


def plots(ns) -> pd.DataFrame:
    wl = pd.read_csv(U.EM / "endmember_spectra_2025_wavelengths.csv").wavelength_nm.to_numpy()
    lib = pd.read_csv(U.EM / "endmember_library_2025.csv", low_memory=False)
    P = U.score_plots(U.Unmixer(lib, wl, ns.feat_w, ns.feat_canopy), wl, ns, U.Log(ns), "dev")
    return P[P.t_woody <= 0.10][["year", "site_number", "domain", "herb", "t_herb"]]


def main() -> int:
    base = U.build_parser().parse_args(["--feat-w", "0", "--herb-dry", "stratum"])
    new = U.build_parser().parse_args([])
    A, B = plots(base), plots(new)
    M = A.merge(B, on=["year", "site_number", "domain"], suffixes=("_v2", "_r1")).dropna()
    s25 = pd.read_csv(U.REF / "benchmark_site_split.csv")
    c = pd.read_csv(U.SITE_SPECTRA, usecols=["site_number", "sampling_area"]).drop_duplicates("site_number")
    area = {(2025, k): v for k, v in zip(c.site_number, c.sampling_area)}
    blk = pd.read_csv(U.REF / "benchmark_plots_2026_split.csv").set_index("site_number").block.to_dict()
    a2s = dict(zip(s25.sampling_area, s25.site))
    M["group"] = [a2s.get(area.get((y, s)), f"area_{area.get((y, s))}") if y == 2025 else f"blk_{blk.get(s)}"
                  for y, s in zip(M.year, M.site_number)]
    M["e_v2"], M["e_r1"] = M.herb_v2 - M.t_herb_v2, M.herb_r1 - M.t_herb_r1
    rng = np.random.default_rng(0)
    rows = []
    for dom in ["all", "ALMO", "CRBU", "UPTA"]:
        d = M if dom == "all" else M[M.domain == dom]
        G = d.groupby("group")
        bs = []
        keys = list(G.groups)
        for _ in range(2000):
            s = rng.choice(keys, len(keys))
            q = pd.concat([d.loc[G.groups[k]] for k in s])
            bs.append([abs(q.e_r1.mean()) - abs(q.e_v2.mean()), q.e_r1.abs().mean() - q.e_v2.abs().mean()])
        bs = np.array(bs)
        rows.append(dict(domain=dom, n_plots=len(d), n_groups=len(keys), bias_v2=d.e_v2.mean(), bias_r1=d.e_r1.mean(),
                         d_absbias=abs(d.e_r1.mean()) - abs(d.e_v2.mean()),
                         d_absbias_lo=np.quantile(bs[:, 0], 0.05), d_absbias_hi=np.quantile(bs[:, 0], 0.95),
                         d_mae=d.e_r1.abs().mean() - d.e_v2.abs().mean(),
                         d_mae_lo=np.quantile(bs[:, 1], 0.05), d_mae_hi=np.quantile(bs[:, 1], 0.95)))
    R = pd.DataFrame(rows).round(3)
    R.to_csv("data/derived/experiments/bootstrap_ci_obj1.csv", index=False)
    print("paired on plots scored by both configurations (round 1 drops none; v2 drops dryland-stratum plots)")
    print(R.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
