#!/usr/bin/env python
"""Wide comparison of scorecard runs by label (rows = metrics, columns = runs), pass/FAIL marked.

  python code/python/experiments/compare_runs.py "E03" "E04"      # labels starting with any prefix
"""
import sys
import pandas as pd

L = pd.read_csv("data/small_reference/unmix_scorecard_log.csv")
pre = tuple(sys.argv[1:]) or ("",)
L = L[L.label.fillna("").str.startswith(pre)]
L = L[L.set == "dev"]
L["run"] = L.label.str.split(":").str[0].str.slice(0, 12)
L["cell"] = L.value.round(3).astype(str) + L["pass"].map({"FAIL": "*", "pass": ""}).fillna("")
W = L.pivot_table(index=["objective", "metric", "domain"], columns="run", values="cell", aggfunc="last")
W = W[[c for c in L.run.unique() if c in W.columns]]
keep = L[L.minimum.notna()].set_index(["objective", "metric", "domain"]).index.unique()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20); pd.set_option("display.max_colwidth", 14)
print("thresholded metrics (* = FAIL):")
print(W.loc[W.index.isin(keep)].to_string())
print("\nfails per run:", L[L["pass"] == "FAIL"].groupby("run").size().to_dict())
