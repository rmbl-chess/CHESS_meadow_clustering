#!/usr/bin/env bash
# Run dev-scorecard configurations in parallel, then append them to the log in order.
#   run_sweep.sh OUTDIR "LABEL|--flag v --flag v" "LABEL|..." ...
set -u
PY=/Users/ian/Library/r-miniconda-arm64/envs/chess-hub/bin/python
out=$1; shift; mkdir -p "$out"
i=0; pids=()
for spec in "$@"; do
  i=$((i+1)); label=${spec%%|*}; flags=${spec#*|}
  # shellcheck disable=SC2086
  $PY code/python/unmix_scorecard.py --label "$label" --out "$out/run$i.csv" $flags > "$out/run$i.log" 2>&1 &
  pids+=($!)
done
fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
$PY - "$out" <<'PYEOF'
import sys, glob, pandas as pd
f = "data/small_reference/unmix_scorecard_log.csv"
for r in sorted(glob.glob(sys.argv[1] + "/run*.csv"), key=lambda s: int(s.split("run")[-1][:-4])):
    pd.read_csv(r).to_csv(f, mode="a", header=False, index=False)
print("appended", len(glob.glob(sys.argv[1] + "/run*.csv")), "runs")
PYEOF
echo "SWEEP DONE fail=$fail"
