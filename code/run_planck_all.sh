#!/bin/sh
# Full-Planck minimizations (Section 5.8 of the paper): 4 SN choices x 3 models, 6 jobs in parallel,
# then the w0waCDM restarts from DESI-like starting points (best of 4 BOBYQA runs each).
# Set PYTHON to your interpreter if it is not "python". Run from this directory.
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"
export OMP_NUM_THREADS=1 PY
mkdir -p planck_runs
for sn in pantheonplus desdovekie union3 none; do
  for model in lcdm vortex w0wa; do echo "$sn $model"; done
done | xargs -P 6 -L 1 sh -c '"$PY" vortex_planck_full.py "$0" "$1" > "planck_runs/log_$0_$1.txt" 2>&1'
printf '%s\n' "pantheonplus -0.84,-0.62" "desdovekie -0.8,-0.75" "union3 -0.67,-1.09" "none -0.45,-1.7" \
  | xargs -P 4 -L 1 sh -c '"$PY" vortex_planck_full.py "$0" w0wa "$1" > "planck_runs/log_$0_w0wa_restart.txt" 2>&1'
grep -h -A 30 "^RESULT" planck_runs/log_*.txt
