#!/bin/sh
# Full-Planck fits of two standard one-parameter dark-energy models (paper v2.1, Section 5.3):
# constant w ("wcdm") and calibrated thawing quintessence ("thaw"), for each SN sample and without SNe.
# 8 jobs, JOBS in parallel (default 4). Needs the patched classy and the Cobaya likelihoods. Set PYTHON if needed.
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"; JOBS="${JOBS:-4}"
export OMP_NUM_THREADS=1 PY
mkdir -p planck_runs/class
for sn in desdovekie pantheonplus union3 none; do
  for model in wcdm thaw; do echo "$sn $model"; done
done | xargs -P "$JOBS" -L 1 sh -c '"$PY" vortex_planck_class.py "$0" "$1" > "planck_runs/class/log_$0_$1.txt" 2>&1; echo "done $0 $1"'
grep -h "^RESULT" planck_runs/class/log_*_wcdm.txt planck_runs/class/log_*_thaw.txt
