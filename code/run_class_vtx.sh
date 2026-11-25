#!/bin/sh
# Full-Planck fits with the patched CLASS (paper v2, Section 5.3): LCDM, the v1 linear law ("vortex")
# and the v2 depth law ("vtx") for each SN sample. 9 jobs, JOBS in parallel (default 3).
# Needs the patched classy (class_patch/README.md) and the Cobaya likelihoods. Set PYTHON if it is not "python".
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"; JOBS="${JOBS:-3}"
export OMP_NUM_THREADS=1 PY
mkdir -p planck_runs/class
for sn in desdovekie pantheonplus union3; do
  for model in lcdm vortex vtx; do echo "$sn $model"; done
done | xargs -P "$JOBS" -L 1 sh -c '"$PY" vortex_planck_class.py "$0" "$1" > "planck_runs/class/log_$0_$1.txt" 2>&1; echo "done $0 $1"'
grep -h "^RESULT" planck_runs/class/log_*.txt
