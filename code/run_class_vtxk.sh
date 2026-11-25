#!/bin/sh
# Free-ratio generalisation 1 + w = s (k - Om (1+z)^3) with k free (paper v2, Section 5.5): one unconstrained
# BOBYQA fit per SN sample. These single runs stop early along the flat k valley; the profiles in
# run_v2_final_tests.sh give the reported minima. Set PYTHON if it is not "python".
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"
export OMP_NUM_THREADS=1 PY
mkdir -p planck_runs/class
printf '%s\n' desdovekie pantheonplus union3 |
  xargs -P 3 -L 1 sh -c '"$PY" vortex_planck_class.py "$0" vtxk > "planck_runs/class/log_$0_vtxk.txt" 2>&1; echo "done $0 vtxk"'
grep -h "^RESULT" planck_runs/class/log_*_vtxk.txt
