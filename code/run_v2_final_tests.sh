#!/bin/sh
# Remaining full-Planck tests of paper v2 (needs run_class_vtx.sh and run_class_vtxk.sh first):
#   Section 5.3: depth law, free-k and LCDM without SNe; v1 linear law without SNe; depth law + free Omega_k
#   Section 5.5: profile chi2(k) at 8 fixed k for DES-Dovekie, Pantheon+ and Union3 (24 fits)
#   Section 6.1: infall-clock consistency check (seconds)
# Jobs run JOBS at a time (default 4). Set PYTHON if it is not "python".
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"; JOBS="${JOBS:-4}"
export OMP_NUM_THREADS=1 PY
L=planck_runs/class_v2; mkdir -p "$L"
"$PY" vortex_v2_final_tests.py --test infall > "$L/infall.txt"
{
  echo "--test nosne"; echo "--test linear_nosne"; echo "--test omk"
  for sn in desdovekie pantheonplus union3; do
    for k in 0.85 0.95 1.00 1.08 1.16 1.30 1.45 1.60; do echo "--test profile_k --sn $sn --k $k"; done
  done
} | xargs -P "$JOBS" -L 1 sh -c 'name=$(echo "$@" | sed "s/--test //; s/ --sn /_/; s/ --k /_k/"); "$PY" vortex_v2_final_tests.py "$@" > "planck_runs/class_v2/log_$name.txt" 2>&1; echo "done $name"' sh
grep -h "^RESULT" "$L"/log_*.txt
for sn in desdovekie pantheonplus union3; do echo "== $sn"; "$PY" vortex_v2_final_tests.py --test summary --sn "$sn"; done
