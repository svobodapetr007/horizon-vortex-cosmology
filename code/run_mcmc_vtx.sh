#!/bin/sh
# Six independent Metropolis chains for the depth law on Planck 2018 + DESI DR2 + DES-Dovekie (paper v2,
# Section 5.4). Each chain stops itself at R-1 < 0.02 and can be resumed. This took about 6 days on 6 cores.
# Afterwards:  python vortex_mcmc_vtx_summary.py   (posterior summary and derived predictions)
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"
export OMP_NUM_THREADS=1 PY
mkdir -p planck_runs/mcmc_vtx
seq 1 6 | xargs -P 6 -I{} sh -c '"$PY" vortex_mcmc_class.py desdovekie {} > planck_runs/mcmc_vtx/log_c{}.txt 2>&1; echo "chain {} exit=$?"'
