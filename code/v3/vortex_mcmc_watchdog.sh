#!/bin/zsh
# Watchdog for the 4 independent Cobaya chains of vortex_pr4act_mcmc.py (research, 28 Nov 2026).
# CLASS can segfault at rare parameter points (28 Nov 2026, chain ratppf_4: SIGSEGV in
# hyperspherical_Hermite4_interpolation_vector_Phi, transfer module). A segfault cannot be caught in Python, so every
# 5 min this relaunches any chain whose process is gone and whose log does not show a finished run. Cobaya resumes
# from the existing chain file (resume: True). Each relaunch is noted in planck_runs/mcmc/watchdog_<model>.txt.
# Stop it by creating planck_runs/mcmc/STOP_WATCHDOG (or killing it).
#
# Usage: nohup ./vortex_mcmc_watchdog.sh <model> > /dev/null 2>&1 &
cd "${0:A:h}"
model=${1:-ratppf}
note=planck_runs/mcmc/watchdog_$model.txt
while [[ ! -e planck_runs/mcmc/STOP_WATCHDOG ]]; do
  for k in 1 2 3 4; do
    log=planck_runs/mcmc/log_${model}_$k.txt
    if ! pgrep -f "vortex_pr4act_mcmc.py $model $k\$" > /dev/null; then
      if grep -qE "The run has converged|Finished|Sampling complete" $log 2>/dev/null; then continue; fi
      echo "$(date '+%F %T') chain $k not running -> relaunch" >> $note
      echo "\n### watchdog relaunch $(date '+%F %T')" >> $log
      OMP_NUM_THREADS=2 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
        nohup caffeinate -i .venv/bin/python -u vortex_pr4act_mcmc.py $model $k >> $log 2>&1 &
    fi
  done
  sleep 300
done
