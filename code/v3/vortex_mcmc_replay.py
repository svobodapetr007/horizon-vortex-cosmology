"""
Replay validation of finished MCMC chains (research, 1 Dec 2026).

Draws N thinned samples (fixed seed) from planck_runs/mcmc/<model>_final_samples.txt (the combined, burned-in chains
of vortex_mcmc_final.py), rebuilds the exact Cobaya model of the chains from <model>_1.updated.yaml, re-evaluates
-log(posterior) at each sample in a fresh process, and compares with the logged minuslogpost.
A sample whose likelihood was computed from corrupted memory during the run would show up as an outlier.

Usage: python vortex_mcmc_replay.py <model> <N> <part> <nparts>     (run several parts in parallel)
Output: planck_runs/mcmc/replay_<model>_<part>.txt  (index, logged, recomputed, difference, and chi2 parts)
"""
import sys

import numpy as np
from cobaya.model import get_model
from cobaya.yaml import yaml_load_file

model, N, part, nparts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
info = yaml_load_file(f"planck_runs/mcmc/{model}_1.updated.yaml")
info = {k: v for k, v in info.items() if k in ("theory", "likelihood", "params", "prior", "packages_path")}
m = get_model(info)
names = open(f"planck_runs/mcmc/{model}_final_samples.txt").readline().lstrip("# ").split()
S = np.loadtxt(f"planck_runs/mcmc/{model}_final_samples.txt")
col = {n: i for i, n in enumerate(names)}
rng = np.random.default_rng(1201)
idx = np.sort(rng.choice(len(S), N, replace=False))[part::nparts]
samp = list(m.parameterization.sampled_params())
lk = list(m.likelihood.keys())
with open(f"planck_runs/mcmc/replay_{model}_{part}.txt", "w") as fh:
    fh.write("# row logged recomputed diff " + " ".join(f"d_chi2__{k}" for k in lk) + "\n")
    for r in idx:
        pt = {p: S[r, col[p]] for p in samp}
        lp = m.logposterior(pt)
        new = -lp.logpost
        dch = [-2 * v - S[r, col["chi2__" + k]] for k, v in zip(lk, lp.loglikes)]
        fh.write(f"{r} {S[r, col['minuslogpost']]:.4f} {new:.4f} {new - S[r, col['minuslogpost']]:+.4f} "
                 + " ".join(f"{d:+.4f}" for d in dch) + "\n")
        fh.flush()
print(f"REPLAY {model} part {part}: {len(idx)} samples done")
