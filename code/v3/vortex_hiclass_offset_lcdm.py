"""
hi_class - CLASS likelihood offset in LCDM, for the Chain 2 (hi_class) vs Chain 3 (CLASS) evidence comparison
(research, 7 Dec 2026).

The same N LCDM points (draws from N(LCDM best fit, lcdm_start.covmat), i.e. ~ the LCDM posterior, seed 4242) are
evaluated with the full Chain 3 Cobaya model (CLASS, model lcdm) and with the identical model but theory = hi_class in
its LCDM limit (model hilcdm of vortex_pr4act: expansion_model lcdm, alpha_K only, no braiding). Writes chi2 per
likelihood; the mean and scatter of the difference over the posterior is the code offset to apply to ln L of Chain 2
before comparing evidences (previously only single-point values: +1.18, +1.13, +0.57, -0.80).

Usage: python vortex_hiclass_offset_lcdm.py <class|hi> <part> <nparts> [N=50]
Output: planck_runs/mcmc/offset_lcdm_<code>_<part>.txt
"""
import os
import sys

import numpy as np

code, part, nparts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
N = int(sys.argv[4]) if len(sys.argv) > 4 else 50
import cobaya.run  # noqa: E402
sys.modules["cobaya.run"].run = lambda info: CAP.update(info)   # capture the Chain 3 info instead of running it
CAP = {}
os.environ["LCDM_NO_DISPERSE"] = "1"
sys.argv = ["vortex_pr4act_mcmc.py", "lcdm", "1"]
import runpy  # noqa: E402
g = runpy.run_path("vortex_pr4act_mcmc.py", run_name="__main__")
from cobaya.model import get_model  # noqa: E402
from vortex_pr4act import build  # noqa: E402
info = {k: v for k, v in CAP.items() if k in ("theory", "likelihood", "params", "prior", "packages_path")}
if code == "hi":
    info["theory"] = build("hilcdm")[0]["theory"]
m = get_model(info)
best = g["best"]
cl = open("planck_runs/mcmc/lcdm_start.covmat").read().splitlines()
cn = cl[0].lstrip("# ").split(); Cc = np.loadtxt(cl[1:])
X = np.random.default_rng(4242).multivariate_normal([best[n] for n in cn], Cc, N)
lk = list(m.likelihood.keys())
with open(f"planck_runs/mcmc/offset_lcdm_{code}_{part}.txt", "w") as fh:
    fh.write("# i chi2 " + " ".join(lk) + " H0 sigma8\n")
    for i in range(part, N, nparts):
        pt = dict(zip(cn, X[i]))
        lp = m.logposterior(pt, as_dict=True)
        ch = [-2 * lp["loglikes"][k] for k in lk]
        fh.write(f"{i} {sum(ch):.4f} " + " ".join(f"{c:.4f}" for c in ch)
                 + f" {lp['derived'].get('H0', np.nan):.4f} {lp['derived'].get('sigma8', np.nan):.5f}\n"); fh.flush()
print(f"OFFSET {code} part {part} done")
