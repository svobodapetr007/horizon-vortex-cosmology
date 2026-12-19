"""
Braiding-margin scan beta = c / c_min(a*^2) (research, 7 Dec 2026): CMB-lensing chi^2 (ACT DR6 + Planck PR4 lensing,
the chains' likelihood) vs beta, on 25 Chain 2 posterior draws (seed-77 draws j = 0, 4, ..., 96: the same draws as
vortex_isw_tg_posterior.py part 0 of 4, so the unWISE amplitudes can be paired).

Models: hi_class braided with braid_c = "dynamic:<beta>" for beta in BETAS, and CLASS PPF (unbraided rational law) at the
same parameters. The Chain 2 Cobaya info is captured (no run), likelihoods reduced to the lensing one, CMB nuisance
parameters dropped. Note: hi_class - CLASS lensing offset in LCDM was -0.17 to -0.20 (Nov offset checks), so the
braided - PPF difference carries that ~-0.2 code offset; differences between beta values do not.
Usage: python vortex_beta_scan.py    Output: planck_runs/mcmc/beta_scan_lensing.txt
"""
import os
import sys

import numpy as np

import cobaya.run  # noqa: E402
CAP = {}
sys.modules["cobaya.run"].run = lambda info: CAP.update(info)
sys.argv = ["vortex_pr4act_mcmc.py", "ratbraid", "1"]
import runpy  # noqa: E402
runpy.run_path("vortex_pr4act_mcmc.py", run_name="__main__")
os.environ.pop("VORTEX_PROPOSAL_LOG", None)
from cobaya.model import get_model  # noqa: E402
from vortex_pr4act import build  # noqa: E402

BETAS = [1.0, 1.05, 1.15, 1.25, 1.5]
lens = [k for k in CAP["likelihood"] if "lens" in k.lower()]
NUIS = ("A_planck", "amp_", "n_143", "n_217", "calTE", "calEE")
params = {k: v for k, v in CAP["params"].items() if not k.startswith(NUIS)}
base = {"likelihood": {k: CAP["likelihood"][k] for k in lens}, "params": params,
        "packages_path": CAP.get("packages_path")}
names = open("planck_runs/mcmc/ratbraid_final_samples.txt").readline().lstrip("# ").split()
S = np.loadtxt("planck_runs/mcmc/ratbraid_final_samples.txt"); col = {n: i for i, n in enumerate(names)}
idx = np.random.default_rng(77).choice(len(S), 100, p=S[:, 0] / S[:, 0].sum())[0:100:4]
samp = [k for k, v in params.items() if isinstance(v, dict) and "prior" in v]
res = {}
for lab in ["ppf"] + [f"b{b}" for b in BETAS]:
    info = dict(base)
    if lab == "ppf":
        info["theory"] = build("ratppf")[0]["theory"]
    else:
        th = CAP["theory"]; th = {k: dict(v) for k, v in th.items()}
        th["classy"]["extra_args"] = dict(th["classy"]["extra_args"], braid_c=f"dynamic:{lab[1:]}")
        info["theory"] = th
    m = get_model(info)
    out = []
    for r in idx:
        pt = {k: S[r, col[k]] for k in samp}
        lp = m.logposterior(pt, as_dict=True)
        out.append(sum(-2 * v for v in lp["loglikes"].values()))
    res[lab] = np.array(out); print(lab, "done", np.round(res[lab][:3], 3), flush=True)
    del m
with open("planck_runs/mcmc/beta_scan_lensing.txt", "w") as fh:
    fh.write("# row a2 chi2_lens: " + " ".join(res) + "   (lensing likelihoods: " + ",".join(lens) + "; sampled " + ",".join(samp) + ")\n")
    for i, r in enumerate(idx):
        fh.write(f"{r} {S[r, col['vtx_s']]:.5f} " + " ".join(f"{res[k][i]:.4f}" for k in res) + "\n")
print("BETA SCAN done")
