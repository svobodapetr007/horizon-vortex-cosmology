"""
MCMC on the A_L-free stack (Planck 2018 low-l TT/EE + PR4 CamSpec NPIPE + ACT DR6 x PR4 lensing + DESI DR2 + DES-Dovekie)
(research, 27 Nov 2026; not in the paper).

Chain plan (NEXT_RESEARCH.md, 27 Nov 2026):
  1. ratppf    unbraided rational depth law (CLASS, vtx_form = 1)
  2. ratbraid  braided rational, c = 0.35 fixed (hi_class) - pre-registered: switch to c = 1.5 c_min(a*^2) if chain 1's
               99 % upper edge of a*^2 exceeds 0.21
  3. lcdm      LCDM, for matched contours and the evidence
No MPI on this machine: 4 independent chains per model (distinct seeds and output prefixes), combined offline (getdist).

Prior on a*^2 (vtx_s): flat in [0, 0.25], the horizon-existence limit a* < 0.5. The trapping bound a* <= 0.462 is a
consistency condition and is reported as P(a* > 0.462), not imposed.
Start: Gaussian ref around the verified global best point (width 0.2 x proposal), wide priors unchanged, so no chain
starts in the secondary CamSpec valley. Samples 100 theta_s (H0 derived). Default covmat: planck_runs/mcmc/start_ratppf.covmat (PR4 NPIPE Planck covmat + a*^2); drag on, hand-set speeds.

Chain 2 (ratbraid, set up 1 Dec 2026): the trigger fired (Chain 1 99 % edge of a*^2 = 0.240 > 0.21), so braid_c is
"dynamic" = 9 a*^2 / (6 a*^2 + 2.5) (translated in vortex_hiclass_cobaya). Lessons from Chain 1 applied:
  - covmat: Chain 1 posterior (planck_runs/mcmc/ratppf_final.covmat, same 16 sampled parameters)
  - dispersed starts: chain k starts at a Chain 1 posterior sample with a*^2 near the 10/37/63/90 % quantile
    (Chain 1 started all 4 chains at one point, which made the inter-chain R-1 slow and noisy)
  - every CLASS input is logged before the computation (planck_runs/mcmc/proposals_ratbraid_<k>.txt) for crash replay
  - classy speed 0.1 (hi_class ~16 s/point with 4 chains running vs CLASS ~10 s)

Chain 3 (lcdm, set up 7 Dec 2026): covmat = Chain 1 covmat conditioned on fixed a*^2 (planck_runs/mcmc/lcdm_start.covmat,
from vortex_lcdm_covmat.py); dispersed starts: chain k starts at a draw from N(LCDM best fit, (2 x covmat)), i.e. 2 sigma
scatter (seed 3000 + k). Same priors, theta_s sampling, speeds and stopping settings as Chain 1.

Chain 4 (w0wa, set up 11 Dec 2026): CLASS CLP fluid + PPF (same code path as Chains 1 and 3). Prior box = DESI DR2 /
Ong, Yallup & Handley (arXiv:2511.10631): w0 in [-3, 1], wa in [-3, 2], no w0 + wa < 0 cut, so Cobaya's normalised
prior (-ln 20) is exactly theirs. covmat = Chain 3 posterior + a (w0, wa) block (vortex_w0wa_covmat.py); dispersed starts
as Chain 3 (2 sigma draws around the 27 Nov w0wa polish best fit, seed 4000 + k).

Usage: OMP_NUM_THREADS=2 python vortex_pr4act_mcmc.py <model> <chain k> [<covmat file>] [check]
Output: planck_runs/mcmc/<model>_<k>.*
"""
import os
import sys

import numpy as np
import yaml
from cobaya.run import run

from vortex_pr4act import build

BEST = {"ratppf": "ratppf_from_pppf03_from_pbraid03", "ratbraid": "ratbraid_from_pbraid03", "lcdm": "lcdm",
        "w0wa": "w0wa_from_pppf03_from_pbraid03_w0-0.82_wa-0.65"}

model, k = sys.argv[1], int(sys.argv[2])
covmat = next((a for a in sys.argv[3:] if a != "check"), "auto")
info, _ = build(model)
best = {}
for line in open(f"planck_runs/pr4act/polish_{BEST[model]}.txt"):
    if not line.startswith("#"):
        key, v = line.split(); best[key] = float(v)
if model == "ratbraid":
    info["theory"]["classy"]["extra_args"]["braid_c"] = "dynamic"
    os.environ["VORTEX_PROPOSAL_LOG"] = f"planck_runs/mcmc/proposals_{model}_{k}.txt"
if model == "w0wa":                                 # DESI DR2 box (vortex_pr4act.build has w0 <= 0)
    info["params"]["w0_fld"] = dict(info["params"]["w0_fld"], prior={"min": -3.0, "max": 1.0}, proposal=0.055)
    info["params"]["wa_fld"] = dict(info["params"]["wa_fld"], prior={"min": -3.0, "max": 2.0}, proposal=0.21)
if "vtx_s" in info["params"]:
    info["params"]["vtx_s"] = dict(info["params"]["vtx_s"], prior={"min": 0.0, "max": 0.25}, proposal=0.02)
# Sample 100 theta_s instead of H0 (H0 is pinned to ~+-0.06 along the theta_s ridge at fixed omega's: an H0 proposal
# cannot follow it, acceptance was ~4 %). H0 becomes derived. theta_s at the best point from a direct CLASS run.
if model in ("ratppf", "lcdm", "ratbraid", "w0wa"):
    if model == "ratbraid":
        from vortex_hiclass_cobaya import shim
        Class = shim.Class
    else:
        from classy import Class
    ea = info["theory"]["classy"]["extra_args"]
    c = Class(); c.set(dict(ea, H0=best["H0"], omega_b=best["omega_b"], omega_cdm=best["omega_cdm"], n_s=best["n_s"],
                           A_s=np.exp(best["logA"]) * 1e-10, tau_reio=best["tau_reio"],
                           **{q: best[q] for q in ("vtx_s", "w0_fld", "wa_fld") if q in best})); c.compute()
    best["theta_s_100"] = c.theta_s_100()
    info["params"]["theta_s_100"] = {"prior": {"min": 1.03, "max": 1.06}, "proposal": 0.0003, "latex": r"100\theta_s",
                                     "drop": True}
    info["params"]["100*theta_s"] = {"value": "lambda theta_s_100: theta_s_100", "derived": False}
    info["params"]["H0"] = {"latex": "H_0"}
sampled = [p for p, v in info["params"].items() if isinstance(v, dict) and "prior" in v]
info["params"] = {p: (dict(v, ref={"dist": "norm", "loc": best[p], "scale": 0.2 * v["proposal"]})
                      if p in sampled and p in best and v.get("proposal") else v) for p, v in info["params"].items()}
# CamSpec nuisances and A_planck are defined by the likelihood. A partial definition (ref only) would turn them into
# DERIVED parameters, so copy each full default definition (prior, proposal, latex) and change only its ref.
lik_defaults = yaml.safe_load(open("planck_runs/pr4act/desdovekie_lcdm.minimize.updated.yaml"))["params"]
for p in ("A_planck", "amp_143", "amp_217", "amp_143x217", "n_143", "n_217", "n_143x217", "calTE", "calEE"):
    d = dict(lik_defaults[p])
    d["ref"] = {"dist": "norm", "loc": best[p], "scale": 0.2 * d["proposal"]}
    info["params"][p] = d
if model == "ratbraid":                             # dispersed starts from the Chain 1 posterior (fixed per chain)
    names = open("planck_runs/mcmc/ratppf_final_samples.txt").readline().lstrip("# ").split()
    S = np.loadtxt("planck_runs/mcmc/ratppf_final_samples.txt"); col = {n: i for i, n in enumerate(names)}
    q = np.quantile(S[:, col["vtx_s"]], (0.10, 0.37, 0.63, 0.90)[(k - 1) % 4])
    near = np.flatnonzero(np.abs(S[:, col["vtx_s"]] - q) < 0.003)
    row = np.random.default_rng(2000 + k).choice(near)
    for p, v in info["params"].items():
        if isinstance(v, dict) and "prior" in v:
            info["params"][p] = dict(v, ref=float(S[row, col[p]]))
if model in ("lcdm", "w0wa") and "LCDM_NO_DISPERSE" not in os.environ:   # dispersed starts: 2 sigma draws around the best fit
    cl = open(f"planck_runs/mcmc/{model}_start.covmat").read().splitlines()
    cn = cl[0].lstrip("# ").split(); Cc = np.loadtxt(cl[1:])
    x = np.random.default_rng((3000 if model == "lcdm" else 4000) + k).multivariate_normal([best[n] for n in cn], 4 * Cc)
    for n, v in zip(cn, x):
        pr = info["params"][n].get("prior", {})
        v = float(np.clip(v, pr.get("min", -np.inf), pr.get("max", np.inf)))
        info["params"][n] = dict(info["params"][n], ref=v)
if covmat == "auto":                                # PR4 (NPIPE) Planck covmat (ombh2/omch2 renamed; theta_MC dropped)
    covmat = {"ratbraid": "planck_runs/mcmc/ratppf_final.covmat",    # Chain 1 posterior covariance
              "lcdm": "planck_runs/mcmc/lcdm_start.covmat",
              "w0wa": "planck_runs/mcmc/w0wa_start.covmat"}.get(model,  # Chain 1, conditioned on a*^2
              "planck_runs/mcmc/start_ratppf.covmat")   # full PR4 NPIPE Planck covmat (theta_MC -> theta_s), + a*^2 diagonal (sigma 0.03)
# Speeds fixed by hand (evaluations per second, measured unloaded on 27 Nov 2026 with OMP 2: cosmology step 6.7 s,
# CamSpec nuisance-only step 0.04-0.10 s). Cobaya's own measurement is skewed when 4 chains start at once (first, uncached
# calls), which switched drag off.
info["theory"]["classy"]["speed"] = 0.1 if model == "ratbraid" else 0.15
for lk, sp in {"planck_2018_lowl.TT": 30, "planck_2018_lowl.EE": 100, "planck_NPIPE_highl_CamSpec.TTTEEE": 15,
               "act_dr6_lenslike.ACTDR6LensLike": 2, "bao.desi_dr2.desi_bao_all": 50, "sn.desdovekie": 10}.items():
    info["likelihood"][lk] = dict(info["likelihood"][lk] or {}, speed=sp)
info["sampler"] = {"mcmc": {"covmat": covmat, "drag": True, "measure_speeds": False, "Rminus1_stop": 0.02,
                            "Rminus1_cl_stop": 0.2, "learn_proposal": True, "learn_proposal_Rminus1_max": 30., "max_tries": 10000, "seed": 1000 + k}}
info["output"] = f"planck_runs/mcmc/{model}_{k}"
info["resume"] = True
if "check" in sys.argv[3:]:                          # print what will be sampled, then stop
    from cobaya.model import get_model
    m = get_model({kk: v for kk, v in info.items() if kk not in ("sampler", "output", "resume")})
    print("SAMPLED", list(m.parameterization.sampled_params()))
    print("REF", {p: round(v, 5) for p, v in zip(m.parameterization.sampled_params(), m.prior.reference())})
    sys.exit()
run(info)
