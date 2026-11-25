"""
MCMC posterior for the depth law w = -1 + s [1 - Om (1+z)^3] (s = a*^2; CLASS fluid VTX) on
Planck 2018 + DESI DR2 + one SN sample, same likelihoods as vortex_planck_class.py.
Usage: python vortex_mcmc_class.py <sn> <chain_id>.  Stops at Gelman-Rubin R-1 < 0.02 or max_samples.
"""
import sys
from cobaya.run import run
import vortex_planck_class as vpc

sn, cid = sys.argv[1], sys.argv[2]
info = vpc.info_for(sn, "vtx")
p = info["params"]
best = {"logA": 3.043, "n_s": 0.9667, "H0": 68.19, "omega_b": 0.02238, "omega_cdm": 0.1198, "tau_reio": 0.055, "vtx_s": 0.114}
for k, v in best.items():
    p[k] = dict(p[k], ref={"dist": "norm", "loc": v, "scale": p[k]["proposal"] / 2})
p["vtx_s"]["proposal"] = 0.02
p["sigma8"] = {"latex": r"\sigma_8"}
p["Omega_m"] = {"latex": r"\Omega_m"}
p["S8"] = {"derived": "lambda sigma8, Omega_m: sigma8*(Omega_m/0.3)**0.5", "latex": "S_8"}
p["astar"] = {"derived": "lambda vtx_s: vtx_s**0.5", "latex": "a_*"}
info["sampler"] = {"mcmc": {"Rminus1_stop": 0.02, "max_samples": 40000, "learn_proposal": True, "seed": int(cid) + 20}}
info["output"] = f"planck_runs/mcmc_vtx/{sn}_vtx_c{cid}"
info["resume"] = True
run(info)
