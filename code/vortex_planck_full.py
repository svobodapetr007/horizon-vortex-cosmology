"""
Full Planck 2018 CMB test of the 4D-to-3D vortex expansion law (Cobaya + CAMB).

Likelihoods (all from the official Planck 2018 release, native Cobaya implementations):
  planck_2018_lowl.TT, planck_2018_lowl.EE           low-l temperature and E-mode polarization
  planck_2018_highl_plik.TTTEEE_lite_native         high-l TT, TE, EE (plik-lite, foreground-marginalized)
  planck_2018_lensing.native                         CMB lensing
  bao.desi_dr2.desi_bao_all                          DESI DR2 BAO (r_d now computed by CAMB, not free)
  sn.pantheonplus / sn.desdovekie / sn.union3        supernovae (one at a time)

Models. The vortex w(z) = -1 + tau0 a*^2 - 3 a*^2 z/(1+z) is exactly CPL form, so it runs in CAMB
with the PPF dark-energy module (which handles crossing w = -1) at
    w0 = -1 + (1 - Omega_m) a*^2,  wa = -3 a*^2
  LCDM     : 6 standard parameters (+ A_planck)
  Vortex   : + a*          (1 extra)
  w0waCDM  : + w0, wa      (2 extra)
Each model is minimized (Cobaya's BOBYQA minimizer) to get the best-fit chi2.

Usage:  python vortex_planck_full.py <sn> <model>      sn in {pantheonplus, desdovekie, union3, none}
"""
import sys
import time
import numpy as np
from cobaya.model import get_model
from cobaya.run import run

PACKAGES = "cobaya_packages"

BASE_PARAMS = {
    "logA": {"prior": {"min": 2.5, "max": 3.5}, "ref": 3.045, "proposal": 0.01, "drop": True, "latex": r"\log(10^{10}A_s)"},
    "As": {"value": "lambda logA: 1e-10*np.exp(logA)"},
    "ns": {"prior": {"min": 0.9, "max": 1.05}, "ref": 0.966, "proposal": 0.004},
    "H0": {"prior": {"min": 55, "max": 85}, "ref": 68.0, "proposal": 0.5},
    "ombh2": {"prior": {"min": 0.019, "max": 0.026}, "ref": 0.02237, "proposal": 0.0001},
    "omch2": {"prior": {"min": 0.09, "max": 0.15}, "ref": 0.1200, "proposal": 0.001},
    "tau": {"prior": {"min": 0.01, "max": 0.12}, "ref": 0.054, "proposal": 0.005},
    "mnu": 0.06,
    "omegam": None,  # derived
    "rdrag": None,   # derived
}

OMNU_H2 = 0.06 / 93.14  # massive neutrino density for sum m_nu = 0.06 eV


def model_params(model):
    p = dict(BASE_PARAMS)
    if model == "lcdm":
        return p
    if model == "vortex":
        p["astar"] = {"prior": {"min": 0.0, "max": 0.5}, "ref": 0.4, "proposal": 0.03, "drop": True}
        om = f"(ombh2 + omch2 + {OMNU_H2})/(H0/100)**2"
        p["w"] = {"value": f"lambda ombh2, omch2, H0, astar: -1 + (1 - {om})*astar**2", "derived": True}
        p["wa"] = {"value": "lambda astar: -3*astar**2", "derived": True}
        return p
    if model == "w0wa":
        p["w"] = {"prior": {"min": -2.0, "max": 0.0}, "ref": -0.85, "proposal": 0.03}
        p["wa"] = {"prior": {"min": -3.0, "max": 2.0}, "ref": -0.6, "proposal": 0.1}
        return p
    raise ValueError(model)


def info_for(sn, model):
    likes = {
        "planck_2018_lowl.TT": None,
        "planck_2018_lowl.EE": None,
        "planck_2018_highl_plik.TTTEEE_lite_native": None,
        "planck_2018_lensing.native": None,
        "bao.desi_dr2.desi_bao_all": None,
    }
    if sn != "none":
        likes[f"sn.{sn}"] = None
    extra = {"lens_potential_accuracy": 1, "num_massive_neutrinos": 1, "nnu": 3.044, "theta_H0_range": [20, 100]}
    if model != "lcdm":
        extra["dark_energy_model"] = "ppf"
    return {
        "theory": {"camb": {"extra_args": extra}},
        "likelihood": likes,
        "params": model_params(model),
        "packages_path": PACKAGES,
    }


def timing(sn="pantheonplus", model="vortex"):
    m = get_model(info_for(sn, model))
    pt = m.prior.reference()
    t = time.time()
    for _ in range(3):
        lp = m.logposterior(pt)
    print(f"{sn}/{model}: {(time.time() - t) / 3:.2f} s per evaluation, chi2 = {-2 * lp.loglike:.2f}")


def minimize(sn, model, start=None):
    info = info_for(sn, model)
    best_of = 2
    if start is not None:  # optional starting point "w0,wa" for w0waCDM, several restarts
        w0, wa = map(float, start.split(","))
        info["params"]["w"]["ref"] = {"dist": "norm", "loc": w0, "scale": 0.05}
        info["params"]["wa"]["ref"] = {"dist": "norm", "loc": wa, "scale": 0.15}
        best_of = 4
    info["sampler"] = {"minimize": {"method": "bobyqa", "best_of": best_of, "seed": 3}}
    info["output"] = f"planck_runs/{sn}_{model}" + ("_restart" if start else "")
    info["force"] = True
    t = time.time()
    upd, sampler = run(info)
    lines = open(info["output"] + ".minimum.txt").read().splitlines()
    res = dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))
    print("=" * 90)
    print(f"RESULT {sn} {model}  ({(time.time() - t) / 60:.1f} min)  chi2 = {res['chi2']:.3f}")
    for k, v in res.items():
        if k.startswith("chi2__") or k in ["H0", "omegam", "rdrag", "w", "wa", "A_planck"]:
            print(f"  {k:55s} {v:12.5f}")
    print("=" * 90)


if __name__ == "__main__":
    if sys.argv[1] == "timing":
        timing(*sys.argv[2:])
    else:
        minimize(*sys.argv[1:])
