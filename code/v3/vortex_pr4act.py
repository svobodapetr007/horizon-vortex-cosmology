"""
A_L-free CMB test: Planck PR4 high-l (CamSpec NPIPE) + joint ACT DR6 + Planck PR4 lensing (act_dr6_lenslike,
variant actplanck_baseline) + Planck 2018 low-l TT and EE + DESI DR2 BAO + DES-Dovekie (research, 26 Nov 2026).

Models (each started from its own Planck 2018 best fit on DESI + DES-Dovekie):
  lcdm      LCDM (CLASS)
  ppf3      v2 depth law, PPF, cap 3 (CLASS VTX)              -> A_L-free check of the v2.1 headline result
  ppf03     depth law, PPF, cap 0.3 (vtx_cap)
  braid03   depth law, cap 0.3, pure G3 braiding c = 0.40 (hi_class)
  ratppf    rational depth law, PPF (vtx_form = 1)
  ratbraid  rational depth law, pure G3 braiding c = 0.35 (hi_class, depth_form_smg = 1)
  hilcdm    LCDM through hi_class (validation of the hi_class pipeline against lcdm)
  w0wa      w0waCDM (CLASS CLP fluid + PPF; w0 in [-3, 0], wa in [-3, 2]) - the DESI reference model on the same data
vtx_cap / vtx_form and depth_cap_smg / depth_form_smg are research options of the local CLASS / hi_class builds.

Usage: python vortex_pr4act.py <model> [eval]      Output: planck_runs/pr4act/desdovekie_<model>.minimum.txt
"""
import sys

from cobaya.model import get_model
from cobaya.run import run

import vortex_hiclass_cobaya as hc
from vortex_planck_class import info_for

LIKES = {"planck_2018_lowl.TT": None, "planck_2018_lowl.EE": None, "planck_NPIPE_highl_CamSpec.TTTEEE": None,
         "act_dr6_lenslike.ACTDR6LensLike": {"variant": "actplanck_baseline", "lens_only": False},
         "bao.desi_dr2.desi_bao_all": None, "sn.desdovekie": None}


def mn(path):
    l = open(path).read().splitlines()
    return dict(zip(l[0].lstrip("#").split(), map(float, l[1].split())))


def build(model):
    base_model = "lcdm" if model in ("lcdm", "hilcdm") else ("wcdm" if model == "w0wa" else "vtx")
    info = info_for("desdovekie", base_model)
    info["likelihood"] = dict(LIKES)
    ea = info["theory"]["classy"]["extra_args"]
    start = {"lcdm": "planck_runs/class/desdovekie_lcdm.minimum.txt", "hilcdm": "planck_runs/class/desdovekie_lcdm.minimum.txt",
             "ppf3": "planck_runs/class/desdovekie_vtx.minimum.txt", "ppf03": "planck_runs/class_cap/desdovekie_vtx_cap0.3.minimum.txt",
             "braid03": "planck_runs/hiclass/desdovekie_braid0.40_cap0.3.minimum.txt",
             "ratppf": "planck_runs/class/desdovekie_vtx.minimum.txt", "w0wa": "planck_runs/class/desdovekie_lcdm.minimum.txt", "ratbraid": "planck_runs/class/desdovekie_vtx.minimum.txt"}[model]
    if model == "w0wa":
        info["params"]["wa_fld"] = {"prior": {"min": -3.0, "max": 2.0}, "ref": {"dist": "norm", "loc": -0.65, "scale": 0.05},
                                    "proposal": 0.05}
        info["params"]["w0_fld"] = dict(info["params"]["w0_fld"], ref={"dist": "norm", "loc": -0.82, "scale": 0.02})
    if model == "ppf03":
        ea["vtx_cap"] = 0.3
    if model == "ratppf":
        ea["vtx_form"] = 1
    if model in ("braid03", "ratbraid", "hilcdm"):
        for k in ("Omega_Lambda", "cs2_fld", "use_ppf", "fluid_equation_of_state", "tol_background_integration"):
            ea.pop(k, None)
        if model == "hilcdm":
            ea.update({"Omega_Lambda": 0, "Omega_fld": 0, "Omega_smg": -1, "gravity_model": "propto_omega",
                       "parameters_smg": "1., 0., 0., 0., 1.", "expansion_model": "lcdm", "expansion_smg": "0.7",
                       "skip_stability_tests_smg": "yes"})
        else:
            ea.update({"Omega_Lambda": 0, "Omega_fld": 0, "Omega_smg": -1, "gravity_model": "propto_omega",
                       "expansion_model": "depth", "braid_c": 0.40 if model == "braid03" else 0.35, "braid_m": 0.0,
                       "skip_stability_tests_smg": "no", "method_qs_smg": "fully_dynamic",
                       "pert_initial_conditions_smg": "ext_field_attr"})
            if model == "braid03":
                ea["depth_cap_smg"] = 0.3
            else:
                ea["depth_form_smg"] = 1
        info["theory"] = {"classy": {"class": hc.HiClassy, "extra_args": ea}}
    bf = mn(start)
    if model.startswith("rat"):
        bf["vtx_s"] = 0.13          # compressed rational-law best fit on DES-Dovekie (a* = 0.357)
    for k in ("logA", "n_s", "H0", "omega_b", "omega_cdm", "tau_reio") + (("vtx_s",) if base_model == "vtx" else ()):
        pr = info["params"][k]
        info["params"][k] = dict(pr, ref={"dist": "norm", "loc": bf[k], "scale": pr["proposal"] / 10})
    return info, bf


if __name__ == "__main__":
    model = sys.argv[1]
    info, bf = build(model)
    if "eval" in sys.argv[2:]:
        import time
        m = get_model(info)
        pt = {k: (bf[k] if k in bf else m.prior.reference()[i]) for i, k in enumerate(m.parameterization.sampled_params())}
        t = time.time(); lp = m.logposterior(pt)
        print(f"EVAL {model}: chi2 = {-2 * lp.loglike:.3f}  ({time.time() - t:.1f} s)  sampled = {list(pt)}")
        print("  " + "  ".join(f"{k}: {-2 * v:.3f}" for k, v in zip(m.likelihood.keys(), lp.loglikes)))
        sys.exit()
    info["sampler"] = {"minimize": {"method": "bobyqa", "best_of": 2, "seed": 3}}
    info["output"] = f"planck_runs/pr4act/desdovekie_{model}"
    info["force"] = True
    run(info)
    res = mn(info["output"] + ".minimum.txt")
    print(f"RESULT pr4act {model}: chi2 = {res['chi2']:.3f}" + (f"  vtx_s = {res['vtx_s']:.4f}" if "vtx_s" in res else ""))
