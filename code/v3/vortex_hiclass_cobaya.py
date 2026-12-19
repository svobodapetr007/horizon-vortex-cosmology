"""
Full Planck 2018 + DESI DR2 + SN fits of the BRAIDED depth law with hi_class (research, 26 Nov 2026; not in the paper).

Same likelihoods, priors and neutrino settings as vortex_planck_class.py (model "vtx"), but the theory code is
hi_class (patched with the "depth" expansion model, see vortex_hiclass_braiding.py) with pure G3 braiding
alpha_B = c Omega_DE (gravity_model propto_omega, x_K = 1, x_M = x_T = 0), c held fixed per run.
Cobaya's classy theory is reused; only the Python module it calls is swapped for hiclassy, and two convenience
inputs are translated: vtx_s -> expansion_smg = "0.69, vtx_s, 1." and braid_c -> parameters_smg.
Every restart starts from the PPF depth-law best fit on the same data.

Usage: python vortex_hiclass_cobaya.py <sn> <c> [<x_m> [<Delta>]]
Output: planck_runs/hiclass/<sn>_braid<c>[_m<x_m>][_cap<Delta>].minimum.txt
(x_m: alpha_M = x_m Omega_DE, running Planck mass with alpha_T = 0; default 0)
"""
import json
import os
import sys
import types

import hiclassy
from cobaya.run import run
from cobaya.theories.classy import classy as CobayaClassy

from vortex_planck_class import info_for


_STATIC = {"output", "lensing", "non_linear", "l_max_scalars", "P_k_max_1/Mpc", "N_ur", "N_ncdm", "m_ncdm",
           "Omega_Lambda", "Omega_fld", "Omega_smg", "gravity_model", "expansion_model", "skip_stability_tests_smg",
           "method_qs_smg", "pert_initial_conditions_smg", "depth_form_smg", "braid_m"}


class _HiClassBridge(hiclassy.HiClass):
    def set(self, *pars, **kars):
        d = {}
        for p in pars:
            d.update(p)
        d.update(kars)
        # Pre-registered dynamic braiding (1 Dec 2026): braid_c = "dynamic" -> c = 1.5 c_min(a*^2) = 9 a*^2 / (6 a*^2 + 2.5)
        # "dynamic:<beta>" (7 Dec 2026, beta scan): c = beta c_min(a*^2) = beta 6 a*^2 / (6 a*^2 + 2.5); "dynamic" = beta 1.5
        bc = d.get("braid_c")
        if isinstance(bc, str) and bc.startswith("dynamic"):
            s = float(d["vtx_s"]); beta = float(bc.split(":")[1]) if ":" in bc else 1.5
            d["braid_c"] = 9 * s / (6 * s + 2.5) if beta == 1.5 else beta * 6 * s / (6 * s + 2.5)
        # Proposal log (1 Dec 2026): if VORTEX_PROPOSAL_LOG is set, every point is appended (and fsync'ed) BEFORE the
        # computation, so a segfault leaves the crashing input as the last line, ready to replay under ASan.
        logf = os.environ.get("VORTEX_PROPOSAL_LOG")
        if logf:
            with open(logf, "a") as fh:
                fh.write(json.dumps({k: (v if isinstance(v, (int, float, str)) else str(v)) for k, v in d.items()
                                     if k not in _STATIC}) + "\n")
                fh.flush(); os.fsync(fh.fileno())
        if "vtx_s" in d:
            d["expansion_smg"] = f"0.69, {d.pop('vtx_s')}, 1."
        if "braid_c" in d:
            d["parameters_smg"] = f"1., {d.pop('braid_c')}, {d.pop('braid_m', 0.0)}, 0., 1."
        return super().set(d)


shim = types.ModuleType("classy_hi")
shim.Class = _HiClassBridge
shim.CosmoComputationError = hiclassy.CosmoComputationError
shim.CosmoSevereError = hiclassy.CosmoSevereError
shim.__version__ = "3.3.4"


class HiClassy(CobayaClassy):
    def initialize(self):
        super().initialize()
        self.classy_module = shim
        self.classy = shim.Class()


if __name__ == "__main__":
    sn, c = sys.argv[1], float(sys.argv[2])
    xm = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    cap = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0   # high-z cap Delta (depth_cap_smg)
    info = info_for(sn, "vtx")
    ea = info["theory"]["classy"]["extra_args"]
    for k in ("Omega_Lambda", "cs2_fld", "use_ppf", "fluid_equation_of_state", "tol_background_integration"):
        ea.pop(k, None)
    ea.update({"Omega_Lambda": 0, "Omega_fld": 0, "Omega_smg": -1, "gravity_model": "propto_omega",
               "expansion_model": "depth", "braid_c": c, "braid_m": xm, "depth_cap_smg": cap, "skip_stability_tests_smg": "no",
               "method_qs_smg": "fully_dynamic", "pert_initial_conditions_smg": "ext_field_attr"})
    info["theory"] = {"classy": {"class": HiClassy, "extra_args": ea}}
    ppf_file = f"planck_runs/class/{sn}_vtx.minimum.txt" if sn != "none" else "planck_runs/class_v2/none_vtx.minimum.txt"
    lines = open(ppf_file).read().splitlines()
    bf = dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))
    for k in ("logA", "n_s", "H0", "omega_b", "omega_cdm", "tau_reio", "vtx_s"):
        pr = info["params"][k]
        info["params"][k] = dict(pr, ref={"dist": "norm", "loc": bf[k], "scale": pr["proposal"] / 10})
    info["sampler"] = {"minimize": {"method": "bobyqa", "best_of": 2, "seed": 3}}
    info["output"] = f"planck_runs/hiclass/{sn}_braid{c:.2f}" + (f"_m{xm:+.2f}" if xm else "") + (f"_cap{cap:g}" if cap != 3.0 else "")
    info["force"] = True
    run(info)
    lines = open(info["output"] + ".minimum.txt").read().splitlines()
    res = dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))
    print(f"RESULT {sn} braid c = {c}: chi2 = {res['chi2']:.3f}  vtx_s = {res['vtx_s']:.4f}  sigma8 = {res.get('sigma8', float('nan')):.4f}"
          f"  H0 = {res['H0']:.2f}   (PPF depth law {bf['chi2']:.3f})")
