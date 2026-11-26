"""
Full Planck 2018 + DESI DR2 + SN fits with the MODIFIED CLASS v3.4.2 (class_patch/, installed as classy):
  lcdm    : standard (reference in the same code)
  vortex  : vortex law as a PPF fluid, w0 = -1 + (1-Om) a*^2, wa = -3 a*^2
  vtxk    : depth law with free ratio k, 1 + w = s (k - Om a^-3)
  vtx     : depth law w = -1 + s (1 - Om a^-3) (CLASS fluid VTX, smooth cap 1+w >= -3)
  wcdm    : constant w (one extra parameter; PPF fluid)                                  (v2.1, Section 5.3)
  thaw    : calibrated thawing quintessence, CPL with wa = -1.58 (1 + w0), w0 >= -1      (v2.1, Section 5.3)
            (de Putter & Linder 2008; one extra parameter; PPF fluid)
  ide     : cdm -> fld conversion, rate ide_Gamma * H0 * SFRD-shape, non-phantom fluid
            w(a) = w0_fld + wa_fld (1-a) with w0_fld > -1 and 1 + w0_fld + wa_fld = dw > 0
            (exploratory, not used in the v2 paper)
Same likelihoods as vortex_planck_full.py (v1, CAMB).  Paper v2: Sections 5.3 and 5.5.
Usage: python vortex_planck_class.py <sn> <model> [timing]     <sn>: desdovekie | pantheonplus | union3 | none
Output: planck_runs/class/<sn>_<model>.minimum.txt
"""
import sys
import time
from cobaya.model import get_model
from cobaya.run import run

PACKAGES = "cobaya_packages"
BASE = {
    "logA": {"prior": {"min": 2.5, "max": 3.5}, "ref": 3.045, "proposal": 0.01, "drop": True},
    "A_s": {"value": "lambda logA: 1e-10*np.exp(logA)"},
    "n_s": {"prior": {"min": 0.9, "max": 1.05}, "ref": 0.967, "proposal": 0.004},
    "H0": {"prior": {"min": 55, "max": 85}, "ref": 68.0, "proposal": 0.5},
    "omega_b": {"prior": {"min": 0.019, "max": 0.026}, "ref": 0.0224, "proposal": 0.0001},
    "omega_cdm": {"prior": {"min": 0.09, "max": 0.15}, "ref": 0.1195, "proposal": 0.001},
    "tau_reio": {"prior": {"min": 0.01, "max": 0.12}, "ref": 0.055, "proposal": 0.005},
    "sigma8": None, "rs_drag": None,
}
OMNU_H2 = 0.06 / 93.14


def params(model):
    p = dict(BASE)
    if model == "vortex":
        p["astar"] = {"prior": {"min": 0.0, "max": 0.5}, "ref": 0.41, "proposal": 0.03, "drop": True}
        om = f"(omega_b + omega_cdm + {OMNU_H2})/(H0/100)**2"
        p["w0_fld"] = {"value": f"lambda omega_b, omega_cdm, H0, astar: -1 + (1 - {om})*astar**2", "derived": True}
        p["wa_fld"] = {"value": "lambda astar: -3*astar**2", "derived": True}
    if model == "wcdm":
        p["w0_fld"] = {"prior": {"min": -3.0, "max": 0.0}, "ref": {"dist": "norm", "loc": -0.97, "scale": 0.02}, "proposal": 0.02}
        p["wa_fld"] = 0.0
    if model == "thaw":
        p["w0_fld"] = {"prior": {"min": -1.0, "max": -0.3}, "ref": {"dist": "norm", "loc": -0.93, "scale": 0.02}, "proposal": 0.02}
        p["wa_fld"] = {"value": "lambda w0_fld: -1.58*(1 + w0_fld)", "derived": True}
    if model in ("vtx", "vtxk"):
        # depth law: 1 + w = s (1 - Om a^-3), i.e. T(a)/R_H = rho_m(a)/rho_c0 (s = a*^2)
        p["vtx_s"] = {"prior": {"min": 0.0, "max": 0.5}, "ref": {"dist": "norm", "loc": 0.11, "scale": 0.01}, "proposal": 0.01}
    if model == "vtxk":
        # free-ratio test: 1 + w = s (k - Om a^-3); k = 1 is the depth-law lock.
        p["vtx_k"] = {"prior": {"min": 0.3, "max": 3.0}, "ref": {"dist": "norm", "loc": 1.0, "scale": 0.1}, "proposal": 0.1}
    if model == "ide":
        # Gamma <= 0.45: larger values convert more energy than all of today's dark energy for the relevant w
        # (CLASS then has no shooting solution); the data region found in exploratory runs is Gamma ~ 0.24
        p["ide_Gamma"] = {"prior": {"min": 0.0, "max": 0.45}, "ref": {"dist": "norm", "loc": 0.24, "scale": 0.02}, "proposal": 0.02}
        p["w0_fld"] = {"prior": {"min": -0.999, "max": -0.6}, "ref": {"dist": "norm", "loc": -0.90, "scale": 0.01}, "proposal": 0.01}
        # dw = 1 + w(a->0) sampled in log10 so the w -> -1 edge is smooth for the minimizer
        p["log10dw"] = {"prior": {"min": -4.0, "max": -0.5}, "ref": {"dist": "norm", "loc": -2.3, "scale": 0.1}, "proposal": 0.1, "drop": True}
        for k, v in {"logA": 3.044, "n_s": 0.967, "H0": 68.1, "omega_b": 0.0224, "omega_cdm": 0.1193, "tau_reio": 0.055}.items():
            p[k] = dict(p[k], ref={"dist": "norm", "loc": v, "scale": p[k]["proposal"] / 4})
        p["wa_fld"] = {"value": "lambda log10dw, w0_fld: 10**log10dw - 1 - w0_fld", "derived": True}
    return p


def info_for(sn, model):
    likes = {"planck_2018_lowl.TT": None, "planck_2018_lowl.EE": None,
             "planck_2018_highl_plik.TTTEEE_lite_native": None, "planck_2018_lensing.native": None,
             "bao.desi_dr2.desi_bao_all": None}
    if sn != "none":
        likes[f"sn.{sn}"] = None
    extra = {"N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06}
    if model != "lcdm":
        extra.update({"Omega_Lambda": 0, "cs2_fld": 1, "use_ppf": "yes" if model in ("vortex", "vtx", "vtxk", "wcdm", "thaw") else "no"})
    if model in ("vtx", "vtxk"):
        extra.update({"fluid_equation_of_state": "VTX", "tol_background_integration": 1e-13})
    return {"theory": {"classy": {"extra_args": extra}}, "likelihood": likes,
            "params": params(model), "packages_path": PACKAGES}


if __name__ == "__main__":
    sn, model = sys.argv[1], sys.argv[2]
    gamma_fixed = None
    if len(sys.argv) > 3 and sys.argv[3].startswith("G="):     # profile: fix the conversion amplitude
        gamma_fixed = float(sys.argv[3][2:])
    if len(sys.argv) > 3 and sys.argv[3] == "timing":
        m = get_model(info_for(sn, model)); pt = m.prior.reference()
        t = time.time(); lp = m.logposterior(pt); t1 = time.time() - t
        t = time.time(); lp = m.logposterior(pt); print(f"{sn}/{model}: first {t1:.1f}s, then {time.time()-t:.1f}s per eval, chi2 = {-2*lp.loglike:.2f}")
        sys.exit()
    info = info_for(sn, model)
    tag = ""
    if gamma_fixed is not None:
        info["params"]["ide_Gamma"] = gamma_fixed
        tag = f"_G{gamma_fixed:.3f}"
    best_of = 2
    if model in ("wcdm", "thaw"):
        # Both models contain LCDM (w = -1), so start every restart from the LCDM best fit on the same data:
        # the minimum can then not end above LCDM. Started from the generic reference point, BOBYQA stopped
        # up to 1.2 in chi2 above LCDM for wCDM.
        lc_file = f"planck_runs/class/{sn}_lcdm.minimum.txt" if sn != "none" else "planck_runs/class_v2/none_lcdm.minimum.txt"
        lines = open(lc_file).read().splitlines()
        bf = dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))
        for k in ("logA", "n_s", "H0", "omega_b", "omega_cdm", "tau_reio"):
            info["params"][k] = dict(info["params"][k], ref={"dist": "norm", "loc": bf[k], "scale": info["params"][k]["proposal"] / 10})
        best_of = 4
    info["sampler"] = {"minimize": {"method": "bobyqa", "best_of": best_of, "seed": 3}}
    info["output"] = f"planck_runs/class/{sn}_{model}{tag}"
    info["force"] = True
    t = time.time(); run(info)
    lines = open(info["output"] + ".minimum.txt").read().splitlines()
    res = dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))
    print(f"RESULT {sn} {model} ({(time.time()-t)/60:.1f} min) chi2 = {res['chi2']:.3f} " +
          f"G={gamma_fixed} " + " ".join(f"{k}={res[k]:.4f}" for k in ("H0", "sigma8", "ide_Gamma", "w0_fld", "wa_fld", "astar", "vtx_s", "vtx_k") if k in res))
