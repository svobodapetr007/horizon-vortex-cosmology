"""
ISW-lensing amplitude over the Chain 2 posterior (research, 7 Dec 2026).

Proxy (as in vortex_hiclass_isw.py): the temperature x CMB-lensing cross-spectrum C_l^{T phi}, l = 2-100, which at
low l is the late-ISW x lensing correlation (positive for decaying potentials, LCDM-like; negative for growing, as in
the excluded cubic Galileon). CLASS/hi_class do not give the temperature x galaxy spectrum, so this is a proxy for the
galaxy-ISW test (lensing kernel peaks at z ~ 2, galaxy samples at z < 1), not the measured observable.

For N thinned Chain 2 draws (seed 77): hi_class braided (dynamic c, chain settings) and CLASS PPF (unbraided, same
parameters). Reference: CLASS LCDM at the LCDM best fit. Template amplitude
    A = sum_l w_l C_l C_l^ref / sum_l w_l (C_l^ref)^2,   w_l = (2l+1) / (C_l^TT C_l^pp + (C_l^Tp)^2)   (ref spectra)
reported as A_braid/PPF (same parameters: the braiding effect) and A_braid/LCDM (vs the LCDM expectation), plus
band ratios and a sign check. Usage: python vortex_isw_posterior.py <part> <nparts> [N=100]
Output: planck_runs/mcmc/isw_ratbraid_<part>.txt
"""
import sys

import numpy as np
import classy

import vortex_hiclass_cobaya as hc
from vortex_pr4act import build

part, nparts = int(sys.argv[1]), int(sys.argv[2]); N = int(sys.argv[3]) if len(sys.argv) > 3 else 100
L = 100
OUT = {"output": "tCl lCl", "l_max_scalars": 200, "lensing": "no"}
ea_hi = dict(build("ratbraid")[0]["theory"]["classy"]["extra_args"], braid_c="dynamic")
ea_cl = dict(build("ratppf")[0]["theory"]["classy"]["extra_args"], vtx_form=1)
ea_lc = dict(build("lcdm")[0]["theory"]["classy"]["extra_args"])
for e in (ea_hi, ea_cl, ea_lc):
    for k in ("non_linear", "P_k_max_1/Mpc"):
        e.pop(k, None)


def spectra(cls, ea, p):
    c = cls(); c.set(dict(ea, **OUT, **p)); c.compute(); r = c.raw_cl(200); c.struct_cleanup()
    return r["tt"][2:L + 1], r["pp"][2:L + 1], r["tp"][2:L + 1]


b = {}
for line in open("planck_runs/pr4act/polish_lcdm.txt"):
    if not line.startswith("#"):
        k, v = line.split(); b[k] = float(v)
ref_p = {"A_s": 1e-10 * np.exp(b["logA"]), "n_s": b["n_s"], "omega_b": b["omega_b"], "omega_cdm": b["omega_cdm"],
         "tau_reio": b["tau_reio"], "H0": b["H0"]}
tt, pp, tp_ref = spectra(classy.Class, ea_lc, ref_p)
ell = np.arange(2, L + 1); w = (2 * ell + 1) / (tt * pp + tp_ref ** 2)
amp = lambda tp, ref: np.sum(w * tp * ref) / np.sum(w * ref ** 2)

names = open("planck_runs/mcmc/ratbraid_final_samples.txt").readline().lstrip("# ").split()
S = np.loadtxt("planck_runs/mcmc/ratbraid_final_samples.txt"); col = {n: i for i, n in enumerate(names)}
idx = np.random.default_rng(77).choice(len(S), N, p=S[:, 0] / S[:, 0].sum())
with open(f"planck_runs/mcmc/isw_ratbraid_{part}.txt", "w") as fh:
    fh.write("# row a2 c A_braid/PPF A_braid/LCDM A_PPF/LCDM band2-10_br/PPF band11-30 band31-100 sign_l2-100\n")
    for j in range(part, N, nparts):
        r = idx[j]; s = S[r, col["vtx_s"]]
        p = {"A_s": 1e-10 * np.exp(S[r, col["logA"]]), "n_s": S[r, col["n_s"]], "omega_b": S[r, col["omega_b"]],
             "omega_cdm": S[r, col["omega_cdm"]], "tau_reio": S[r, col["tau_reio"]],
             "100*theta_s": S[r, col["theta_s_100"]], "vtx_s": s}
        tph = spectra(hc.shim.Class, ea_hi, p)[2]; tpp = spectra(classy.Class, ea_cl, p)[2]
        band = lambda lo, hi: tph[lo - 2:hi - 1].sum() / tpp[lo - 2:hi - 1].sum()
        sign = "+" if np.all(tph > 0) else ("-" if np.all(tph < 0) else "mixed")
        fh.write(f"{r} {s:.5f} {9 * s / (6 * s + 2.5):.4f} {amp(tph, tpp):.4f} {amp(tph, tp_ref):.4f} {amp(tpp, tp_ref):.4f} "
                 f"{band(2, 10):.4f} {band(11, 30):.4f} {band(31, 100):.4f} {sign}\n"); fh.flush()
print(f"ISW part {part} done")
