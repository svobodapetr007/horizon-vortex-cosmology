"""
DES Y6 3x2pt (arXiv:2601.14559) against the dark-energy chains: lensing amplitude that a LCDM analysis would infer (research, 28 Dec 2026).
For a chain sample of model M and the LCDM model with the SAME omega_b, omega_cdm, H0, n_s, A_s (linear theory, CLASS / hi_class):
  shear:  S8_eff / S8_LCDM,same = sqrt(C_l^kk(M) / C_l^kk(LCDM)), four source bins (mean z of the paper), l = 50-1000, mean in ln l
  2x2pt:  gamma_t^2 / w measures the Weyl potential at the lenses: ratio of phi + psi at the lens-bin mean z, k = 0.05-0.3 / Mpc
Includes growth history, Sigma > 1 and distances of the model.  Usage: python vortex_des_y6_run.py <model> <part> <nparts> <N>   -> planck_runs/mcmc/desy6_<model>_<part>.npz
"""
import os
import sys
import numpy as np
import classy
from vortex_pr4act import build
BETA = float(os.environ.get("BETA", "1.5")); TAG = "" if BETA == 1.5 else f"_b{BETA:g}"; mod, part, n, N = sys.argv[1], *map(int, sys.argv[2:5]); ZG = np.linspace(.02, 2.5, 80); DZ = ZG[1] - ZG[0]; ell = np.geomspace(50, 1000, 25); ZS = (.414, .538, .846, 1.157); ZL = (.306, .624, .778, .903, 1.011)      # lens bin 2 unused by DES
ea = dict(build(mod)[0]["theory"]["classy"]["extra_args"]); el = dict(build("lcdm")[0]["theory"]["classy"]["extra_args"]); cls = classy.Class
if mod == "ratbraid": import vortex_hiclass_cobaya as hc; cls = hc.shim.Class; ea["braid_c"] = "dynamic"
for e in (ea, el): [e.pop(k, None) for k in ("non_linear", "P_k_max_1/Mpc")]


def run(C, e, p, wd):
    c = C(); c.set({**e, "output": "mTk,mPk", "z_max_pk": 2.55, "P_k_max_1/Mpc": 6., **p}); c.compute(); h = c.h(); chi = np.array([c.comoving_distance(z) for z in ZG]); H = np.array([c.Hubble(z) for z in ZG]); tr = [c.get_transfer(z) for z in ZG]; lk = np.log(tr[0]["k (h/Mpc)"] * h); T = np.array([t["phi"] + t["psi"] for t in tr])
    ns, As = p["n_s"], p["A_s"]; o = []
    for zs, s in zip(ZS, wd):
        nz = np.exp(-.5 * ((ZG - zs) / s) ** 2) * ZG; nz /= nz.sum(); q = np.array([np.sum(nz[i:] * (1 - chi[i] / chi[i:])) for i in range(len(ZG))]); cl = np.zeros(len(ell))
        for i in range(len(ZG)): k = (ell + .5) / chi[i]; ok = k < 5.9; cl += np.where(ok, (.5 * k ** 2 * q[i] * np.interp(np.log(k), lk, T[i])) ** 2 * chi[i] ** 2 / chi[i] ** 2 / H[i] * k ** -3 * (k / .05) ** (ns - 1), 0) * As * DZ
        o.append(cl)
    K = np.log(np.geomspace(.05, .3, 8)); w = [np.interp(K, lk, np.array([np.interp(z, ZG, T[:, j]) for j in range(len(lk))])) for z in ZL]; D = np.array([np.interp(K, lk, t["d_m"]) for t in tr]); Wz = np.array([np.interp(K, lk, x) for x in T]); r = np.array(o), np.array(w), c.sigma8(), c.Omega_m(), h, (Wz / D).mean(1); c.struct_cleanup(); return r


f = f"planck_runs/mcmc/{mod}_final_samples.txt"; nm = open(f).readline().lstrip("# ").split(); S = np.loadtxt(f); c = {x: i for i, x in enumerate(nm)}; idx = np.random.default_rng(611).choice(len(S), N, p=S[:, 0] / S[:, 0].sum())[part::n]; R = []
for r in idx:
    q = {k: S[r, c[k]] for k in ("n_s", "omega_b", "omega_cdm", "tau_reio")}; q["A_s"] = 1e-10 * np.exp(S[r, c["logA"]]); p = dict(q, **{"100*theta_s": S[r, c["theta_s_100"]]})
    if "vtx_s" in c: p["vtx_s"] = s = S[r, c["vtx_s"]]
    if mod == "ratbraid": p["braid_c"] = BETA * 6 * s / (6 * s + 2.5)
    if mod == "w0wa": p.update(w0_fld=S[r, c["w0_fld"]], wa_fld=S[r, c["wa_fld"]])
    row = [r]
    for wd in ((.2, .2, .2, .3), (.12, .12, .15, .2)) if r == idx[0] else ((.2, .2, .2, .3),):
        a = run(cls, ea, p, wd); b = run(classy.Class, el, dict(q, H0=100 * a[4]), wd); sh = np.sqrt(a[0] / b[0]).mean(1); wy = (a[1] / b[1]).mean(1)
        if r == idx[0]: print("Sigma(z) =", mod, BETA, "a2", np.round(S[r, c["vtx_s"]], 3) if "vtx_s" in c else "", {round(float(z), 2): round(float(x), 4) for z, x in list(zip(ZG, a[5] / b[5]))[:30:5]})
        if len(row) > 1: print("window check", part, np.round(sh - np.array(row[6:10]), 4)); break
        row += [a[2], S[r, c["sigma8"]], b[2], a[3], a[4], *sh, *wy]
    R.append(row); np.savez(f"planck_runs/mcmc/desy6_{mod}{TAG}_{part}.npz", R=np.array(R, float))
print("done", mod, part, np.round(R[0], 4))
