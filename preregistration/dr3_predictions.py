"""
Frozen BAO predictions for DESI DR3 from the v3.0 posteriors (commit 9632f30: Planck PR4 CamSpec + Planck 2018 low-l + ACT DR6 /
PR4 lensing + DESI DR2 + DES-Dovekie; one massive neutrino of 0.06 eV, N_ur = 2.0328). 28 Dec 2026.
frozen(z, quantity) -> {model: (mean, covariance)} at any redshifts, always from the same 3000 posterior draws per model.
Usage: python dr3_predictions.py       Output: results/frozen_predictions.txt, results/frozen_predictions.npz
"""
import numpy as np
from scipy.interpolate import CubicSpline

from dr3_forecast import CD, CODE, HERE, fDE, ft, m, os, q, zq

MODELS = (("rational", "ratppf"), ("w0wa", "w0wa"), ("LCDM", "lcdm")); ZG = np.linspace(0, 3.6, 1801)


def draws(stem, z, quantity, n=3000):
    p = os.path.join(CODE, "v3", "planck_runs", "mcmc", stem + "_final_samples.txt.gz")
    if not os.path.exists(p): p = os.path.join(CODE, "planck_runs", "mcmc", stem + "_final_samples.txt")
    d = np.loadtxt(p); import gzip
    names = (gzip.open(p, "rt") if p.endswith("gz") else open(p)).readline().lstrip("# ").split(); g = lambda k: d[i, names.index(k)]
    out, zc = [], []
    for i in np.random.default_rng(3).choice(len(d), n, p=d[:, 0] / d[:, 0].sum()):
        h = g("H0") / 100; om = (g("omega_b") + g("omega_cdm") + .06 / 93.14) / h ** 2      # one 0.06 eV state, matter-like at z < 3.6
        orr = ft.OMEGA_G_H2 * (1 + .2271 * 2.0328) / h ** 2
        p_ = {"ratppf": ["vtx_s"], "w0wa": ["w0_fld", "wa_fld"], "lcdm": []}[stem]
        mod = {"ratppf": "rational", "w0wa": "w0wa", "lcdm": "LCDM"}[stem]
        E = np.sqrt(om * (1 + ZG) ** 3 + orr * (1 + ZG) ** 4 + (1 - om - orr) * fDE(mod, ZG, om, [g(k) for k in p_]))
        c = CubicSpline(ZG, 1 / E); k = ft.C / (100 * h) / g("rs_drag"); dm, dh = k * c.antiderivative()(z), k * c(z)
        out.append([a if t[1] == "M" else b if t[1] == "H" else (x * a * a * b) ** (1 / 3) for a, b, t, x in zip(dm, dh, quantity, z)])
        zc.append(om ** (-1 / 3) - 1)
    return np.array(out), np.array(zc)


def frozen(z, quantity):
    return {mod: (lambda v: (v.mean(0), np.cov(v.T)))(draws(stem, z, quantity)[0]) for mod, stem in MODELS}


if __name__ == "__main__":
    F = frozen(zq, q); e2 = np.sqrt(np.diag(CD)); e3 = e2 * np.sqrt(.6)
    np.savez(os.path.join(HERE, "results", "frozen_predictions.npz"), z=zq, quantity=np.array(q), **{f"{k}_{n}": v[i] for k, v in F.items() for i, n in enumerate(("mean", "cov"))})
    out = ["quantity      z     DR2 value  DR2 err  DR3 err*  rational law       w0waCDM            LCDM"]
    for i in range(len(zq)):
        out.append(f"{q[i]:11s} {zq[i]:.3f}  {m[i, 1]:9.3f}  {e2[i]:7.3f}  {e3[i]:7.3f}   " + "  ".join(f"{F[k][0][i]:7.3f}+-{F[k][1][i, i] ** .5:.3f} " for k in F))
    zc = draws("ratppf", zq, q)[1]; out.append(f"* DR2 error x sqrt(3/5), an assumption.   Locked crossing z_c = {zc.mean():.4f} +- {zc.std():.4f}")
    print("\n".join(out)); open(os.path.join(HERE, "results", "frozen_predictions.txt"), "w").write("\n".join(out) + "\n")
