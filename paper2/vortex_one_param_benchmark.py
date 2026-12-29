"""
One-parameter dark-energy benchmark on the compressed likelihood (19 Dec 2026).

Referee question: does any reasonable one-parameter law do as well as the rational law against w0wa?
All models below have ONE dark-energy parameter (PEDE has none), fitted on the same compressed likelihood
(SNe + DESI DR2 BAO + Planck 2018 distance priors + 15 chronometers) for each SN choice.

  wCDM        constant w                                              (from vortex_one_param)
  thaw        calibrated thawing CPL, wa = -1.58 (1+w0), w0 >= -1      (de Putter & Linder 2008)
  v1, v2      the series' earlier laws (linear lock; depth law)
  rational    v3 law, w = -1 + 2a*^2 (1-u)/(1+u)
  PEDE        Li & Shafieloo 2019: rho_DE/rho_c0 = O_DE0 [1 - tanh(log10(1+z))]          (0 parameters)
  GEDE        Li & Shafieloo 2020 (arXiv:2001.05103, Eq. 4): rho_DE/rho_c0 =
              O_DE0 [1 - tanh(D log10((1+z)/(1+z_t)))] / [1 + tanh(D log10(1+z_t))],
              z_t from rho_DE(z_t) = Om (1+z_t)^3 (derived, not free); D in [-1, 10]
  K1..K4      Kessler, Escamilla, Pan & Di Valentino, arXiv:2504.00776, Eqs. 6-9, w(a) = w0 g(a):
              K1 g = 1 + sin(1-a);  K2 g = 1 + (1-a)/(a^2 + (1-a)^2);
              K3 g = 1 - a sin(1/a) + sin 1;  K4 g = 1 + (1-a) sin(1/(1-a))
  CPL-u, BA-u CPL and Barboza-Alcaniz with the crossing locked at the rational law's u = 1
              (same crossing, different shape): wa = -(1+w0)/(1-a_c), a_c = Om^(1/3);
              BA: w = w0 + wa z(1+z)/(1+z^2), wa = -(1+w0)(1+z_c^2)/(z_c(1+z_c))
For K1-K4, rho_DE/rho_DE0 = a^-3 exp(3 w0 G(a)), G(a) = int_a^1 g(a')/a' da', tabulated once.

Usage: python vortex_one_param_benchmark.py     Output: planck_runs/one_param_benchmark.txt
"""
import numpy as np
from scipy.optimize import brentq

import vortex_full_tests as ft
import vortex_one_param  # noqa: F401  (wCDM, thaw, form:matter)
import vortex_rational_law  # noqa: F401  (rational)

_base = ft.make_E
G_FUN = {
    "K1": lambda a: 1 + np.sin(1 - a),
    "K2": lambda a: 1 + (1 - a) / (a ** 2 + (1 - a) ** 2),
    "K3": lambda a: 1 - a * np.sin(1 / a) + np.sin(1.0),
    "K4": lambda a: 1 + np.where(a < 1, (1 - a) * np.sin(1 / np.maximum(1 - a, 1e-300)), 0.0),
}
A_GRID = np.linspace(5e-5, 1.0, 400001)
G_TAB = {}
for k, g in G_FUN.items():
    f = g(A_GRID) / A_GRID
    cum = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(A_GRID))])
    G_TAB[k] = cum[-1] - cum          # int_a^1


def rho_K(model, z, w0):
    a = 1 / (1 + np.asarray(z, float))
    G = np.interp(a, A_GRID, G_TAB[model])   # below 5e-5 DE is negligible; clamp
    return a ** -3 * np.exp(3 * w0 * G)


def gede_zt(om, ode, D):
    f = lambda zt: ode / (1 + np.tanh(D * np.log10(1 + zt))) - om * (1 + zt) ** 3
    return brentq(f, -0.9, 20)


def make_E(model):
    if model not in ("PEDE", "GEDE", "CPL-u", "BA-u") and model not in G_FUN:
        return _base(model)

    def E(z, om, h, *p):
        z = np.asarray(z, float)
        orr = ft.omega_r(h)
        ode = 1 - om - orr
        if model == "PEDE":
            de = ode * (1 - np.tanh(np.log10(1 + z)))
        elif model == "GEDE":
            D = p[0]
            try:
                zt = gede_zt(om, ode, D)
            except ValueError:
                return np.full_like(z, np.nan)
            de = ode * (1 - np.tanh(D * np.log10((1 + z) / (1 + zt)))) / (1 + np.tanh(D * np.log10(1 + zt)))
        elif model == "CPL-u":
            w0 = p[0]
            wa = -(1 + w0) / (1 - om ** (1 / 3))
            de = ode * ft.de_cpl(z, w0, wa)
        elif model == "BA-u":
            w0, zc = p[0], om ** (-1 / 3) - 1
            wa = -(1 + w0) * (1 + zc ** 2) / (zc * (1 + zc))
            de = ode * (1 + z) ** (3 * (1 + w0)) * (1 + z ** 2) ** (1.5 * wa)
        else:
            de = ode * rho_K(model, z, p[0])
        e2 = om * (1 + z) ** 3 + orr * (1 + z) ** 4 + de
        return np.sqrt(np.where(e2 > 0, e2, np.nan))
    return E


ft.make_E = make_E
ft.MODELS["PEDE"] = ([], lambda om, p: True)
ft.N_EXTRA["PEDE"] = 0
ft.MODELS["GEDE"] = ([[0.5], [1.0], [0.1], [2.0]], lambda om, p: -1 <= p[0] <= 10)
ft.N_EXTRA["GEDE"] = 1
for k in list(G_FUN) + ["CPL-u", "BA-u"]:
    ft.MODELS[k] = ([[-0.9], [-0.8], [-1.0], [-0.6]], lambda om, p: -3 < p[0] < 0)
    ft.N_EXTRA[k] = 1

NAMES = {"LCDM": "LCDM", "wCDM": "wCDM (constant w)", "thaw": "thawing, wa=-1.58(1+w0)",
         "Vortex 4D->3D": "v1 linear law", "form:matter": "v2 depth law", "rational": "RATIONAL (v3)",
         "PEDE": "PEDE (0 params)", "GEDE": "GEDE", "K1": "Kessler M1 sin(1-a)", "K2": "Kessler M2",
         "K3": "Kessler M3 a sin(1/a)", "K4": "Kessler M4", "CPL-u": "CPL, crossing at u=1",
         "BA-u": "BA, crossing at u=1", "w0waCDM": "w0waCDM (2 params, ref.)"}


def w_today(model, x):
    om, p = x[1], x[4:]
    if model == "rational":
        return -1 + 2 * p[0] * (1 - om) / (1 + om)
    if model in G_FUN:
        return p[0] * G_FUN[model](np.array(1.0 - 1e-9)).item()
    if model in ("wCDM", "thaw", "CPL-u", "BA-u", "w0waCDM"):
        return p[0]
    return np.nan


if __name__ == "__main__":
    cc = ft.load_cc()
    models = list(NAMES)
    out = ["Compressed: SNe + DESI DR2 BAO + Planck 2018 distance priors + 15 CC. "
           "dchi2 = chi2(LCDM) - chi2(model), positive favours the model. One DE parameter unless stated."]
    summary = {}
    for label, loader in [("DES-Dovekie", ft.load_dovekie), ("Pantheon+", ft.load_pantheon),
                          ("Union3", ft.load_union3), ("No SNe", lambda: None)]:
        sn = loader()
        res = {m: ft.fit(m, ft.build_chi2(m, sn, cc)) for m in models}
        c0 = res["LCDM"].fun
        out.append(f"\n== {label}")
        for m in sorted(models, key=lambda m: res[m].fun):
            r = res[m]
            par = ", ".join(f"{v:.3f}" for v in r.x[4:])
            out.append(f"  {NAMES[m]:28s} dchi2 {c0 - r.fun:+7.2f}  Om {r.x[1]:.4f}  p [{par}]  w0 {w_today(m, r.x):+.3f}")
            summary.setdefault(m, []).append(c0 - r.fun)
        print("\n".join(out[-len(models) - 1:]), flush=True)
    out.append("\nSummary dchi2 (Dovekie / Pantheon+ / Union3 / no SNe):")
    for m in sorted(models, key=lambda m: -summary[m][0]):
        out.append(f"  {NAMES[m]:28s} " + " / ".join(f"{v:+6.2f}" for v in summary[m]))
    txt = "\n".join(out)
    open("planck_runs/one_param_benchmark.txt", "w").write(txt + "\n")
    print("\n" + txt)
