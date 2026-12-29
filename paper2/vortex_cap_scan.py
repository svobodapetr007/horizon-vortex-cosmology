"""
Scan of the high-z cap Delta of the depth law on the compressed likelihood (research, 26 Nov 2026; not in the paper).

    w(z) = -1 + Delta tanh(s [k - Om (1+z)^3] / Delta)
Same compressed likelihood as vortex_full_tests.py (SNe + DESI DR2 BAO (Table IV) + Planck distance priors +
15 chronometers); rho_DE integrated numerically on a grid in ln(1+z).
 1. k = 1, Delta = 0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1: Delta chi2 vs LCDM, best s, DESI BAO chi2.
 2. k free at Delta = 3, 0.5, 0.3: best k (does the k ~ 1.3 lean disappear with a gentle cap?).
 3. Delta free (k = 1): a two-parameter law (s, Delta), compared with w0waCDM (also two parameters).

Usage: python vortex_cap_scan.py      Output: planck_runs/cap_scan.txt (printed)
"""
import numpy as np

import vortex_full_tests as ft
import vortex_ratio_derivation  # noqa: F401

U = np.linspace(0.0, np.log(1 + 1e8), 6001)
ZZ = np.expm1(U)
_base = ft.make_E


def E_cap(z, om, h, s2, k, D):
    w = -1 + D * np.tanh(s2 * (k - om * (1 + ZZ) ** 3) / D)
    f = 3 * (1 + w)
    lnrho = np.r_[0.0, np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(U))]
    rde = np.exp(np.interp(np.log1p(z), U, lnrho))
    orr = ft.omega_r(h)
    e2 = om * (1 + z) ** 3 + orr * (1 + z) ** 4 + (1 - om - orr) * rde
    return np.sqrt(np.where(e2 > 0, e2, np.nan))


def make_E(model):
    if model.startswith("capk"):            # capk<D>: params s, k
        D = float(model[4:])
        return lambda z, om, h, s2, k: E_cap(z, om, h, s2, k, D)
    if model == "capfree":                  # params s, Delta
        return lambda z, om, h, s2, D: E_cap(z, om, h, s2, 1.0, D)
    if model.startswith("cap"):             # cap<D>: param s
        D = float(model[3:])
        return lambda z, om, h, s2: E_cap(z, om, h, s2, 1.0, D)
    return _base(model)


ft.make_E = make_E
SCAN = [0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1]
KCAPS = [3.0, 0.5, 0.3]
for D in SCAN:
    ft.MODELS[f"cap{D}"] = ([[0.13], [0.09], [0.2]], lambda om, p: 0 <= p[0] < 1.0)
    ft.N_EXTRA[f"cap{D}"] = 1
for D in KCAPS:
    ft.MODELS[f"capk{D}"] = ([[0.12, 1.0], [0.10, 1.3], [0.16, 0.9]], lambda om, p: 0 <= p[0] < 1.0 and 0.3 < p[1] < 3.0)
    ft.N_EXTRA[f"capk{D}"] = 2
ft.MODELS["capfree"] = ([[0.13, 0.5], [0.2, 0.3], [0.11, 2.0]], lambda om, p: 0 <= p[0] < 1.0 and 0.03 < p[1] < 10.0)
ft.N_EXTRA["capfree"] = 2

if __name__ == "__main__":
    cc = ft.load_cc()
    for label, loader in [("DES-Dovekie", ft.load_dovekie), ("Pantheon+", ft.load_pantheon),
                          ("Union3", ft.load_union3), ("No SNe", lambda: None)]:
        sn = loader()
        c0 = ft.fit("LCDM", ft.build_chi2("LCDM", sn, cc)).fun
        cw = ft.fit("w0waCDM", ft.build_chi2("w0waCDM", sn, cc)).fun
        print(f"\n{label}: LCDM chi2 = {c0:.2f}; w0waCDM {c0 - cw:+.2f}", flush=True)
        row = []
        for D in SCAN:
            chi = ft.build_chi2(f"cap{D}", sn, cc); r = ft.fit(f"cap{D}", chi)
            row.append(f"{D}: {c0 - r.fun:+.2f} (s={r.x[4]:.3f}, BAO {chi(r.x, parts=True)[1]['BAO']:.2f})")
        print("  1. k = 1, Delta scan:  " + " | ".join(row), flush=True)
        row = []
        for D in KCAPS:
            r = ft.fit(f"capk{D}", ft.build_chi2(f"capk{D}", sn, cc))
            row.append(f"Delta {D}: k = {r.x[5]:.2f}, s = {r.x[4]:.3f}, {c0 - r.fun:+.2f}")
        print("  2. k free:  " + " | ".join(row), flush=True)
        r = ft.fit("capfree", ft.build_chi2("capfree", sn, cc))
        print(f"  3. Delta free: Delta = {r.x[5]:.3f}, s = {r.x[4]:.3f}, {c0 - r.fun:+.2f}  (w0waCDM {c0 - cw:+.2f}, same number of parameters)",
              flush=True)
