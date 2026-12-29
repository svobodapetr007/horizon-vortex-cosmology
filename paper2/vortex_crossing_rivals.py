"""
Where does the rational law want to cross w = -1?  Compressed first look (19 Dec 2026).

Rival forms, all with the rational (tanh) shape and amplitude 2 a*^2:
  rational   w = -1 + 2a^2 (1-u)/(1+u),   u = Om(1+z)^3          (unity lock, v3; crossing at u = 1)
  ratk       w = -1 + 2a^2 (k-u)/(k+u)                           (free crossing u_c = k; 2 parameters)
             rho_DE ∝ [u/(k+u)^2]^(2a^2)  (analytic)
  rateq      w = -1 + 2a^2 (1-r)/(1+r),   r = rho_m/rho_DE        (equality lock: crossing at rho_m = rho_DE,
             no reference to rho_c0).  With y = ln r, x = ln(1+z): dy/dx = 3 + 6a^2 tanh(y/2), separable:
             x(y) = 2/(A^2-B^2) [A t - B ln(A cosh t + B sinh t)] + const,  t = y/2, A = 3, B = 6a^2.
Also a profile over fixed k (k grid), so the Delta chi2 cost of moving the crossing is explicit.
Compressed likelihood as in vortex_rational_law.py (SNe + DESI DR2 BAO + Planck 2018 distance priors + 15 CC).

Usage: python vortex_crossing_rivals.py     Output: planck_runs/crossing_rivals.txt
"""
import numpy as np

import vortex_full_tests as ft
import vortex_rational_law  # noqa: F401  (registers "rational", patches make_E)

_base = ft.make_E
KGRID = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0]


def rho_ratk(z, om, s2, k):
    u, u0 = om * (1 + z) ** 3, om
    return ((u / (k + u) ** 2) / (u0 / (k + u0) ** 2)) ** (2 * s2)


def x_of_y(y, s2):
    A, B = 3.0, 6.0 * s2
    t = y / 2
    lncosh_mix = np.logaddexp(t + np.log(A + B), -t + np.log(A - B)) - np.log(2)
    return 2 / (A * A - B * B) * (A * t - B * lncosh_mix)


def rho_rateq(z, om, orr, s2):
    """rho_DE/rho_c0 for the equality-locked law, by inverting x(y) on a grid."""
    y0 = np.log(om / (1 - om - orr))
    yg = np.linspace(y0, y0 + 4.6 * np.log(1 + np.max(z)) + 1, 6000)
    xg = x_of_y(yg, s2) - x_of_y(y0, s2)
    y = np.interp(np.log(1 + z), xg, yg)
    return om * (1 + z) ** 3 / np.exp(y)


def make_E(model):
    if model == "ratk" or model.startswith("ratk="):
        kfix = float(model.split("=")[1]) if "=" in model else None

        def E(z, om, h, s2, *k):
            kk = kfix if kfix is not None else k[0]
            orr = ft.omega_r(h)
            e2 = om * (1 + z) ** 3 + orr * (1 + z) ** 4 + (1 - om - orr) * rho_ratk(z, om, s2, kk)
            return np.sqrt(np.where(e2 > 0, e2, np.nan))
        return E
    if model == "rateq":
        def E(z, om, h, s2):
            orr = ft.omega_r(h)
            e2 = om * (1 + z) ** 3 + orr * (1 + z) ** 4 + rho_rateq(np.asarray(z, float), om, orr, s2)
            return np.sqrt(np.where(e2 > 0, e2, np.nan))
        return E
    return _base(model)


ft.make_E = make_E
ft.MODELS["ratk"] = ([[0.15, 1.0], [0.10, 0.7], [0.22, 1.4]], lambda om, p: 0 <= p[0] < 1.0 and 0.2 < p[1] < 5)
ft.N_EXTRA["ratk"] = 2
ft.MODELS["rateq"] = ([[0.15], [0.10], [0.22]], lambda om, p: 0 <= p[0] < 0.49)
ft.N_EXTRA["rateq"] = 1
for k in KGRID:
    ft.MODELS[f"ratk={k}"] = ([[0.15], [0.10], [0.22]], lambda om, p: 0 <= p[0] < 1.0)
    ft.N_EXTRA[f"ratk={k}"] = 1


def zc_eq(om, s2, orr=8.5e-5):
    """Crossing redshift of the equality-locked law (r = 1, i.e. y = 0)."""
    y0 = np.log(om / (1 - om - orr))
    return np.exp(x_of_y(0.0, s2) - x_of_y(y0, s2)) - 1


if __name__ == "__main__":
    # self-check: the equality ODE solution satisfies d ln rho/dx = 3(1+w) numerically
    zz = np.linspace(0, 3, 3001)
    rho = rho_rateq(zz, 0.31, 8.5e-5, 0.15)
    r = 0.31 * (1 + zz) ** 3 / rho
    lhs = np.gradient(np.log(rho), np.log(1 + zz))
    rhs = 6 * 0.15 * (1 - r) / (1 + r)
    out = [f"ODE self-check (equality law, Om 0.31, a*^2 0.15): max |dlnrho/dx - 3(1+w)| = "
           f"{np.max(np.abs(lhs - rhs)[5:-5]):.2e}; z_c = {zc_eq(0.31, 0.15):.3f}"]
    cc = ft.load_cc()
    out.append("Compressed: SNe + DESI DR2 BAO + Planck 2018 distance priors + 15 CC. dchi2 = chi2(LCDM) - chi2(model).")
    for label, loader in [("DES-Dovekie", ft.load_dovekie), ("Pantheon+", ft.load_pantheon),
                          ("Union3", ft.load_union3), ("No SNe", lambda: None)]:
        sn = loader()
        res = {m: ft.fit(m, ft.build_chi2(m, sn, cc)) for m in ["LCDM", "rational", "ratk", "rateq", "w0waCDM"]}
        c0 = res["LCDM"].fun
        rr, rk, re = res["rational"], res["ratk"], res["rateq"]
        out.append(f"\n== {label}")
        out.append(f"  unity lock  (rational) dchi2 {c0 - rr.fun:+6.2f}  a*^2 {rr.x[4]:.3f}  Om {rr.x[1]:.4f}  "
                   f"z_c {rr.x[1] ** (-1 / 3) - 1:.3f}")
        out.append(f"  equality lock (rateq)  dchi2 {c0 - re.fun:+6.2f}  a*^2 {re.x[4]:.3f}  Om {re.x[1]:.4f}  "
                   f"z_c {zc_eq(re.x[1], re.x[4]):.3f}")
        out.append(f"  free crossing (ratk)   dchi2 {c0 - rk.fun:+6.2f}  a*^2 {rk.x[4]:.3f}  k {rk.x[5]:.3f}  "
                   f"z_c {(rk.x[5] / rk.x[1]) ** (1 / 3) - 1:.3f}  (2 params)")
        out.append(f"  w0waCDM                dchi2 {c0 - res['w0waCDM'].fun:+6.2f}  (2 params)")
        prof = []
        for k in KGRID:
            f = ft.fit(f"ratk={k}", ft.build_chi2(f"ratk={k}", sn, cc))
            prof.append((k, f.fun, f.x[4], (k / f.x[1]) ** (1 / 3) - 1))
        cmin = min(p[1] for p in prof + [(None, rk.fun)])
        out.append("  profile over k (crossing at u = k):  k: chi2 - min  [a*^2, z_c]")
        out.append("   " + "  ".join(f"{k:.2f}:{c - cmin:5.2f}[{a:.2f},{zc:.2f}]" for k, c, a, zc in prof))
        print("\n".join(out[-7:]), flush=True)
    txt = "\n".join(out)
    open("planck_runs/crossing_rivals.txt", "w").write(txt + "\n")
    print("\n" + txt)
