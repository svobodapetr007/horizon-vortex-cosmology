#!/usr/bin/env python3
"""
vortex_variant2_bounded_test.py  (paper v2, Section 5.2)
======================================================
Variant 2 (bounded depth law, instantaneous matter FRACTION Omega_m(z) = rho_m / (rho_m + rho_DE)):

    w_V2(z) = -1 + s * [Omega_crit - Omega_m(z)]

Compared on Pantheon+ (1,580 SNe, full cov) + DESI DR2 BAO + Planck R_CMB (compressed) against
LCDM, the v1 linear law, the v2 depth law, Variant 2 at Omega_crit = 0.50 / 0.60 and free Omega_crit.

Notes:
  - reads the local Pantheon+SH0ES files fetched by fetch_data.sh (nothing is downloaded here)
  - Nelder-Mead with tight tolerances and restarts from the previous optimum (the default 200*n iterations
    are not converged for these 3-4 parameter fits)
  - prints AIC-style penalties and a Variant-2 profile in Omega_crit
Output: planck_runs/variant2_bounded.txt
"""

import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

C_LIGHT = 299792.458  # km/s
DATA_DIR = "./pantheon_data"

DESI_DR2_ISO = (0.295, 7.942, 0.075)
DESI_DR2_ANISO = [
    (0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
    (0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
    (0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
    (1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
    (1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
    (2.330, 38.988, 0.531,  8.632, 0.101, -0.431),
]

Z_CMB, R_CMB_OBS, R_CMB_ERR = 1089.80, 1.7502, 0.0046
OMEGA_R_H2 = 2.469e-5 * (1.0 + 0.2271 * 3.044)


def load_pantheon():
    npz_cache = os.path.join(DATA_DIR, "pantheon_cov_cache.npz")
    if not os.path.exists(npz_cache):
        import vortex_pantheon  # builds the cache from the local Pantheon+SH0ES files
        return vortex_pantheon.load_or_download_pantheon()
    c = np.load(npz_cache)
    return c["z_hd"], c["z_hel"], c["mu_obs"], c["cov_hubble"]


def solve_variant2_rho_de(z_eval, omega_m, s_val, om_crit, h_val=0.674):
    """d ln f_DE / d ln(1+z) = 3 (1 + w) = 3 s [om_crit - Omega_m(z)],  f_DE(0) = 1."""
    omega_r = OMEGA_R_H2 / (h_val ** 2)
    omega_de0 = 1.0 - omega_m - omega_r
    x_eval = np.log1p(z_eval)

    def rhs(x, y):
        rho_m = omega_m * np.exp(3.0 * x)
        rho_de = omega_de0 * np.exp(np.clip(y[0], -500.0, 50.0))
        return [3.0 * s_val * (om_crit - rho_m / (rho_m + rho_de))]

    sol = solve_ivp(rhs, (0.0, float(x_eval.max())), [0.0], t_eval=x_eval,
                    method="RK45", rtol=1e-8, atol=1e-10)
    if not sol.success:
        return None
    return np.exp(np.clip(sol.y[0], -500.0, 50.0))


def build_evaluator(z_hd, z_hel, mu_obs, cov_hubble, h_val=0.674):
    cho_cov = cho_factor(cov_hubble, lower=True)
    ones_vec = np.ones_like(mu_obs)
    ones_cinv_ones = ones_vec @ cho_solve(cho_cov, ones_vec)

    z_grid = np.linspace(0.0, 2.40, 1201)
    gl_n, gl_w = np.polynomial.legendre.leggauss(64)
    z_hi_n = 0.5 * (Z_CMB - 2.40) * gl_n + 0.5 * (Z_CMB + 2.40)
    z_hi_w = 0.5 * (Z_CMB - 2.40) * gl_w
    z_all = np.concatenate([z_grid, z_hi_n])
    n_low = len(z_grid)
    omega_r = OMEGA_R_H2 / (h_val ** 2)

    def E_of(omega_m, f_low, f_hi):
        omega_de = 1.0 - omega_m - omega_r
        E_low = np.sqrt(omega_m * (1 + z_grid) ** 3 + omega_r * (1 + z_grid) ** 4 + omega_de * f_low)
        E_hi = np.sqrt(omega_m * (1 + z_hi_n) ** 3 + omega_r * (1 + z_hi_n) ** 4 + omega_de * f_hi)
        return E_low, E_hi

    def chi2_from_E(hrd, omega_m, E_low, E_hi):
        inv_E = 1.0 / E_low
        dz = z_grid[1] - z_grid[0]
        cum = np.zeros_like(z_grid)
        cum[1:] = np.cumsum(0.5 * (inv_E[:-1] + inv_E[1:]) * dz)

        d = mu_obs - 5.0 * np.log10((1.0 + z_hel) * np.interp(z_hd, z_grid, cum))
        cd = cho_solve(cho_cov, d)
        c2_sne = d @ cd - (ones_vec @ cd) ** 2 / ones_cinv_ones

        z_iso, dv_obs, dv_err = DESI_DR2_ISO
        dh = C_LIGHT / (hrd * np.interp(z_iso, z_grid, E_low))
        dm = C_LIGHT / hrd * np.interp(z_iso, z_grid, cum)
        c2_bao = ((dv_obs - (z_iso * dm ** 2 * dh) ** (1 / 3)) / dv_err) ** 2
        for (za, dmo, dme, dho, dhe, r) in DESI_DR2_ANISO:
            rm = (dmo - C_LIGHT / hrd * np.interp(za, z_grid, cum)) / dme
            rh = (dho - C_LIGHT / (hrd * np.interp(za, z_grid, E_low))) / dhe
            c2_bao += (rm ** 2 + rh ** 2 - 2 * r * rm * rh) / (1 - r ** 2)

        int_cmb = cum[-1] + np.sum(z_hi_w / E_hi)
        c2_cmb = ((R_CMB_OBS - np.sqrt(omega_m) * int_cmb) / R_CMB_ERR) ** 2
        return float(c2_sne + c2_bao + c2_cmb)

    def ok(hrd, om):
        return 9000.0 < hrd < 11500.0 and 0.15 < om < 0.45

    def eval_cpl(hrd, om, w0, wa):
        if not ok(hrd, om):
            return 1e10
        f = lambda z: (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))
        return chi2_from_E(hrd, om, *E_of(om, f(z_grid), f(z_hi_n)))

    def eval_depth(hrd, om, s):
        if not (ok(hrd, om) and 0.0 <= s <= 0.35):
            return 1e10
        f = lambda z: np.exp(np.clip(3 * s * np.log1p(z) - s * om * ((1 + z) ** 3 - 1), -500, 50))
        return chi2_from_E(hrd, om, *E_of(om, f(z_grid), f(z_hi_n)))

    def eval_v2(hrd, om, s, oc):
        if not (ok(hrd, om) and 0.0 <= s <= 5.0 and 0.35 <= oc <= 0.95):
            return 1e10
        f = solve_variant2_rho_de(z_all, om, s, oc, h_val)
        if f is None:
            return 1e10
        return chi2_from_E(hrd, om, *E_of(om, f[:n_low], f[n_low:]))

    return eval_cpl, eval_depth, eval_v2


def fit(fun, x0, restarts=3):
    """Nelder-Mead with restarts; parameters rescaled so the simplex is sensible for hrd ~ 1e4."""
    x0 = np.asarray(x0, float)
    scale = np.where(np.abs(x0) > 0, np.abs(x0), 0.1)
    g = lambda u: fun(u * scale)
    u = x0 / scale
    best = None
    for _ in range(restarts):
        r = minimize(g, u, method="Nelder-Mead",
                     options={"xatol": 1e-7, "fatol": 1e-5, "maxiter": 20000, "maxfev": 20000, "adaptive": True})
        if best is None or r.fun < best.fun - 1e-6:
            best = r
        u = r.x
    best.x = best.x * scale
    return best


def variant2_diagnostics(om, s, oc, h_val=0.674):
    z = np.linspace(0.0, 3.0, 601)
    f = solve_variant2_rho_de(z, om, s, oc, h_val)
    omega_de0 = 1.0 - om - OMEGA_R_H2 / h_val ** 2
    om_z = om * (1 + z) ** 3 / (om * (1 + z) ** 3 + omega_de0 * f)
    w = -1.0 + s * (oc - om_z)
    z_cross = float(np.interp(oc, om_z, z)) if om_z[0] < oc < om_z[-1] else float("nan")
    return z_cross, float(w[0]), float(np.interp(1.5, z, w)), -1.0 + s * (oc - 1.0), float(om_z[0])


if __name__ == "__main__":
    z_hd, z_hel, mu_obs, cov = load_pantheon()
    N = len(z_hd) + 13 + 1
    eval_cpl, eval_depth, eval_v2 = build_evaluator(z_hd, z_hel, mu_obs, cov)

    r_lcdm = fit(lambda p: eval_cpl(p[0], p[1], -1.0, 0.0), [10110.0, 0.310])
    r_w0wa = fit(lambda p: eval_cpl(p[0], p[1], p[2], p[3]), [10060.0, 0.315, -0.85, -0.5])
    r_lin = fit(lambda p: eval_cpl(p[0], p[1], -1 + (1 - p[1]) * p[2] ** 2, -3 * p[2] ** 2)
                if 0.0 <= p[2] <= 0.50 else 1e10, [10060.0, 0.313, 0.414])
    r_dep = fit(lambda p: eval_depth(p[0], p[1], p[2]), [10060.0, 0.314, 0.115])
    r_050 = fit(lambda p: eval_v2(p[0], p[1], p[2], 0.50), [10060.0, 0.314, 0.60])
    r_060 = fit(lambda p: eval_v2(p[0], p[1], p[2], 0.60), [10060.0, 0.314, 0.45])
    r_free = min((fit(lambda p: eval_v2(*p), [10060.0, 0.314, s0, oc0])
                  for s0, oc0 in [(0.5, 0.6), (0.3, 0.8), (1.0, 0.45)]), key=lambda r: r.fun)

    c0 = r_lcdm.fun
    print("=" * 112)
    print("VARIANT 2 (BOUNDED Omega_m(z)) vs DEPTH LAW & LINEAR LAW  (Pantheon+ + DESI DR2 + Planck R_CMB)")
    print("=" * 112)
    print(f"{'Model':<32} | {'k':>1} | {'chi2':>8} | {'dChi2':>7} | {'dAIC':>6} | {'Om_m':>6} | "
          f"{'s / a*':>7} | {'z_cross':>7} | {'w(0)':>7} | {'w(1.5)':>7} | {'w(inf)':>7}")
    print("-" * 112)
    row = lambda lab, k, chi, om, s, zc, w0, w15, wi: print(
        f"{lab:<32} | {k:1d} | {chi:8.2f} | {c0-chi:+7.2f} | {c0-chi-2*k:+6.2f} | {om:6.4f} | {s} | {zc} | "
        f"{w0:7.3f} | {w15:7.3f} | {wi}")
    row("Flat LCDM", 0, c0, r_lcdm.x[1], f"{'---':>7}", f"{'---':>7}", -1, -1, f"{-1:7.3f}")

    om, w0, wa = r_w0wa.x[1], r_w0wa.x[2], r_w0wa.x[3]
    row("w0waCDM (CPL, 2 free)", 2, r_w0wa.fun, om, f"{'---':>7}", f"{'---':>7}", w0, w0 + wa * 0.6, f"{w0+wa:7.3f}")

    om, a = r_lin.x[1], r_lin.x[2]
    w0, wa = -1 + (1 - om) * a ** 2, -3 * a ** 2
    row("v1 Linear Law (CPL lock)", 1, r_lin.fun, om, f"{a:7.4f}", f"{(1-om)/(2+om):7.3f}", w0, w0 + wa * 0.6, f"{w0+wa:7.3f}")

    om, s = r_dep.x[1], r_dep.x[2]
    row("v2 Depth Law (unbounded)", 1, r_dep.fun, om, f"{s:7.4f}", f"{om**(-1/3)-1:7.3f}",
        -1 + s * (1 - om), -1 + s * (1 - om * 2.5 ** 3), f"{'-inf':>7}")

    for lab, k, r, oc in [("Variant 2 (Om_crit = 0.50)", 1, r_050, 0.50),
                          ("Variant 2 (Om_crit = 0.60)", 1, r_060, 0.60),
                          (f"Variant 2 (free Om_c = {r_free.x[3]:.3f})", 2, r_free, r_free.x[3])]:
        om, s = r.x[1], r.x[2]
        zc, w0, w15, wi, _ = variant2_diagnostics(om, s, oc)
        row(lab, k, r.fun, om, f"{s:7.4f}", f"{zc:7.3f}", w0, w15, f"{wi:7.3f}")
    print("=" * 112)
    print("dAIC = dChi2 - 2k (positive = better than LCDM).  w(1.5) for CPL laws uses w0 + wa z/(1+z).")

    print("\nVariant 2 profile in Omega_crit (hrd, Om, s refit at each point):")
    print(f"  {'Om_crit':>7} | {'chi2':>8} | {'dChi2 vs LCDM':>13} | {'s':>6} | {'z_cross':>7} | {'w(0)':>7} | {'w(inf)':>7}")
    x = r_free.x[:3]
    for oc in [0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90]:
        r = fit(lambda p: eval_v2(p[0], p[1], p[2], oc), x, restarts=2)
        zc, w0, _, wi, _ = variant2_diagnostics(r.x[1], r.x[2], oc)
        print(f"  {oc:7.2f} | {r.fun:8.2f} | {c0-r.fun:+13.2f} | {r.x[2]:6.3f} | {zc:7.3f} | {w0:7.3f} | {wi:7.3f}")
