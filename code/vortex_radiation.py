"""
Radiation-corrected expansion test for the 4D-to-3D Horizon Vortex model.

Same data as vortex_pantheon.py (real Pantheon+ with full covariance, DESI DR2 BAO,
CMB shift parameter R), but E(z) now includes radiation (photons + 3.044 neutrino
species), which matters at recombination (z* ~ 1090) where the shift parameter R
is evaluated.

    Omega_r h^2 = 2.469e-5 * (1 + 0.2271 * N_eff)      (~4.18e-5 for N_eff = 3.044)
    E^2(z) = Omega_m (1+z)^3 + Omega_r (1+z)^4 + (1 - Omega_m - Omega_r) * f_DE(z)

The data only constrain H0 * r_d, not H0 itself, so h is fixed (default 0.674) to
set Omega_r; a sensitivity check with h = 0.73 is included.

The high-redshift CMB integral uses Gauss-Legendre quadrature in ln(1+z), which is
accurate for the steeply falling 1/E(z) integrand.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad

import vortex_pantheon as vp

C_LIGHT = vp.C_LIGHT
OMEGA_R_H2 = 2.469e-5 * (1.0 + 0.2271 * 3.044)

Z_GRID = vp.Z_GRID
Z_LO = Z_GRID[-1]
_gl_x, _gl_w = np.polynomial.legendre.leggauss(96)
_u_lo, _u_hi = np.log1p(Z_LO), np.log1p(vp.Z_CMB)
_U = 0.5 * (_u_hi - _u_lo) * _gl_x + 0.5 * (_u_hi + _u_lo)
Z_HIGH = np.expm1(_U)
W_HIGH = 0.5 * (_u_hi - _u_lo) * _gl_w * (1.0 + Z_HIGH)  # dz = (1+z) du


def f_de(z, tau_0, a_star):
    return (1.0 + z) ** (3.0 * (tau_0 - 3.0) * a_star**2) * np.exp(9.0 * a_star**2 * z / (1.0 + z))


def E_z(z, omega_m, a_star, omega_r):
    tau_0 = 1.0 - omega_m
    return np.sqrt(omega_m * (1 + z)**3 + omega_r * (1 + z)**4
                   + (1.0 - omega_m - omega_r) * f_de(z, tau_0, a_star))


def build(h=0.674, radiation=True):
    z_hd, z_hel, mu_obs, cov = vp.load_or_download_pantheon()
    cho = vp.cho_factor(cov, lower=True)
    ones = np.ones_like(mu_obs)
    oco = ones @ vp.cho_solve(cho, ones)
    omega_r = OMEGA_R_H2 / h**2 if radiation else 0.0

    def parts(hrd, omega_m, a_star):
        invE = 1.0 / E_z(Z_GRID, omega_m, a_star, omega_r)
        dz = Z_GRID[1] - Z_GRID[0]
        cum = np.zeros_like(Z_GRID)
        cum[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * dz)

        # Pantheon+ (analytically marginalized over M)
        d = mu_obs - 5.0 * np.log10((1 + z_hel) * np.interp(z_hd, Z_GRID, cum))
        cd = vp.cho_solve(cho, d)
        c_sn = d @ cd - (ones @ cd) ** 2 / oco

        # DESI DR2
        c_bao = 0.0
        z_i, dv_obs, dv_err = vp.DESI_DR2_ISO
        dh = C_LIGHT / (hrd * E_z(z_i, omega_m, a_star, omega_r))
        dm = C_LIGHT / hrd * np.interp(z_i, Z_GRID, cum)
        c_bao += ((dv_obs - (z_i * dm**2 * dh) ** (1 / 3)) / dv_err) ** 2
        for z_a, dmo, dme, dho, dhe, r in vp.DESI_DR2_ANISO:
            dh = C_LIGHT / (hrd * E_z(z_a, omega_m, a_star, omega_r))
            dm = C_LIGHT / hrd * np.interp(z_a, Z_GRID, cum)
            rm, rh = (dmo - dm) / dme, (dho - dh) / dhe
            c_bao += (rm**2 + rh**2 - 2 * r * rm * rh) / (1 - r**2)

        # CMB shift parameter
        I_cmb = cum[-1] + np.sum(W_HIGH / E_z(Z_HIGH, omega_m, a_star, omega_r))
        R_th = np.sqrt(omega_m) * I_cmb
        c_cmb = ((vp.R_CMB_OBS - R_th) / vp.R_CMB_ERR) ** 2
        return c_sn, c_bao, c_cmb, R_th

    return parts, omega_r


def fit(parts, a_fixed=None):
    def obj(p):
        hrd, om = p[0], p[1]
        a = a_fixed if a_fixed is not None else p[2]
        if not (9000 < hrd < 11500 and 0.15 < om < 0.45 and 0.0 <= a < 0.99):
            return 1e10
        return sum(parts(hrd, om, a)[:3])
    x0 = [10100.0, 0.305] + ([] if a_fixed is not None else [0.35])
    best = None
    for start_a in ([None] if a_fixed is not None else [0.1, 0.35, 0.5]):
        if start_a is not None:
            x0[2] = start_a
        r = minimize(obj, x0, method="Nelder-Mead",
                     options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 6000})
        if best is None or r.fun < best.fun:
            best = r
    return best


def report(label, h, radiation):
    parts, omega_r = build(h, radiation)
    l = fit(parts, a_fixed=0.0)
    v = fit(parts)
    ls, vs = parts(l.x[0], l.x[1], 0.0), parts(*v.x)
    a, om = v.x[2], v.x[1]
    tau0 = 1 - om
    print(f"\n--- {label} (Omega_r = {omega_r:.3e}) ---")
    print(f"  LCDM   : H0*rd={l.x[0]:8.1f}  Om={l.x[1]:.4f}            "
          f"SNe={ls[0]:8.2f} BAO={ls[1]:6.2f} CMB={ls[2]:6.2f} (R={ls[3]:.4f})  total={l.fun:.2f}")
    print(f"  Vortex : H0*rd={v.x[0]:8.1f}  Om={om:.4f}  a*={a:.4f}  "
          f"SNe={vs[0]:8.2f} BAO={vs[1]:6.2f} CMB={vs[2]:6.2f} (R={vs[3]:.4f})  total={v.fun:.2f}")
    print(f"  w0={-1 + tau0 * a**2:+.3f}  wa={-3 * a**2:+.3f}  "
          f"Delta_chi2 = {l.fun - v.fun:+.2f}  ({np.sqrt(max(0, l.fun - v.fun)):.2f} sigma)  "
          f"Delta_AIC = {2 - (l.fun - v.fun):+.2f}  Delta_BIC = {np.log(1594) - (l.fun - v.fun):+.2f}")
    return parts, v


if __name__ == "__main__":
    print("=" * 100)
    print("EXPANSION-ONLY TEST: Pantheon+ (1580, full cov) + DESI DR2 BAO + CMB shift R")
    print("=" * 100)
    report("A. No radiation (previous setup, new CMB quadrature)", 0.674, False)
    parts, v = report("B. With radiation, h = 0.674", 0.674, True)
    report("C. With radiation, h = 0.73 (sensitivity)", 0.73, True)

    # Profile in a* for the radiation-corrected case
    print("\nProfile chi2(a*) with radiation (h = 0.674), other parameters re-fitted:")
    base = None
    for a in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]:
        r = fit(parts, a_fixed=a)
        base = r.fun if base is None else base
        print(f"  a* = {a:.2f}   chi2 = {r.fun:9.2f}   vs LCDM {r.fun - base:+.2f}")
    print("=" * 100)
