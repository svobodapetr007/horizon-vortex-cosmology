"""
Test of the vortex model's fixed dark-energy ratio  wa / (1 + w0) = -3 / tau_0,  tau_0 = 1 - Omega_m.

The vortex w(z) = -1 + tau_0 a*^2 - 3 a*^2 z/(1+z) is exactly CPL form with
    w0 = -1 + (1 - Omega_m) a*^2,   wa = -3 a*^2
so the vortex model is a one-parameter slice of w0waCDM. Two checks:

  Part 1: Fit full w0waCDM (CPL) on our own likelihood (Pantheon+ full covariance,
          DESI DR2 BAO, radiation-corrected CMB shift R) and compare with the vortex
          slice. Delta chi2 (vortex - CPL), 1 dof, tests the ratio directly.

  Part 2: Compare the predicted line with the published DESI DR2 w0waCDM constraints
          (arXiv:2503.14738, Table 5). DESI does not publish the w0-wa correlation,
          so it is reconstructed from the pivot redshift where given, and scanned
          over a range otherwise (Gaussian approximation to the posteriors).
"""
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import chi2 as chi2_dist

import vortex_pantheon as vp
from vortex_radiation import OMEGA_R_H2, Z_GRID, Z_HIGH, W_HIGH

C = vp.C_LIGHT
H = 0.674
OMEGA_R = OMEGA_R_H2 / H**2
N_EXP = 1594


def f_cpl(z, w0, wa):
    return (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))


def make_chi2():
    z_hd, z_hel, mu, cov = vp.load_or_download_pantheon()
    cho = vp.cho_factor(cov, lower=True)
    ones = np.ones_like(mu)
    oco = ones @ vp.cho_solve(cho, ones)

    def chi2(hrd, om, w0, wa):
        E = lambda z: np.sqrt(om * (1 + z)**3 + OMEGA_R * (1 + z)**4
                              + (1 - om - OMEGA_R) * f_cpl(z, w0, wa))
        invE = 1 / E(Z_GRID)
        cum = np.zeros_like(Z_GRID)
        cum[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * (Z_GRID[1] - Z_GRID[0]))
        d = mu - 5 * np.log10((1 + z_hel) * np.interp(z_hd, Z_GRID, cum))
        cd = vp.cho_solve(cho, d)
        c = d @ cd - (ones @ cd) ** 2 / oco
        zi, dvo, dve = vp.DESI_DR2_ISO
        dh, dm = C / (hrd * E(zi)), C / hrd * np.interp(zi, Z_GRID, cum)
        c += ((dvo - (zi * dm**2 * dh) ** (1 / 3)) / dve) ** 2
        for za, dmo, dme, dho, dhe, r in vp.DESI_DR2_ANISO:
            dh, dm = C / (hrd * E(za)), C / hrd * np.interp(za, Z_GRID, cum)
            rm, rh = (dmo - dm) / dme, (dho - dh) / dhe
            c += (rm**2 + rh**2 - 2 * r * rm * rh) / (1 - r**2)
        R = np.sqrt(om) * (cum[-1] + np.sum(W_HIGH / E(Z_HIGH)))
        return c + ((vp.R_CMB_OBS - R) / vp.R_CMB_ERR) ** 2

    return chi2


def best(obj, starts):
    out = None
    for x0 in starts:
        r = minimize(obj, x0, method="Nelder-Mead",
                     options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 20000})
        if out is None or r.fun < out.fun:
            out = r
    return out


def part1():
    chi2 = make_chi2()
    ok = lambda hrd, om: 9000 < hrd < 11500 and 0.15 < om < 0.45

    lcdm = best(lambda p: chi2(p[0], p[1], -1, 0) if ok(*p) else 1e10, [[10050, 0.31]])

    def vort(p):
        hrd, om, a = p
        if not (ok(hrd, om) and 0 <= a < 0.99):
            return 1e10
        return chi2(hrd, om, -1 + (1 - om) * a**2, -3 * a**2)
    vx = best(vort, [[10010, 0.313, 0.41], [10050, 0.31, 0.2]])

    def cpl(p):
        hrd, om, w0, wa = p
        if not (ok(hrd, om) and -3 < w0 < 1 and -5 < wa < 3 and w0 + wa < 0):
            return 1e10
        return chi2(hrd, om, w0, wa)
    cx = best(cpl, [[10010, 0.313, -0.88, -0.5], [10000, 0.315, -0.8, -0.8],
                    [10050, 0.31, -0.95, -0.2]])

    hrd_c, om_c, w0_c, wa_c = cx.x
    hrd_v, om_v, a_v = vx.x
    print("=" * 92)
    print("PART 1: OUR LIKELIHOOD (Pantheon+ full cov + DESI DR2 + CMB R with radiation)")
    print("=" * 92)
    print(f"  LCDM      (k=2): chi2 = {lcdm.fun:.2f}   Om = {lcdm.x[1]:.4f}")
    print(f"  Vortex    (k=3): chi2 = {vx.fun:.2f}   Om = {om_v:.4f}  a* = {a_v:.4f}  "
          f"w0 = {-1 + (1 - om_v) * a_v**2:+.3f}  wa = {-3 * a_v**2:+.3f}")
    print(f"  w0waCDM   (k=4): chi2 = {cx.fun:.2f}   Om = {om_c:.4f}  w0 = {w0_c:+.3f}  wa = {wa_c:+.3f}")
    print(f"    best-fit ratio wa/(1+w0) = {wa_c / (1 + w0_c):+.2f}   vortex requires -3/(1-Om) = {-3 / (1 - om_c):+.2f}")
    d_vc = vx.fun - cx.fun
    d_lc = lcdm.fun - cx.fun
    print(f"  Vortex vs w0waCDM : Delta chi2 = {d_vc:+.2f} (1 dof, p = {chi2_dist.sf(max(d_vc, 0), 1):.3f})  "
          f"Delta AIC = {d_vc - 2:+.2f}  Delta BIC = {d_vc - np.log(N_EXP):+.2f}")
    print(f"  LCDM   vs w0waCDM : Delta chi2 = {d_lc:+.2f} (2 dof, p = {chi2_dist.sf(d_lc, 2):.3f})")

    # Profile along the direction perpendicular to the vortex line: fix the ratio k = wa/(1+w0)
    print("\n  Profile chi2 vs fixed ratio k = wa/(1+w0) (other params incl. 1+w0 re-fitted):")
    for k in [-1.5, -2.5, -3.5, -4.37, -5.5, -7.0]:
        def prof(p):
            hrd, om, e = p  # e = 1 + w0
            if not (ok(hrd, om) and -0.5 < e < 1.5):
                return 1e10
            return chi2(hrd, om, e - 1, k * e)
        r = best(prof, [[10010, 0.313, 0.12], [10000, 0.315, 0.2]])
        print(f"    k = {k:+.2f}   chi2 - chi2_CPL = {r.fun - cx.fun:+.2f}   (1+w0 = {r.x[2]:.3f})")
    return om_v


DESI = [  # name, Om, sig_Om, w0, sig_w0, wa, sig_wa (symmetrized), z_pivot or None
    ("DESI+CMB",           0.353,  0.021,  -0.42,  0.21,  -1.75, 0.58,  0.53),
    ("DESI+CMB+Pantheon+", 0.3114, 0.0057, -0.838, 0.055, -0.62, 0.205, None),
    ("DESI+CMB+Union3",    0.3275, 0.0086, -0.667, 0.088, -1.09, 0.29,  None),
    ("DESI+CMB+DESY5",     0.3191, 0.0056, -0.752, 0.057, -0.86, 0.215, 0.31),
]


def min_dist2_to_line(w0, s0, wa, sa, rho, om):
    """Minimum Mahalanobis distance^2 from (w0, wa) to the vortex line wa = -3/(1-om) * (1 + w0)."""
    k = -3 / (1 - om)
    cov = np.array([[s0**2, rho * s0 * sa], [rho * s0 * sa, sa**2]])
    ic = np.linalg.inv(cov)

    def d2(e):
        v = np.array([e - 1 - w0, k * e - wa])
        return v @ ic @ v
    r = minimize_scalar(d2, bounds=(-0.5, 2.0), method="bounded")
    return r.fun, r.x


def part2():
    print("\n" + "=" * 92)
    print("PART 2: PUBLISHED DESI DR2 w0waCDM CONSTRAINTS (arXiv:2503.14738, Table 5)")
    print("=" * 92)
    print("  Vortex line: wa = -3/(1-Om) * (1 + w0); Om taken from the same DESI row.")
    print("  Gaussian approximation; w0-wa correlation rho reconstructed from the pivot where given.\n")
    for name, om, som, w0, s0, wa, sa, zp in DESI:
        k = -3 / (1 - om)
        line = f"  {name:20s} ratio wa/(1+w0) = {wa / (1 + w0):+.2f}  vortex needs {k:+.2f}"
        if zp is not None:
            f = zp / (1 + zp)
            rho = -f * sa / s0
            rhos = [max(rho, -0.99)]
        else:
            rhos = [-0.85, -0.90, -0.95]
        parts = []
        for rho in rhos:
            d2, e = min_dist2_to_line(w0, s0, wa, sa, rho, om)
            parts.append(f"rho={rho:+.2f}: {np.sqrt(d2):.2f} sigma (closest point w0={e - 1:+.3f}, wa={k * e:+.3f})")
        print(line)
        for p in parts:
            print("      distance to vortex line, " + p)
    print("=" * 92)


if __name__ == "__main__":
    part1()
    part2()
