"""
DES 5-year supernova test of the vortex model's fixed dark-energy ratio.

Replaces Pantheon+ with the DES-SN5YR supernovae (they share low-z SNe, so the two
samples are not combined) and repeats the expansion-only comparison:
    SNe (full covariance, M marginalized) + DESI DR2 BAO + CMB shift R (with radiation)

Two versions of the DES sample (public release, github.com/des-science/DES-SN5YR):
  * original : DES-SN5YR as used in DESI DR2 (commit e3493cb3b9, 1829 SNe);
               covariance = STAT+SYS systematics + diag(MUERR_FINAL^2)
  * dovekie  : 2025 recalibrated "DES-Dovekie" release (1820 SNe);
               file provides the inverse (stat+sys) covariance, upper triangle

Models: LCDM, vortex (a* free, and a* <= 0.5 as required by the horizon roots in sec 4.1),
and free w0waCDM (CPL).
"""
import gzip
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist

import vortex_pantheon as vp
from vortex_radiation import OMEGA_R_H2, Z_GRID, Z_HIGH, W_HIGH

C = vp.C_LIGHT
OMEGA_R = OMEGA_R_H2 / 0.674**2


def load_original(d="des_data/original"):
    with open(f"{d}/DES-SN5YR_HD.csv") as f:
        header = f.readline().strip().split(",")
        rows = [line.strip().split(",") for line in f if line.strip()]
    col = {name: i for i, name in enumerate(header)}
    get = lambda name: np.array([float(r[col[name]]) for r in rows])
    with gzip.open(f"{d}/STAT+SYS.txt.gz", "rt") as f:
        n = int(f.readline())
        sys_cov = np.loadtxt(f).reshape(n, n)
    assert n == len(rows)
    cov = sys_cov + np.diag(get("MUERR_FINAL") ** 2)
    prec = np.linalg.inv(cov)
    return get("zHD"), get("zHEL"), get("MU"), prec


def load_dovekie(d="des_data/dovekie"):
    z_hd, z_hel, mu = [], [], []
    with open(f"{d}/DES-Dovekie_HD.csv") as f:
        for line in f:
            if line.startswith("SN:"):
                p = line.split()
                z_hd.append(float(p[3])); z_hel.append(float(p[4])); mu.append(float(p[5]))
    npz = np.load(f"{d}/STAT+SYS.npz")
    n = int(npz["nsn"][0])
    prec = np.zeros((n, n))
    prec[np.triu_indices(n)] = npz["cov"]
    il = np.tril_indices(n, -1)
    prec[il] = prec.T[il]
    assert n == len(mu)
    return np.array(z_hd), np.array(z_hel), np.array(mu), prec


def f_cpl(z, w0, wa):
    return (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))


def make_chi2(z_hd, z_hel, mu, prec):
    ones = np.ones_like(mu)
    p1 = prec @ ones
    oco = ones @ p1

    def chi2(hrd, om, w0, wa):
        E = lambda z: np.sqrt(om * (1 + z)**3 + OMEGA_R * (1 + z)**4
                              + (1 - om - OMEGA_R) * f_cpl(z, w0, wa))
        invE = 1 / E(Z_GRID)
        cum = np.zeros_like(Z_GRID)
        cum[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * (Z_GRID[1] - Z_GRID[0]))
        d = mu - 5 * np.log10((1 + z_hel) * np.interp(z_hd, Z_GRID, cum))
        pd = prec @ d
        c_sn = d @ pd - (ones @ pd) ** 2 / oco
        c = 0.0
        zi, dvo, dve = vp.DESI_DR2_ISO
        dh, dm = C / (hrd * E(zi)), C / hrd * np.interp(zi, Z_GRID, cum)
        c += ((dvo - (zi * dm**2 * dh) ** (1 / 3)) / dve) ** 2
        for za, dmo, dme, dho, dhe, r in vp.DESI_DR2_ANISO:
            dh, dm = C / (hrd * E(za)), C / hrd * np.interp(za, Z_GRID, cum)
            rm, rh = (dmo - dm) / dme, (dho - dh) / dhe
            c += (rm**2 + rh**2 - 2 * r * rm * rh) / (1 - r**2)
        R = np.sqrt(om) * (cum[-1] + np.sum(W_HIGH / E(Z_HIGH)))
        c += ((vp.R_CMB_OBS - R) / vp.R_CMB_ERR) ** 2
        return c_sn + c

    return chi2


def best(obj, starts):
    out = None
    for x0 in starts:
        r = minimize(obj, x0, method="Nelder-Mead",
                     options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 20000})
        if out is None or r.fun < out.fun:
            out = r
    return out


def run(label, data):
    z_hd, z_hel, mu, prec = data
    chi2 = make_chi2(z_hd, z_hel, mu, prec)
    n_obs = len(mu) + 14
    ok = lambda hrd, om: 9000 < hrd < 11500 and 0.15 < om < 0.45

    lcdm = best(lambda p: chi2(p[0], p[1], -1, 0) if ok(*p) else 1e10, [[10050, 0.31], [10000, 0.33]])

    def vort(a_max):
        def obj(p):
            hrd, om, a = p
            if not (ok(hrd, om) and 0 <= a <= a_max):
                return 1e10
            return chi2(hrd, om, -1 + (1 - om) * a**2, -3 * a**2)
        return best(obj, [[10010, 0.313, 0.41], [10000, 0.32, 0.48], [10050, 0.31, 0.25]])
    v_free, v_cap = vort(0.99), vort(0.5)

    def cpl(p):
        hrd, om, w0, wa = p
        if not (ok(hrd, om) and -3 < w0 < 1 and -5 < wa < 3 and w0 + wa < 0):
            return 1e10
        return chi2(hrd, om, w0, wa)
    cx = best(cpl, [[10010, 0.315, -0.85, -0.55], [9950, 0.32, -0.75, -0.86], [10000, 0.33, -0.65, -1.1]])

    print("=" * 96)
    print(f"{label}: {len(mu)} SNe + DESI DR2 BAO + CMB R (radiation)   [{n_obs} observables]")
    print("=" * 96)
    print(f"  LCDM            chi2 = {lcdm.fun:9.2f}   Om = {lcdm.x[1]:.4f}")
    for name, v in [("Vortex (a* free)", v_free), ("Vortex (a*<=0.5)", v_cap)]:
        om, a = v.x[1], v.x[2]
        print(f"  {name:16s}chi2 = {v.fun:9.2f}   Om = {om:.4f}  a* = {a:.4f}  "
              f"w0 = {-1 + (1 - om) * a**2:+.3f}  wa = {-3 * a**2:+.3f}   vs LCDM: {lcdm.fun - v.fun:+.2f}")
    hrd, om, w0, wa = cx.x
    print(f"  w0waCDM (CPL)   chi2 = {cx.fun:9.2f}   Om = {om:.4f}  w0 = {w0:+.3f}  wa = {wa:+.3f}   "
          f"vs LCDM: {lcdm.fun - cx.fun:+.2f}")
    print(f"  CPL ratio wa/(1+w0) = {wa / (1 + w0):+.2f}   vortex requires -3/(1-Om) = {-3 / (1 - om):+.2f}")
    for name, v in [("a* free", v_free), ("a*<=0.5", v_cap)]:
        d = v.fun - cx.fun
        print(f"  Vortex ({name}) vs CPL: Delta chi2 = {d:+.2f}  (1 dof: {np.sqrt(max(d, 0)):.2f} sigma, "
              f"p = {chi2_dist.sf(max(d, 0), 1):.3f})   Delta AIC = {d - 2:+.2f}   Delta BIC = {d - np.log(n_obs):+.2f}")
    d_l = lcdm.fun - cx.fun
    print(f"  LCDM vs CPL: Delta chi2 = {d_l:+.2f} (2 dof, p = {chi2_dist.sf(d_l, 2):.4f})")

    print("  Profile over fixed ratio k = wa/(1+w0), chi2 - chi2_CPL:")
    out = []
    for k in [-2.0, -3.0, -3.5, -4.0, -4.4, -5.0, -6.0]:
        def prof(p):
            hrd, om, e = p
            if not (ok(hrd, om) and -0.5 < e < 1.5):
                return 1e10
            return chi2(hrd, om, e - 1, k * e)
        r = best(prof, [[10000, 0.315, 0.15], [9950, 0.32, 0.25]])
        out.append(f"k={k:+.1f}: {r.fun - cx.fun:+.2f}")
    print("    " + "   ".join(out))


if __name__ == "__main__":
    run("ORIGINAL DES-SN5YR (as used in DESI DR2)", load_original())
    run("DES-DOVEKIE (2025 recalibration)", load_dovekie())
    print("=" * 96)
