"""
Standalone check of the v2 depth law (paper v2, Section 8.2; the same code is printed in the paper).
Compressed likelihood: Pantheon+ (1,580 Hubble-flow SNe, full covariance, M marginalised) + DESI DR2 BAO
+ Planck 2018 shift parameter R. Needs only numpy and scipy; downloads Pantheon+ (pinned commit) on first run.

Expected output (about 5 s):
    LCDM  Chi2: 1401.35
    Lin   Chi2: 1396.03 (dChi2=+5.32, a*=0.414)
    Depth Chi2: 1395.03 (dChi2=+6.32, a*=0.320)
The depth-law Delta chi2 is 6.325; the paper's table (from vortex_variant2_bounded_test.py) rounds it to +6.33.
"""
import os
import urllib.request
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

C_LIGHT = 299792.458  # km/s
DATA_DIR = "./pantheon_data"
BASE_URL = (
    "https://raw.githubusercontent.com/PantheonPlusSH0ES/"
    "DataRelease/7fc680548d1ea9fe6ee983a89d8b5635bb5784a8/"
    "Pantheon%2B_Data/4_DISTANCES_AND_COVAR/"
)
DAT_URL = BASE_URL + "Pantheon%2BSH0ES.dat"
COV_URL = BASE_URL + "Pantheon%2BSH0ES_STAT%2BSYS.cov"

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


def load_or_download_pantheon():
    os.makedirs(DATA_DIR, exist_ok=True)
    dat_path = os.path.join(DATA_DIR, "Pantheon+SH0ES.dat")
    cov_path = os.path.join(DATA_DIR, "Pantheon+SH0ES_STAT+SYS.cov")
    npz_cache = os.path.join(DATA_DIR, "pantheon_cov_cache.npz")

    if os.path.exists(npz_cache):
        c = np.load(npz_cache)
        return c["z_hd"], c["z_hel"], c["mu_obs"], c["cov_hubble"]
    if not os.path.exists(dat_path):
        urllib.request.urlretrieve(DAT_URL, dat_path)
    if not os.path.exists(cov_path):
        urllib.request.urlretrieve(COV_URL, cov_path)

    with open(dat_path, "r") as f:
        header = f.readline().strip().split()
        idx = {name: i for i, name in enumerate(header)}
        rows = [line.strip().split() for line in f if line.strip()]

    z_hd_all = np.array([float(r[idx["zHD"]]) for r in rows])
    z_hel_all = np.array([float(r[idx["zHEL"]]) for r in rows])
    m_b_corr = np.array([float(r[idx["m_b_corr"]]) for r in rows])
    is_calib = np.array([int(float(r[idx["IS_CALIBRATOR"]])) for r in rows])

    raw_cov = np.loadtxt(cov_path)
    n_tot = int(raw_cov[0])
    cov_full = raw_cov[1:].reshape((n_tot, n_tot))

    mask = (z_hd_all > 0.01) & (is_calib == 0)
    z_hd, z_hel, mu_obs = z_hd_all[mask], z_hel_all[mask], m_b_corr[mask]
    cov_hubble = cov_full[np.ix_(mask, mask)]
    np.savez_compressed(
        npz_cache, z_hd=z_hd, z_hel=z_hel, mu_obs=mu_obs, cov_hubble=cov_hubble
    )
    return z_hd, z_hel, mu_obs, cov_hubble


def E_z_depth(z, omega_m, a_star, h_val=0.674):
    omega_r = OMEGA_R_H2 / (h_val ** 2)
    omega_de = 1.0 - omega_m - omega_r
    s = a_star ** 2
    exponent = 3.0 * s * np.log1p(z) - s * omega_m * ((1.0 + z)**3 - 1.0)
    de_s = np.exp(np.clip(exponent, -500.0, 50.0))
    return np.sqrt(
        omega_m * (1.0 + z)**3 + omega_r * (1.0 + z)**4 + omega_de * de_s
    )


def E_z_cpl(z, omega_m, w0, wa, h_val=0.674):
    omega_r = OMEGA_R_H2 / (h_val ** 2)
    omega_de = 1.0 - omega_m - omega_r
    de_s = ((1.0 + z)**(3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * z / (1.0 + z))
    return np.sqrt(
        omega_m * (1.0 + z)**3 + omega_r * (1.0 + z)**4 + omega_de * de_s
    )


def build_evaluator(z_hd, z_hel, mu_obs, cov_hubble, h_val=0.674):
    cho_cov = cho_factor(cov_hubble, lower=True)
    ones_vec = np.ones_like(mu_obs)
    cinv_ones = cho_solve(cho_cov, ones_vec)
    ones_cinv_ones = np.dot(ones_vec, cinv_ones)

    z_grid = np.linspace(0.0, 2.40, 2401)
    gl_n, gl_w = np.polynomial.legendre.leggauss(64)
    z_hi_n = 0.5 * (Z_CMB - 2.40) * gl_n + 0.5 * (Z_CMB + 2.40)
    z_hi_w = 0.5 * (Z_CMB - 2.40) * gl_w

    def eval_chi2(hrd, omega_m, E_func):
        if not (9000.0 < hrd < 11500.0 and 0.15 < omega_m < 0.45):
            return 1e10
        E_low = E_func(z_grid)
        inv_E = 1.0 / E_low
        dz = z_grid[1] - z_grid[0]
        cum_int = np.zeros_like(z_grid)
        cum_int[1:] = np.cumsum(0.5 * (inv_E[:-1] + inv_E[1:]) * dz)

        int_sne = np.interp(z_hd, z_grid, cum_int)
        delta_mu = mu_obs - 5.0 * np.log10((1.0 + z_hel) * int_sne)
        cinv_d = cho_solve(cho_cov, delta_mu)
        c2_sne = (
            np.dot(delta_mu, cinv_d)
            - (np.dot(ones_vec, cinv_d)**2) / ones_cinv_ones
        )

        c2_bao = 0.0
        z_iso, dv_obs, dv_err = DESI_DR2_ISO
        dh_iso = C_LIGHT / (hrd * E_func(z_iso))
        dm_iso = (C_LIGHT / hrd) * np.interp(z_iso, z_grid, cum_int)
        dv_th = (z_iso * dm_iso**2 * dh_iso)**(1.0 / 3.0)
        c2_bao += ((dv_obs - dv_th) / dv_err) ** 2

        for (z_a, dm_obs, dm_err, dh_obs, dh_err, r_c) in DESI_DR2_ANISO:
            dh_t = C_LIGHT / (hrd * E_func(z_a))
            dm_t = (C_LIGHT / hrd) * np.interp(z_a, z_grid, cum_int)
            rm, rh = (dm_obs - dm_t) / dm_err, (dh_obs - dh_t) / dh_err
            c2_bao += (rm**2 + rh**2 - 2.0 * r_c * rm * rh) / (1.0 - r_c**2)

        int_cmb = cum_int[-1] + np.sum(z_hi_w / E_func(z_hi_n))
        c2_cmb = ((R_CMB_OBS - np.sqrt(omega_m) * int_cmb) / R_CMB_ERR) ** 2
        return float(c2_sne + c2_bao + c2_cmb)

    return eval_chi2


if __name__ == "__main__":
    z_hd, z_hel, mu_obs, cov_hubble = load_or_download_pantheon()
    ev = build_evaluator(z_hd, z_hel, mu_obs, cov_hubble)
    opts = {"xatol": 1e-6, "fatol": 1e-6, "maxiter": 5000}

    r_lcdm = minimize(
        lambda p: ev(p[0] * 1e4, p[1], lambda z: E_z_cpl(z, p[1], -1.0, 0.0)),
        [1.011, 0.310], method="Nelder-Mead", options=opts
    )
    r_lin = minimize(
        lambda p: ev(
            p[0] * 1e4, p[1],
            lambda z: E_z_cpl(
                z, p[1], -1.0 + (1.0 - p[1]) * p[2]**2, -3.0 * p[2]**2
            )
        ) if 0.0 <= p[2] <= 0.50 else 1e10,
        [1.006, 0.313, 0.414], method="Nelder-Mead", options=opts
    )
    r_dep = minimize(
        lambda p: ev(p[0] * 1e4, p[1], lambda z: E_z_depth(z, p[1], p[2]))
        if 0.0 <= p[2] <= 0.50 else 1e10,
        [1.006, 0.314, 0.320], method="Nelder-Mead", options=opts
    )
    print(f"LCDM  Chi2: {r_lcdm.fun:.2f}")
    print(
        f"Lin   Chi2: {r_lin.fun:.2f} "
        f"(dChi2={r_lcdm.fun - r_lin.fun:+.2f}, a*={r_lin.x[2]:.3f})"
    )
    print(
        f"Depth Chi2: {r_dep.fun:.2f} "
        f"(dChi2={r_lcdm.fun - r_dep.fun:+.2f}, a*={r_dep.x[2]:.3f})"
    )
