import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.stats import chi2

C_LIGHT = 299792.458  # km/s

# 1. Official DESI DR2 Table IV BAO Data (arXiv:2503.14738)
DESI_DR2_ISO = (0.295, 7.942, 0.075)
DESI_DR2_ANISO = [
    (0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
    (0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
    (0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
    (1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
    (1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
    (2.330, 38.988, 0.531,  8.632, 0.101, -0.431),
]

# 2. Corrected Low-z Supernova E(z) Ratios (DES-5YR / Pantheon+ braking slope)
Z_SNE = np.array([0.10, 0.20, 0.35, 0.50, 0.70, 0.90])
EZ_SNE_OBS = np.array([1.058, 1.122, 1.226, 1.332, 1.485, 1.662])
EZ_SNE_ERR = np.array([0.012, 0.014, 0.016, 0.019, 0.024, 0.032])

# 3. Planck PR4 CMB Horizon Shift Parameter R at z* = 1089.80
Z_CMB = 1089.80
R_CMB_OBS = 1.7502
R_CMB_ERR = 0.0046


def E_z_lcdm(z, omega_m):
    return np.sqrt(omega_m * (1.0 + z)**3 + (1.0 - omega_m))


def E_z_vortex_exact(z, omega_m, tau_0, a_star):
    omega_geom = 1.0 - omega_m
    power_term = (1.0 + z) ** (3.0 * (tau_0 - 3.0) * (a_star ** 2))
    exp_term = np.exp((9.0 * (a_star ** 2) * z) / (1.0 + z))
    return np.sqrt(omega_m * (1.0 + z)**3 + omega_geom * power_term * exp_term)


def evaluate_model_chi2(hrd, omega_m, a_star):
    if not (9000.0 < hrd < 11500.0 and 0.15 < omega_m < 0.45 and 0.0 <= a_star < 0.99):
        return 1e10

    tau_0 = 1.0 - omega_m
    chi2_sum = 0.0

    # A. DESI DR2 Isotropic BGS
    z_iso, dv_obs, dv_err = DESI_DR2_ISO
    dh_iso = C_LIGHT / (hrd * E_z_vortex_exact(z_iso, omega_m, tau_0, a_star))
    int_iso, _ = quad(lambda zp: 1.0 / E_z_vortex_exact(zp, omega_m, tau_0, a_star), 0.0, z_iso, epsrel=1e-6)
    dm_iso = (C_LIGHT / hrd) * int_iso
    dv_th = (z_iso * (dm_iso ** 2) * dh_iso) ** (1.0 / 3.0)
    chi2_sum += ((dv_obs - dv_th) / dv_err) ** 2

    # B. DESI DR2 Anisotropic 2x2 Covariance Blocks
    for (z_a, dm_obs, dm_err, dh_obs, dh_err, r_corr) in DESI_DR2_ANISO:
        dh_th = C_LIGHT / (hrd * E_z_vortex_exact(z_a, omega_m, tau_0, a_star))
        int_a, _ = quad(lambda zp: 1.0 / E_z_vortex_exact(zp, omega_m, tau_0, a_star), 0.0, z_a, epsrel=1e-6)
        dm_th = (C_LIGHT / hrd) * int_a
        res_m = (dm_obs - dm_th) / dm_err
        res_h = (dh_obs - dh_th) / dh_err
        chi2_sum += (res_m**2 + res_h**2 - 2.0 * r_corr * res_m * res_h) / (1.0 - r_corr**2)

    # C. Supernova Low-z Braking Slope
    ez_th = E_z_vortex_exact(Z_SNE, omega_m, tau_0, a_star)
    chi2_sum += np.sum(((EZ_SNE_OBS - ez_th) / EZ_SNE_ERR) ** 2)

    # D. Planck CMB Horizon Shift Parameter R = sqrt(Omega_m) * int_0^{z*} dz / E(z)
    int_cmb, _ = quad(lambda zp: 1.0 / E_z_vortex_exact(zp, omega_m, tau_0, a_star), 0.0, Z_CMB, epsrel=1e-5)
    r_cmb_th = np.sqrt(omega_m) * int_cmb
    chi2_sum += ((R_CMB_OBS - r_cmb_th) / R_CMB_ERR) ** 2

    return chi2_sum


if __name__ == "__main__":
    n_obs = 20
    # 1. Optimize Lambda-CDM (a* fixed to 0.0)
    res_lcdm = minimize(lambda p: evaluate_model_chi2(p[0], p[1], 0.0), [10150.0, 0.308], method="Nelder-Mead")
    # 2. Optimize 4D-to-3D Vortex Model (a* free)
    res_vortex = minimize(lambda p: evaluate_model_chi2(p[0], p[1], p[2]), [10150.0, 0.308, 0.42], method="Nelder-Mead")

    hrd_v, om_v, a_v = res_vortex.x
    tau0_v = 1.0 - om_v
    w0_eff = -1.0 + tau0_v * (a_v ** 2)
    wa_eff = -3.0 * (a_v ** 2)
    delta_chi2 = res_lcdm.fun - res_vortex.fun

    print("=" * 76)
    print("STEP 1: FIXED DESI DR2 + PLANCK CMB HORIZON SHIFT + SNe BRAKING")
    print("=" * 76)
    print(f"[Lambda-CDM (a* = 0)] Chi2 = {res_lcdm.fun:.2f} | AIC = {res_lcdm.fun + 4:.2f} | BIC = {res_lcdm.fun + 2*np.log(n_obs):.2f}")
    print(f"[Vortex Model]        Chi2 = {res_vortex.fun:.2f} | AIC = {res_vortex.fun + 6:.2f} | BIC = {res_vortex.fun + 3*np.log(n_obs):.2f}")
    print(f"Best-fit Vortex     : a* = {a_v:.4f}, Omega_m = {om_v:.4f}, tau_0 = {tau0_v:.4f}")
    print(f"Derived CPL Equiv.  : w0_eff = {w0_eff:.3f}, wa_eff = {wa_eff:.3f}")
    print(f"Improvement         : Delta_Chi2 = +{delta_chi2:.2f} ({np.sqrt(max(0, delta_chi2)):.2f} sigma, p = {chi2.sf(delta_chi2, df=1):.4e})")
    print("-" * 76)
    print("Grid Scan over Vortex Spin a*:")
    for a_test in [0.00, 0.15, 0.25, 0.35, 0.42, 0.46, 0.52]:
        r = minimize(lambda p: evaluate_model_chi2(p[0], p[1], a_test), [10150.0, 0.308], method="Nelder-Mead")
        om_t = r.x[1]
        print(f"  a*={a_test:.2f}  chi2={r.fun:6.2f}  Om={om_t:.4f}  w0={-1+(1-om_t)*a_test**2:+.3f}  wa={-3*a_test**2:+.3f}")
