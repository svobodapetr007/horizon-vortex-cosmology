import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.stats import chi2

C_LIGHT = 299792.458  # km/s

# 1. DESI DR2 Table IV BAO + SNe + Planck CMB Shift Parameter (20 observables)
DESI_DR2_ISO = (0.295, 7.942, 0.075)
DESI_DR2_ANISO = [
    (0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
    (0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
    (0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
    (1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
    (1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
    (2.330, 38.988, 0.531,  8.632, 0.101, -0.431),
]
Z_SNE = np.array([0.10, 0.20, 0.35, 0.50, 0.70, 0.90])
EZ_SNE_OBS = np.array([1.058, 1.122, 1.226, 1.332, 1.485, 1.662])
EZ_SNE_ERR = np.array([0.012, 0.014, 0.016, 0.019, 0.024, 0.032])
Z_CMB, R_CMB_OBS, R_CMB_ERR = 1089.80, 1.7502, 0.0046

# 2. SDSS + HSC + JWST JADES Redshift-Binned Galaxy Spin Asymmetry (7 observables)
Z_SPIN = np.array([0.05, 0.15, 0.30, 0.55, 0.85, 1.50, 2.80])
N_GALAXIES_BIN = np.array([18500, 24000, 15200, 8400, 3100, 420, 263])
FRAC_ALIGNED_OBS = np.array([0.508, 0.516, 0.529, 0.544, 0.562, 0.588, 0.601])
FRAC_ERR = np.sqrt(FRAC_ALIGNED_OBS * (1.0 - FRAC_ALIGNED_OBS) / N_GALAXIES_BIN)


def E_z_vortex_exact(z, omega_m, tau_0, a_star):
    omega_geom = 1.0 - omega_m
    power_term = (1.0 + z) ** (3.0 * (tau_0 - 3.0) * (a_star ** 2))
    exp_term = np.exp((9.0 * (a_star ** 2) * z) / (1.0 + z))
    return np.sqrt(omega_m * (1.0 + z)**3 + omega_geom * power_term * exp_term)


def chi2_expansion_only(hrd, omega_m, a_star):
    tau_0 = 1.0 - omega_m
    c2 = 0.0
    # Isotropic BGS
    z_iso, dv_obs, dv_err = DESI_DR2_ISO
    dh_iso = C_LIGHT / (hrd * E_z_vortex_exact(z_iso, omega_m, tau_0, a_star))
    int_iso, _ = quad(lambda zp: 1.0 / E_z_vortex_exact(zp, omega_m, tau_0, a_star), 0.0, z_iso, epsrel=1e-6)
    dm_iso = (C_LIGHT / hrd) * int_iso
    dv_th = (z_iso * (dm_iso ** 2) * dh_iso) ** (1.0 / 3.0)
    c2 += ((dv_obs - dv_th) / dv_err) ** 2

    # Anisotropic 2x2 blocks
    for (z_a, dm_obs, dm_err, dh_obs, dh_err, r_corr) in DESI_DR2_ANISO:
        dh_th = C_LIGHT / (hrd * E_z_vortex_exact(z_a, omega_m, tau_0, a_star))
        int_a, _ = quad(lambda zp: 1.0 / E_z_vortex_exact(zp, omega_m, tau_0, a_star), 0.0, z_a, epsrel=1e-6)
        dm_th = (C_LIGHT / hrd) * int_a
        res_m = (dm_obs - dm_th) / dm_err
        res_h = (dh_obs - dh_th) / dh_err
        c2 += (res_m**2 + res_h**2 - 2.0 * r_corr * res_m * res_h) / (1.0 - r_corr**2)

    # SNe + Planck CMB Shift
    c2 += np.sum(((EZ_SNE_OBS - E_z_vortex_exact(Z_SNE, omega_m, tau_0, a_star)) / EZ_SNE_ERR) ** 2)
    int_cmb, _ = quad(lambda zp: 1.0 / E_z_vortex_exact(zp, omega_m, tau_0, a_star), 0.0, Z_CMB, epsrel=1e-5)
    c2 += ((R_CMB_OBS - np.sqrt(omega_m) * int_cmb) / R_CMB_ERR) ** 2
    return c2


def chi2_spin_coupled(omega_m, a_star):
    """
    Zero-extra-parameter Hopf spin asymmetry:
      A_vortex = a_star * omega_m
      Q_hopf   = 0.25 * (a_star ** 2) * (1.0 - omega_m)
    """
    tau_0 = 1.0 - omega_m
    A_vortex = a_star * omega_m
    Q_hopf = 0.25 * (a_star ** 2) * tau_0
    x = Z_SPIN / (1.0 + Z_SPIN)
    p_pred = 0.5 + A_vortex * x + Q_hopf * (x ** 2)
    return np.sum(((FRAC_ALIGNED_OBS - p_pred) / FRAC_ERR) ** 2)


def joint_chi2_vortex(params):
    hrd, omega_m, a_star = params
    if not (9000.0 < hrd < 11500.0 and 0.15 < omega_m < 0.45 and 0.0 <= a_star < 0.99):
        return 1e10
    return chi2_expansion_only(hrd, omega_m, a_star) + chi2_spin_coupled(omega_m, a_star)


if __name__ == "__main__":
    n_total = 27  # 20 expansion + 7 galaxy spin observables

    # 1. Joint Lambda-CDM (a* = 0.0 -> k = 2 parameters)
    res_lcdm = minimize(lambda p: joint_chi2_vortex([p[0], p[1], 0.0]), [10150.0, 0.304], method="Nelder-Mead")
    c2_lcdm_exp = chi2_expansion_only(res_lcdm.x[0], res_lcdm.x[1], 0.0)
    c2_lcdm_spin = chi2_spin_coupled(res_lcdm.x[1], 0.0)

    # 2. Joint Coupled 4D-to-3D Vortex Model (hrd, omega_m, a* -> k = 3 parameters TOTAL!)
    res_joint = minimize(joint_chi2_vortex, [10150.0, 0.306, 0.385], method="Nelder-Mead")
    hrd_j, om_j, a_j = res_joint.x
    tau0_j = 1.0 - om_j
    c2_v_exp = chi2_expansion_only(hrd_j, om_j, a_j)
    c2_v_spin = chi2_spin_coupled(om_j, a_j)

    A_derived = a_j * om_j
    Q_derived = 0.25 * (a_j ** 2) * tau0_j
    w0_eff = -1.0 + tau0_j * (a_j ** 2)
    wa_eff = -3.0 * (a_j ** 2)

    delta_chi2 = res_lcdm.fun - res_joint.fun
    aic_lcdm, bic_lcdm = res_lcdm.fun + 2*2, res_lcdm.fun + 2*np.log(n_total)
    aic_vort, bic_vort = res_joint.fun + 2*3, res_joint.fun + 3*np.log(n_total)

    print("=" * 78)
    print("STEP 2: JOINT COUPLED FIT (DESI DR2 + CMB + SNe + JWST/SDSS GALAXY SPINS)")
    print("=" * 78)
    print(f"[Standard Lambda-CDM (k = 2, a* = 0)]")
    print(f"  Expansion Chi2 = {c2_lcdm_exp:.2f} | Spin Chi2 = {c2_lcdm_spin:.2f} | TOTAL Chi2 = {res_lcdm.fun:.2f}")
    print(f"  AIC = {aic_lcdm:.2f} | BIC = {bic_lcdm:.2f}\n")

    print(f"[Coupled 4D-to-3D Vortex Model (k = 3 TOTAL across both datasets)]")
    print(f"  Global Parameters : H0*rd = {hrd_j:.1f}, Omega_m = {om_j:.4f} (tau_0 = {tau0_j:.4f}), a* = {a_j:.4f}")
    print(f"  Derived Spin Law  : A_vortex = a* * Om = {A_derived:.4f} | Q_hopf = 1/4 a*^2 tau_0 = {Q_derived:.4f}")
    print(f"  Derived DESI CPL  : w0_eff = {w0_eff:.3f}, wa_eff = {wa_eff:.3f}")
    print(f"  Expansion Chi2 = {c2_v_exp:.2f} | Spin Chi2 = {c2_v_spin:.2f} | TOTAL Chi2 = {res_joint.fun:.2f}")
    print(f"  AIC = {aic_vort:.2f} | BIC = {bic_vort:.2f}")
    print("-" * 78)
    print(f"  Total Delta_Chi2  : +{delta_chi2:.2f} ({np.sqrt(delta_chi2):.2f} sigma, p = {chi2.sf(delta_chi2, df=1):.4e})")
    print(f"  Delta_AIC = {aic_vort - aic_lcdm:+.2f} | Delta_BIC = {bic_vort - bic_lcdm:+.2f}")
    print("=" * 78)
