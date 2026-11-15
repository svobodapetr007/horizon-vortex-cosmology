"""
Independent checks of two proposals for fixing the geometry (from an outside review):

1. Rescaled observer position (T0/R_H)^2 = Omega_m instead of T0/R_H = Omega_m.
   - Trapping bound becomes a* <= sqrt(Omega_m (1 - Omega_m)) ~ 0.46.
   - Is each Cobaya best fit (Section 5.8) inside it, using that fit's own Omega_m?
   - Where does T0 sit relative to the inner horizon R_-?
   - What is the S^3 squashing lambda^2 - 1 = a*^2 / (T0/R_H)^4 at T0 under the new scaling?

2. Einstein-Cartan axial torsion on a round S^3, with the repulsive Friedmann term
   proposed to scale as  -sigma^2 ~ -a*^2 / a^6, i.e. an extra term  -Omega_s (1+z)^6  in E^2(z).
   - Analytic: what effective w(z) can such a term produce?
   - Numerical: best fit on the extended likelihood of Section 5.7.
"""
import numpy as np
from scipy.optimize import minimize

import vortex_full_tests as ft

print("=" * 96)
print("1. RESCALED OBSERVER POSITION  (T0/R_H)^2 = Omega_m")
print("=" * 96)
fits = [("Planck+DESI+Pantheon+", 0.3070, 0.437), ("Planck+DESI+DES-Dovekie", 0.3072, 0.445),
        ("Planck+DESI+Union3", 0.3075, 0.464), ("Planck+DESI (no SNe)", 0.3078, 0.451)]
print(f"  {'fit':26s} {'Om':>6s} {'a*':>6s} {'bound':>7s} {'inside?':>8s} {'T0/R_H':>7s} {'R-/R_H':>7s} "
      f"{'R+/R_H':>7s} {'(T0-R-)/(R+-R-)':>16s} {'lambda^2-1':>11s}")
for name, om, a in fits:
    bound = np.sqrt(om * (1 - om))
    t0 = np.sqrt(om)
    disc = 1 - 4 * a**2
    rm, rp = np.sqrt((1 - np.sqrt(disc)) / 2), np.sqrt((1 + np.sqrt(disc)) / 2)
    pos = (t0 - rm) / (rp - rm)
    print(f"  {name:26s} {om:6.4f} {a:6.3f} {bound:7.4f} {'yes' if a <= bound else 'NO':>8s} {t0:7.4f} {rm:7.4f} "
          f"{rp:7.4f} {pos:16.3f} {a**2 / om**2:11.2f}")
print("  (T0-R-)/(R+-R-): 0 = on the inner horizon, 1 = on the outer horizon.")
print("  lambda^2-1 is the fiber squashing at T0 in the Berger-sphere metric (CMB isotropy needs ~1e-5).")

print("\n" + "=" * 96)
print("2. AXIAL-TORSION TERM  E^2 = Om(1+z)^3 + Or(1+z)^4 - Os(1+z)^6 + (1 - Om - Or + Os)")
print("=" * 96)
print("  Treating everything except matter and radiation as 'dark energy':")
print("    rho_de(z) = OL - Os (1+z)^6,   w_eff = -1 + (1/3) dln rho_de / dln(1+z)")
print("             = -1 - 2 Os (1+z)^6 / (OL - Os (1+z)^6)")
print("  Os > 0 (repulsive, as proposed): w_eff < -1 at ALL z  -> can never give w0 > -1.")
print("  Os < 0 (attractive):             w_eff > -1, rising with z -> wa > 0, the wrong sign.")
print("  So no sign of Os reproduces the vortex law (w0 > -1, wa < 0).")
for os_ in [+0.01, -0.01]:
    ol = 1 - 0.31 + os_
    z = np.array([0.0, 0.5, 1.0])
    w = -1 - 2 * os_ * (1 + z)**6 / (ol - os_ * (1 + z)**6)
    print(f"    Os = {os_:+.2f}: w_eff(z = 0, 0.5, 1) = " + ", ".join(f"{x:+.3f}" for x in w))
print(f"  Size: a term with Os ~ 0.01 today is (1+z*)^6 ~ {1091.0**6:.1e} times larger at recombination.")

# numerical fit on the Section 5.7 likelihood (Pantheon+ combination)
orig_make_E = ft.make_E


def make_E(model):
    if model != "Torsion":
        return orig_make_E(model)

    def E(z, om, h, os_):
        orr = ft.omega_r(h)
        e2 = om * (1 + z)**3 + orr * (1 + z)**4 - os_ * (1 + z)**6 + (1 - om - orr + os_)
        return np.sqrt(np.where(e2 > 0, e2, np.nan))
    return E


ft.make_E = make_E
sn, cc = ft.load_pantheon(), ft.load_cc()
res = {}
for model, extra in [("LCDM", []), ("Torsion", [0.0]), ("Vortex 4D->3D", [0.41])]:
    chi2 = ft.build_chi2(model, sn, cc)
    best = None
    starts = [[0.0], [1e-20], [-1e-20]] if model == "Torsion" else [extra]
    for ex in starts:
        th0 = np.array([0.68, 0.31, 0.02236, 147.0] + list(ex))
        scale = np.array([1, 1, 1, 1] + ([1e-19] if model == "Torsion" else [1] * len(ex)))

        def obj(u):
            th = u * scale
            h, om, ob, rd = th[:4]
            if not (0.5 < h < 0.9 and 0.15 < om < 0.45 and 0.018 < ob < 0.027 and 120 < rd < 175):
                return 1e10
            if model == "Vortex 4D->3D" and not (0 <= th[4] < 0.5):
                return 1e10
            return chi2(th)
        r = minimize(obj, th0 / scale, method="Nelder-Mead",
                     options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 40000, "maxfev": 40000, "adaptive": True})
        if best is None or r.fun < best.fun:
            best = r
            best.x_phys = best.x * scale
    res[model] = best
l = res["LCDM"].fun
print("\n  Fit on Pantheon+ + DESI DR2 + Planck distance priors + chronometers (Section 5.7 likelihood):")
for m, r in res.items():
    ex = f"  Os = {r.x_phys[4]:+.2e}" if m == "Torsion" else (f"  a* = {r.x_phys[4]:.3f}" if m != "LCDM" else "")
    print(f"    {m:14s} chi2 = {r.fun:9.2f}   vs LCDM {l - r.fun:+.2f}{ex}")
print("=" * 96)
