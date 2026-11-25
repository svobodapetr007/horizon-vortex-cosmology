#!/usr/bin/env python3
"""
Final full-Planck (modified CLASS) tests for v2, plus the infall clock at the depth-law posterior.
Paper v2: Sections 5.3 (no SNe, Omega_k, linear law without SNe), 5.5 (profiles) and 6.1 (infall clock).
The infall test includes a consistency check: in the depth law (quadratic reading) R_+ is crossed at z = 0.41,
not at the Big Bang, so "13.8 Gyr since R_+" contradicts the law's own T(a).

Tests:
  --test infall     infall clock (age calibration) + depth-law kinematic consistency (seconds)
  --test nosne      vtx and vtxk on Planck + DESI DR2 without SNe
  --test omk        vtx + free Omega_k (Planck + DESI + DES-Dovekie)
  --test linear_nosne   v1 linear law on Planck + DESI DR2 without SNe
  --test profile_k  profile chi2(k), k fixed on a grid, s and all other parameters free
  --test profile_k --k 1.30 --sn union3   a single grid point for one SN sample (default desdovekie)
  --test summary [--sn S]   print the profile table for one SN sample
Outputs: planck_runs/class_v2/
"""
import argparse
import copy
import os
import sys
import numpy as np

OUT = "planck_runs/class_v2"
K_GRID = [0.85, 0.95, 1.00, 1.08, 1.16, 1.30, 1.45, 1.60]


def info(sn, model, out):
    import vortex_planck_class as vpc
    i = copy.deepcopy(vpc.info_for(sn, model))
    i["sampler"] = {"minimize": {"method": "bobyqa", "best_of": 2, "seed": 3}}
    i["output"] = out
    i["force"] = True
    return i


def minimum(prefix):
    lines = open(prefix + ".minimum.txt").read().splitlines()
    return dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))


def go(i, label):
    from cobaya.run import run
    run(i)
    r = minimum(i["output"])
    keys = ("H0", "sigma8", "vtx_s", "vtx_k", "Omega_k")
    print(f"RESULT {label} chi2 = {r['chi2']:.3f} " + " ".join(f"{k}={r[k]:.5f}" for k in keys if k in r), flush=True)
    return r


def test_nosne():
    for m in ["vtx", "vtxk", "lcdm"]:
        go(info("none", m, f"{OUT}/none_{m}"), f"none {m}")


def test_omk():
    i = info("desdovekie", "vtx", f"{OUT}/desdovekie_vtx_omk")
    i["params"]["Omega_k"] = {"prior": {"min": -0.05, "max": 0.05},
                              "ref": {"dist": "norm", "loc": 0.0, "scale": 0.002}, "proposal": 0.001}
    go(i, "desdovekie vtx+Omega_k")


def test_profile_k(k=None, sn="desdovekie"):
    for kk in ([k] if k is not None else K_GRID):
        i = info(sn, "vtxk", f"{OUT}/{sn}_vtxk_k{kk:.2f}")
        i["params"]["vtx_k"] = float(kk)
        go(i, f"{sn} k={kk:.2f}")


def test_linear_nosne():
    go(info("none", "vortex", f"{OUT}/none_vortex"), "none vortex (linear law)")


def summarize_profile(sn="desdovekie"):
    rows = []
    for kk in K_GRID:
        p = f"{OUT}/{sn}_vtxk_k{kk:.2f}"
        if os.path.exists(p + ".minimum.txt"):
            rows.append((kk, minimum(p)["chi2"], minimum(p)["vtx_s"]))
    lock = f"planck_runs/class/{sn}_vtx"          # the locked depth-law fit is also a k = 1 point; keep the lower
    if os.path.exists(lock + ".minimum.txt"):
        L = minimum(lock)
        rows = [(kk, min(cc, L["chi2"]), ss if cc <= L["chi2"] else L["vtx_s"]) if abs(kk - 1) < 1e-9 else (kk, cc, ss)
                for kk, cc, ss in rows]
    free = minimum(f"planck_runs/class/{sn}_vtxk")
    rows.append((free["vtx_k"], free["chi2"], free["vtx_s"]))
    rows.sort()
    k, c, s = map(np.array, zip(*rows))
    cmin = c.min()
    print(f"{'k':>6} | {'chi2':>9} | {'dchi2':>6} | {'s':>6}")
    for a, b, d in rows:
        print(f"{a:6.3f} | {b:9.3f} | {b-cmin:6.2f} | {d:6.4f}")
    # quadratic fit to the points within dchi2 < 6
    m = c - cmin < 6
    A, B, C = np.polyfit(k[m], c[m], 2)
    kb = -B / (2 * A); sig = 1 / np.sqrt(A)
    print(f"quadratic fit: k = {kb:.3f} +/- {sig:.3f}; k = 1 is {(kb-1)/sig:.2f} sigma away "
          f"(direct: dchi2(k=1) = {np.interp(1.0, k, c) - cmin:.2f})")


def test_infall(tau0=13.80, c_over_H0=299792.458 / 68.05 * 3.26156e-3):
    """c_over_H0 in Gly.  T0/R_H = sqrt(Om) (quadratic reading); V = |x^4 - x^2 + a^2| / x^2 (consistent metric)."""
    from scipy.integrate import quad
    om = 0.3088
    print("A. Age calibration (v1 recipe): tau0 = 13.8 Gyr = proper infall time since R_+  ->  R_H = 2 c tau0 / theta0")
    print(f"  {'case':<14} | {'a*':>5} | {'R-/RH':>6} {'T0/RH':>6} {'R+/RH':>6} | {'theta0':>7} | {'R_H Gly':>7} | {'tau_tot':>7} | {'tau_rem':>7}")
    for name, a in [("MCMC mean", 0.349), ("MCMC -1 sig", 0.280), ("MCMC +1 sig", 0.419), ("Dovekie BF", 0.338)]:
        d = np.sqrt(1 - 4 * a**2); up, um = (1 + d) / 2, (1 - d) / 2
        th = np.arccos((2 * om - 1) / d); RH = 2 * tau0 / th
        print(f"  {name:<14} | {a:5.3f} | {np.sqrt(um):6.3f} {np.sqrt(om):6.3f} {np.sqrt(up):6.3f} | {np.degrees(th):6.1f}d | "
              f"{RH:7.2f} | {tau0*np.pi/th:7.2f} | {tau0*(np.pi/th-1):7.2f}")

    print("\nB. Consistency with the depth law itself (quadratic reading: T(a)/R_H = sqrt(Om) a^(-3/2))")
    a = 0.349; d = np.sqrt(1 - 4 * a**2); up = (1 + d) / 2
    x0 = np.sqrt(om)
    V = lambda x: abs(x**4 - x**2 + a**2) / x**2
    z_plus = (up / om) ** (1 / 3) - 1
    # FLRW cosmic time between z_plus and 0 (depth-law background, s = a^2)
    s = a**2
    E = lambda z: np.sqrt(om * (1 + z)**3 + (1 - om) * (1 + z)**(3 * s) * np.exp(-s * om * ((1 + z)**3 - 1)))
    t_flrw = c_over_H0 * quad(lambda z: 1 / ((1 + z) * E(z)), 0, z_plus)[0]
    t_age = c_over_H0 * quad(lambda z: 1 / ((1 + z) * E(z)), 0, np.inf)[0]
    th0 = np.arccos((2 * om - 1) / d)
    print(f"  depth law puts T = R_+ at z = {z_plus:.3f}; FLRW time since then = {t_flrw:.2f} Gyr (age of universe {t_age:.2f} Gyr)")
    print(f"  (i)  age calibration: R_H = 2 c * 13.8 Gyr / theta0 = {2*tau0/th0:.2f} Gly, but then the infall from R_+ took 13.8 Gyr,"
          f" not {t_flrw:.2f}")
    RH_time = 2 * t_flrw / th0
    print(f"  (ii) calibrating on the depth law's own crossing time: R_H = 2 c * {t_flrw:.2f} Gyr / theta0 = {RH_time:.2f} Gly")
    # rate today: infall clock |dT/dtau| = c sqrt(V) ; depth law |dT/dt| = (3/2) H0 T0
    RH_rate = np.sqrt(V(x0)) * c_over_H0 / (1.5 * x0)
    print(f"  (iii) matching the rate today, c sqrt(V(T0)) = (3/2) H0 T0: R_H = {RH_rate:.2f} Gly")
    # full history: compare T(t) from the infall clock with T(t) from the depth law over 0 < z < z_plus
    zs = np.linspace(0, z_plus, 6)
    print(f"  shape check with R_H from (ii): infall-clock proper time vs FLRW time since R_+, at fixed T")
    for z in zs:
        x = x0 * (1 + z)**1.5
        tau_inf = RH_time / 2 * (th0 - np.arccos(np.clip((2 * x**2 - 1) / d, -1, 1)))   # time from T to T0 along infall
        tau_fl = c_over_H0 * quad(lambda zz: 1 / ((1 + zz) * E(zz)), 0, z)[0]
        print(f"    z = {z:.3f}  T/R_H = {x:.3f}  lookback: infall {tau_inf:5.2f} Gyr, FLRW {tau_fl:5.2f} Gyr")
    print("  Verdict: the infall clock and the depth law describe the same T(t) only if (ii) and (iii) agree;"
          " the 13.8-Gyr recipe (i) is inconsistent with the depth law by construction.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", required=True, choices=["infall", "nosne", "omk", "profile_k", "summary", "linear_nosne"])
    ap.add_argument("--k", type=float, default=None)
    ap.add_argument("--sn", default="desdovekie")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    {"infall": test_infall, "nosne": test_nosne, "omk": test_omk,
     "profile_k": lambda: test_profile_k(a.k, a.sn), "summary": lambda: summarize_profile(a.sn),
     "linear_nosne": test_linear_nosne}[a.test]()
