"""
MCMC posteriors (emcee) for the 4D-to-3D vortex expansion law on the extended likelihood of
vortex_full_tests.py (SNe + DESI DR2 BAO + Planck distance priors + cosmic chronometers).

Flat priors: h in (0.5, 0.9), Omega_m in (0.15, 0.45), omega_b in (0.018, 0.027),
r_d in (120, 175) Mpc, a* in [0, 0.5] (the horizon-existence limit of Section 4.1).

Reports posterior medians and 68% intervals, the 95% upper/lower limits on a*, the probability
that a* lies below the trapping bound Omega_m sqrt(1 - Omega_m^2) (Section 5.5), and derived w0, wa.
"""
import numpy as np
import emcee

import vortex_full_tests as ft


def run(label, sn, cc, nwalk=32, nstep=2500, burn=700, seed=1):
    chi2 = ft.build_chi2("Vortex 4D->3D", sn, cc)

    def logp(th):
        h, om, ob, rd, a = th
        if not (0.5 < h < 0.9 and 0.15 < om < 0.45 and 0.018 < ob < 0.027 and 120 < rd < 175 and 0 <= a <= 0.5):
            return -np.inf
        c = chi2(th)
        return -0.5 * c if c < 1e9 else -np.inf

    rng = np.random.default_rng(seed)
    p0 = np.array([0.68, 0.313, 0.02236, 147.0, 0.38]) + rng.normal(size=(nwalk, 5)) * [0.005, 0.005, 0.0001, 0.5, 0.05]
    p0[:, 4] = np.clip(p0[:, 4], 0.01, 0.49)
    s = emcee.EnsembleSampler(nwalk, 5, logp)
    s.run_mcmc(p0, nstep, progress=False)
    ch = s.get_chain(discard=burn, flat=True)
    try:
        tau = s.get_autocorr_time(discard=burn, quiet=True)
    except Exception:
        tau = np.full(5, np.nan)
    h, om, ob, rd, a = ch.T
    w0, wa = -1 + (1 - om) * a**2, -3 * a**2
    bound = om * np.sqrt(1 - om**2)
    q = lambda x: np.percentile(x, [16, 50, 84])
    print("=" * 96)
    print(f"{label}   ({len(ch)} samples, acceptance {np.mean(s.acceptance_fraction):.2f}, "
          f"max autocorr time {np.nanmax(tau):.0f} steps)")
    print("=" * 96)
    for name, x in [("h", h), ("Omega_m", om), ("r_d [Mpc]", rd), ("a*", a), ("w0", w0), ("wa", wa)]:
        lo, md, hi = q(x)
        print(f"  {name:10s} = {md:.4f}  (+{hi - md:.4f} / -{md - lo:.4f})")
    print(f"  a* 95% interval: {np.percentile(a, 2.5):.3f} - {np.percentile(a, 97.5):.3f}")
    print(f"  P(a* < 0.1)                         = {np.mean(a < 0.1):.3f}")
    print(f"  P(a* <= Om sqrt(1-Om^2) ~ 0.30)      = {np.mean(a <= bound):.3f}   (strict 4D->3D geometry)")
    print(f"  P(a* > 0.45)                        = {np.mean(a > 0.45):.3f}   (close to the a* = 0.5 limit)")
    return ch


if __name__ == "__main__":
    cc = ft.load_cc()
    run("A. Pantheon+ + DESI + Planck priors + CC", ft.load_pantheon(), cc)
    run("B. DES-Dovekie + DESI + Planck priors + CC", ft.load_dovekie(), cc)
    run("C. Union3 + DESI + Planck priors + CC", ft.load_union3(), cc)
    print("=" * 96)
