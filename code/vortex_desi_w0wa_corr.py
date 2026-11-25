"""
w0-wa correlation for DESI DR2 BAO + DES-Dovekie + Planck compressed CMB (no chronometers), compressed likelihood.
DESI DR2 Results IV publishes w0 = -0.821 +/- 0.054, wa = -0.65 +/- 0.20 but no correlation; this estimates it,
then gives the 2D distance of the depth-law CPL projection (-0.831, -0.706; final MCMC) from the DESI point.
Output: planck_runs/desi_w0wa_corr.txt
"""
import numpy as np, emcee, time
import vortex_full_tests as ft

sn = ft.load_dovekie()
chi2 = ft.build_chi2("w0waCDM", sn, None)
r = ft.fit("w0waCDM", chi2)
x0 = r.x
def lnp(th):
    h, om, ob, rd, w0, wa = th
    if not (0.5 < h < 0.9 and 0.15 < om < 0.45 and 0.018 < ob < 0.027 and 120 < rd < 175 and -3 < w0 < 1 and -3 < wa < 2 and w0 + wa < 0):
        return -np.inf
    return -0.5 * chi2(th)
t = time.time(); lnp(x0); dt = time.time() - t
nw, ns = 24, 3000
p0 = x0 + 1e-4 * np.abs(x0) * np.random.default_rng(1).standard_normal((nw, 6))
S = emcee.EnsembleSampler(nw, 6, lnp)
S.run_mcmc(p0, ns, progress=False)
ch = S.get_chain(discard=1000, thin=5, flat=True)
w0, wa = ch[:, 4], ch[:, 5]
rho = np.corrcoef(w0, wa)[0, 1]
out = []
out.append(f"compressed fit (Dovekie + DESI DR2 + Planck priors, no CC): best w0 = {x0[4]:.3f}, wa = {x0[5]:.3f}, chi2 = {r.fun:.2f}")
out.append(f"emcee: {len(ch)} samples, acceptance {np.mean(S.acceptance_fraction):.2f}; w0 = {w0.mean():.3f} +/- {w0.std():.3f}, wa = {wa.mean():.3f} +/- {wa.std():.3f}, rho(w0,wa) = {rho:.3f}")
D = np.array([-0.831 - (-0.821), -0.706 - (-0.65)])   # final MCMC (23 Nov 2026); interim was (-0.833, -0.696)
for lab, rr in [("this estimate", rho), ("rho = -0.70", -0.70), ("rho = -0.85", -0.85), ("rho = -0.95", -0.95)]:
    for errlab, s0, s1 in [("DESI errors", 0.054, 0.20), ("DESI (+) depth-law errors in quadrature", np.hypot(0.054, 0.0565), np.hypot(0.20, 0.2335))]:
        C = np.array([[s0**2, rr*s0*s1], [rr*s0*s1, s1**2]])
        d2 = D @ np.linalg.solve(C, D)
        out.append(f"  {lab:14s} {errlab:40s}: Delta chi2 = {d2:.2f}  (68% contour for 2 params is 2.30; 1D-equivalent {np.sqrt(d2):.2f} sigma)")
open("planck_runs/desi_w0wa_corr.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))
