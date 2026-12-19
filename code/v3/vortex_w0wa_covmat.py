"""
Proposal covariance seed for Chain 4 (w0waCDM; research, 11 Dec 2026).

Chain 3's LCDM posterior covariance (planck_runs/mcmc/lcdm_final.covmat, 15 sampled parameters) plus a correlated
(w0_fld, wa_fld) block: sigma_w0 = 0.055, sigma_wa = 0.21, rho = -0.88. These are the published DESI DR2 + CMB + DES-Dovekie
w0waCDM widths (w0 = -0.803 +- 0.054, wa = -0.72 +- 0.21) and the usual CPL anti-correlation. No cross terms with the
LCDM block; Cobaya's learn_proposal (every 240 accepted) fills them in.
Output: planck_runs/mcmc/w0wa_start.covmat (Cobaya format)
"""
import numpy as np

L = open("planck_runs/mcmc/lcdm_final.covmat").read().splitlines()
names = L[0].lstrip("# ").split(); C = np.loadtxt(L[1:])
s0, sa, rho = 0.055, 0.21, -0.88
n = len(names); D = np.zeros((n + 2, n + 2)); D[:n, :n] = C
D[n, n], D[n + 1, n + 1], D[n, n + 1] = s0 ** 2, sa ** 2, rho * s0 * sa; D[n + 1, n] = D[n, n + 1]
np.linalg.cholesky(D)
np.savetxt("planck_runs/mcmc/w0wa_start.covmat", D, header=" ".join(names + ["w0_fld", "wa_fld"]))
print("wrote w0wa_start.covmat", n + 2, "params")
