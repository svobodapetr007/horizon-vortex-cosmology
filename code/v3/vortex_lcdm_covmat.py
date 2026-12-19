"""
Starting proposal covmat for Chain 3 (LCDM, CLASS) (research, 7 Dec 2026).

Chain 1's posterior covmat (ratppf_final.covmat, CLASS, 16 params) CONDITIONED on fixed a*^2: the inverse of the
precision matrix with the vtx_s row/column removed (Schur complement). Simply dropping the vtx_s row/column would give
the marginal covariance, which is wider than the LCDM posterior along the directions correlated with a*^2.
Output: planck_runs/mcmc/lcdm_start.covmat (15 params, Cobaya format). Prints the width ratio conditional/marginal.
"""
import numpy as np

lines = open("planck_runs/mcmc/ratppf_final.covmat").read().splitlines()
p = lines[0].lstrip("# ").split(); C = np.loadtxt(lines[1:])
keep = [i for i, n in enumerate(p) if n != "vtx_s"]
Ccond = np.linalg.inv(np.linalg.inv(C)[np.ix_(keep, keep)])
names = [p[i] for i in keep]
for i, n in enumerate(names):
    print(f"{n:12s} sd marginal {np.sqrt(C[keep[i], keep[i]]):.3e}  conditional {np.sqrt(Ccond[i, i]):.3e}  "
          f"ratio {np.sqrt(Ccond[i, i] / C[keep[i], keep[i]]):.3f}")
with open("planck_runs/mcmc/lcdm_start.covmat", "w") as fh:
    fh.write("# " + " ".join(names) + "\n")
    np.savetxt(fh, Ccond, fmt="%.8e")
print("wrote planck_runs/mcmc/lcdm_start.covmat")
