"""
Combine the depth-law chains in planck_runs/mcmc_vtx (Planck + DESI DR2 + DES-Dovekie): drop 30% burn-in,
between-chain Gelman-Rubin R-1, weighted means and intervals; then the derived predictions per sample:
distance-matched CPL projection (w0, wa, r), true crossing z = Om^(-1/3) - 1, w(z = 1.5), and P(s ~ 0).
Usage: python vortex_mcmc_vtx_summary.py [prefix]
"""
import glob
import gzip
import sys
import numpy as np
import vortex_ratio_derivation as d

prefix = sys.argv[1] if len(sys.argv) > 1 else "planck_runs/mcmc_vtx/desdovekie_vtx_c"
files = sorted(glob.glob(prefix + "*.1.txt") or glob.glob(prefix + "*.1.txt.gz"))  # chains are stored gzipped in the repository
chains = []
for f in files:
    with (gzip.open(f, "rt") if f.endswith(".gz") else open(f)) as fh:
        names = fh.readline().lstrip("#").split()
    x = np.loadtxt(f)
    chains.append(x[int(0.3 * len(x)):])
print(f"{len(chains)} chains, samples after burn-in: {[len(c) for c in chains]}")
idx = {n: i for i, n in enumerate(names)}


def wq(x, w, qs=(0.16, 0.5, 0.84, 0.025, 0.975)):
    o = np.argsort(x); x, w = x[o], w[o]; c = np.cumsum(w) / w.sum()
    return np.average(x, weights=w), np.interp(qs, c, x)


print(f"{'param':>9} | {'R-1':>6} | {'mean':>8} | {'68% interval':>20} | {'95% interval':>20}")
for p in ["vtx_s", "astar", "Omega_m", "H0", "sigma8", "S8", "omega_b", "omega_cdm", "n_s", "logA", "tau_reio"]:
    if p not in idx:
        continue
    i = idx[p]
    means = np.array([np.average(c[:, i], weights=c[:, 0]) for c in chains])
    var = np.array([np.average((c[:, i] - m) ** 2, weights=c[:, 0]) for c, m in zip(chains, means)])
    rm1 = means.var(ddof=1) / var.mean() if len(chains) > 1 else np.nan
    allc = np.vstack(chains)
    m, q = wq(allc[:, i], allc[:, 0])
    print(f"{p:>9} | {rm1:6.3f} | {m:8.4f} | [{q[0]:8.4f}, {q[2]:8.4f}] | [{q[3]:8.4f}, {q[4]:8.4f}]")

allc = np.vstack(chains); w = allc[:, 0]
s = allc[:, idx["vtx_s"]]; om = allc[:, idx["Omega_m"]]
print(f"\nP(s < 0.01, i.e. ~LCDM) = {np.average(s < 0.01, weights=w):.4f}")
zc = om ** (-1 / 3) - 1
m, q = wq(zc, w); print(f"true crossing z = Om^(-1/3) - 1: {m:.3f}  [{q[0]:.3f}, {q[2]:.3f}]")
w15 = -1 + s * (1 - om * 2.5 ** 3)
m, q = wq(w15, w); print(f"w(z = 1.5): {m:.3f}  [{q[0]:.3f}, {q[2]:.3f}]")
w0z = -1 + s * (1 - om)
m, q = wq(w0z, w); print(f"w(z = 0):   {m:.3f}  [{q[0]:.3f}, {q[2]:.3f}]")

rng = np.random.default_rng(1)
sel = rng.choice(len(allc), size=min(1500, len(allc)), p=w / w.sum())
proj = np.array([d.distance_matched_cpl("matter", om[k], s[k]) for k in sel])
r = proj[:, 1] / (1 + proj[:, 0]); lock = -3 / (1 - om[sel])
ones = np.ones(len(sel))
for name, v in [("CPL-projected w0", proj[:, 0]), ("CPL-projected wa", proj[:, 1]), ("projected ratio r", r),
                ("lock -3/(1-Om)", lock), ("r - lock", r - lock)]:
    m, q = wq(v, ones); print(f"{name:>18}: {m:+.3f}  [{q[0]:+.3f}, {q[2]:+.3f}]")
print("(linear-law MCMC, CAMB, same data: a* = 0.41 +/- 0.07, S8 = 0.825 +/- 0.009, r locked = -4.328 +/- 0.023)")
