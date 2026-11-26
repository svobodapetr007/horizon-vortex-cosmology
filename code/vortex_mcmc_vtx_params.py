"""
Depth-law MCMC (planck_runs/mcmc_vtx, Planck 2018 + DESI DR2 + DES-Dovekie): full parameter table and prior check
(paper v2.1, Section 5.4).

1. Every sampled and derived parameter: posterior mean and 68% interval, next to the depth-law and LCDM best fits
   on the same data (planck_runs/class/desdovekie_{vtx,lcdm}.minimum.txt), and the shift of the posterior mean from
   the LCDM best fit in units of the posterior width.
2. Correlation of a* with the other parameters (the degeneracies a triangle plot would show).
3. Prior check: the MCMC is flat in s = a*^2, the evidence runs are flat in a*. Reweighting the chains by 1/a*
   (and cutting at a* = 0.5, the evidence prior edge) shows how much the a* results depend on that choice.

Usage: python vortex_mcmc_vtx_params.py     Output: planck_runs/mcmc_vtx/params_and_prior.txt (printed; redirect it)
"""
import glob
import gzip

import numpy as np

files = sorted(glob.glob("planck_runs/mcmc_vtx/desdovekie_vtx_c*.1.txt.gz"))
with gzip.open(files[0], "rt") as fh:
    names = fh.readline().lstrip("#").split()
chains = [np.loadtxt(f) for f in files]
allc = np.vstack([c[int(0.3 * len(c)):] for c in chains])          # 30% burn-in, as in vortex_mcmc_vtx_summary.py
idx = {n: i for i, n in enumerate(names)}
w = allc[:, 0]
col = lambda n: allc[:, idx[n]]


def minimum(path):
    lines = open(path).read().splitlines()
    return dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))


def stats(x, wt):
    o = np.argsort(x)
    c = np.cumsum(wt[o]) / wt.sum()
    lo, med, hi = np.interp([0.16, 0.5, 0.84], c, x[o])
    m = np.average(x, weights=wt)
    return m, np.sqrt(np.average((x - m) ** 2, weights=wt)), lo, hi


bf_vtx = minimum("planck_runs/class/desdovekie_vtx.minimum.txt")
bf_lcdm = minimum("planck_runs/class/desdovekie_lcdm.minimum.txt")
OMNU_H2 = 0.06 / 93.14
for bf in (bf_vtx, bf_lcdm):
    bf["Omega_m"] = (bf["omega_b"] + bf["omega_cdm"] + OMNU_H2) / (bf["H0"] / 100) ** 2
    bf["S8"] = bf["sigma8"] * np.sqrt(bf["Omega_m"] / 0.3)
bf_vtx["astar"] = np.sqrt(bf_vtx["vtx_s"])

print(f"Depth-law MCMC, Planck 2018 + DESI DR2 + DES-Dovekie: {len(files)} chains, {len(allc)} samples after burn-in\n")
print("1. Parameters: posterior (flat prior in a*^2, as run) vs best fits on the same data")
print(f"  {'parameter':>12} | {'mean':>9} {'sd':>8} | {'68% interval':>21} | {'depth best':>10} | {'LCDM best':>10} | (mean - LCDM)/sd")
for p in ["astar", "vtx_s", "omega_b", "omega_cdm", "n_s", "logA", "tau_reio", "H0", "Omega_m", "sigma8", "S8",
          "rs_drag", "A_planck"]:
    m, sd, lo, hi = stats(col(p), w)
    lc = bf_lcdm.get(p, np.nan)
    sh = (m - lc) / sd if np.isfinite(lc) else np.nan
    print(f"  {p:>12} | {m:9.5f} {sd:8.5f} | [{lo:9.5f}, {hi:9.5f}] | {bf_vtx.get(p, np.nan):10.5f} | {lc:10.5f} | "
          + ("" if np.isnan(sh) else f"{sh:+.2f}"))
print("  (logA = ln(10^10 A_s); rs_drag = r_d in Mpc; A_planck = Planck calibration nuisance)")

print("\n2. Correlation coefficient of a* with each parameter (weighted)")
a = col("astar")
for p in ["Omega_m", "H0", "S8", "sigma8", "omega_cdm", "omega_b", "n_s", "logA", "tau_reio", "rs_drag"]:
    x = col(p)
    ma, mx = np.average(a, weights=w), np.average(x, weights=w)
    c = np.average((a - ma) * (x - mx), weights=w) / np.sqrt(np.average((a - ma) ** 2, weights=w) * np.average((x - mx) ** 2, weights=w))
    print(f"  corr(a*, {p:>9}) = {c:+.2f}")

print("\n3. Prior check: flat in a*^2 (as run) vs flat in a* (reweighted by 1/a*, cut at a* <= 0.5 as in the evidence runs)")
s = col("vtx_s")
w_a = np.where(a <= 0.5, w / np.maximum(a, 1e-6), 0.0)
print(f"  fraction of samples with a* > 0.5 (dropped by the cut): {np.average(a > 0.5, weights=w):.4f}")
print(f"  effective sample size after reweighting: {w_a.sum() ** 2 / (w_a ** 2).sum():.0f} (as run: {w.sum() ** 2 / (w ** 2).sum():.0f})")
for label, wt in [("flat in a*^2", w), ("flat in a*", w_a)]:
    m, sd, lo, hi = stats(a, wt)
    o = np.argsort(a); c = np.cumsum(wt[o]) / wt.sum()
    lo95, hi95 = np.interp([0.025, 0.975], c, a[o])
    print(f"  {label:>13}: a* = {m:.3f} [{lo:.3f}, {hi:.3f}] (95%: [{lo95:.3f}, {hi95:.3f}]),  "
          f"P(s < 0.01) = {np.average(s < 0.01, weights=wt):.4f},  P(a* <= 0.462) = {np.average(a <= 0.462, weights=wt):.3f},  "
          f"Om = {np.average(col('Omega_m'), weights=wt):.4f},  H0 = {np.average(col('H0'), weights=wt):.2f},  "
          f"S8 = {np.average(col('S8'), weights=wt):.4f}")
