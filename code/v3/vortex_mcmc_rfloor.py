"""
Noise floor of the multivariate inter-chain R-1 (research, 7 Dec 2026).

With 4 chains the between-chain covariance B has only 3 degrees of freedom, so max eig(W^-1 B) is not zero even for
perfectly mixed chains: for n_eff independent samples per chain it is ~ max eig(Wishart_16(3)/3) / n_eff.
This script estimates n_eff per chain from the integrated autocorrelation time of each sampled parameter (weights
expanded into steps, 50 % burn-in, Sokal window c = 5), then simulates 4 perfectly mixed chains of n_eff independent
Gaussian draws in d dimensions and reports the distribution of the multivariate R-1 computed as in vortex_mcmc_final.py.

Usage: python vortex_mcmc_rfloor.py <model>
"""
import sys

import numpy as np
from cobaya.yaml import yaml_load_file

model = sys.argv[1] if len(sys.argv) > 1 else "ratbraid"
upd = yaml_load_file(f"planck_runs/mcmc/{model}_1.updated.yaml")["params"]
names = open(f"planck_runs/mcmc/{model}_1.1.txt").readline().lstrip("# ").split()
samp = [p for p, v in upd.items() if isinstance(v, dict) and "prior" in v and p in names]


def iat(x, c=5.0):
    x = x - x.mean(); n = len(x)
    f = np.fft.rfft(x, 2 * n); acf = np.fft.irfft(f * np.conj(f))[:n]; acf /= acf[0]
    tau = 1.0
    for m in range(1, n):
        tau = 1 + 2 * acf[1:m + 1].sum()
        if m >= c * tau:
            break
    return tau


neffs, taus = [], []
for k in (1, 2, 3, 4):
    S = np.loadtxt(f"planck_runs/mcmc/{model}_{k}.1.txt"); S = S[len(S) // 2:]
    X = np.repeat(S[:, [names.index(p) for p in samp]], S[:, 0].astype(int), axis=0)
    t = np.array([iat(X[:, j]) for j in range(len(samp))])
    taus.append(t); neffs.append(len(X) / t)
    print(f"chain {k}: {len(X)} steps; IAT median {np.median(t):.0f}, max {t.max():.0f} ({samp[t.argmax()]}); "
          f"n_eff min {len(X) / t.max():.0f}, median {len(X) / np.median(t):.0f}")
neffs = np.array(neffs)


def sim(n, d, reps=2000, rng=np.random.default_rng(7)):
    out = np.empty(reps)
    for r in range(reps):
        ch = rng.standard_normal((4, n, d))
        mu = ch.mean(1); W = np.mean([np.cov(c.T) for c in ch], axis=0)
        Li = np.linalg.inv(np.linalg.cholesky(W))
        out[r] = np.linalg.eigvalsh(Li @ np.cov(mu.T) @ Li.T).max()
    return out


for label, n in (("worst-parameter n_eff", int(neffs.min(1).mean())), ("median n_eff", int(np.median(neffs, 1).mean()))):
    for d in (16, 7):
        r = sim(n, d)
        print(f"perfect mixing, {label} = {n}, d = {d}: R-1 median {np.median(r):.4f}, 68 % {np.quantile(r, .16):.4f}-"
              f"{np.quantile(r, .84):.4f}, 95 % upper {np.quantile(r, .95):.4f}, P(R-1 < 0.02) = {np.mean(r < 0.02):.2f}")
