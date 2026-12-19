"""
k-NN evidence estimator (Heavens et al. 2017, arXiv:1704.03472; own implementation; research, 8 Dec 2026),
plus the multivariate-Gaussian (Laplace-from-moments) evidence for comparison.

Cobaya MH rows are unique accepted points with integer repeat weights. Duplicates are never used as neighbours:
for point i, the k-NN radius is where the cumulative weight of OTHER unique points reaches k, and the density is
k / ((W - w_i) V_d r^d) in whitened coordinates (divided by sqrt(det C) for the original ones). ln Z_i = -minuslogpost_i
- ln p_hat(theta_i); reported as ln of the weighted mean of Z_i (MCEvidence-style) and as the weighted median.
Cross-chain mode: points of the first half of the chains find neighbours only in the second half and vice versa;
density k / (W_ref V_d r^d) with W_ref the weight of the reference half.

Usage: python vortex_knn_evidence.py <model> [burn=0.5] [chains=1,2,3,4]
The core is evidence(X, w, mlp, lab, chains) so synthetic tests can import it.
"""
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import gammaln, logsumexp

KS = (1, 2, 3, 4)


def evidence(X, w, mlp, lab=None, chains=None):
    W = w.sum(); d = X.shape[1]
    mu = np.average(X, axis=0, weights=w); C = np.cov(X.T, aweights=w)
    Lc = np.linalg.cholesky(C); Y = np.linalg.solve(Lc, (X - mu).T).T
    half_logdet = np.log(np.diag(Lc)).sum()
    lnVd = d / 2 * np.log(np.pi) - gammaln(d / 2 + 1)
    out = {"N": len(X), "W": W, "d": d,
           "gauss": -np.average(mlp, weights=w) + d / 2 * (1 + np.log(2 * np.pi)) + half_logdet,
           "within": {}, "median": {}, "cross": {}}
    dist, nb = cKDTree(Y).query(Y, k=40)
    dist, nb = dist[:, 1:], nb[:, 1:]
    cw = np.cumsum(w[nb], axis=1)
    for k in KS:
        j = np.argmax(cw >= k, axis=1); r = dist[np.arange(len(X)), j]
        lnZi = -mlp - (np.log(k) - np.log(W - w) - lnVd - d * np.log(r) - half_logdet)
        out["within"][k] = logsumexp(lnZi, b=w / W)
        o = np.argsort(lnZi); c = np.cumsum(w[o]) / W
        out["median"][k] = lnZi[o][np.searchsorted(c, 0.5)]
    if lab is not None and chains is not None and len(chains) >= 2:
        h = len(chains) // 2
        A = np.isin(lab, chains[:h]); B = ~A
        res = {k: [] for k in KS}
        for Q, R in ((A, B), (B, A)):
            dd, nn = cKDTree(Y[R]).query(Y[Q], k=40)
            cwR = np.cumsum(w[R][nn], axis=1); WR = w[R].sum()
            for k in KS:
                j = np.argmax(cwR >= k, axis=1); r = dd[np.arange(Q.sum()), j]
                ln_p = np.log(k) - np.log(WR) - lnVd - d * np.log(r) - half_logdet
                res[k].append((-mlp[Q] - ln_p, w[Q]))
        for k in KS:
            lz = np.concatenate([p[0] for p in res[k]]); ww = np.concatenate([p[1] for p in res[k]])
            out["cross"][k] = logsumexp(lz, b=ww / ww.sum())
    return out


def report(tag, o):
    s = [f"{tag}: N_unique {o['N']}, W {o['W']:.0f}, d {o['d']}, lnZ_Gauss {o['gauss']:.3f}"]
    for k in KS:
        line = f"  k={k}: within {o['within'][k]:.3f}  median {o['median'][k]:.3f}"
        if o["cross"]:
            line += f"  cross {o['cross'][k]:.3f}"
        s.append(line)
    return "\n".join(s)


if __name__ == "__main__":
    from cobaya.yaml import yaml_load_file
    model = sys.argv[1]; burn = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5
    chains = [int(c) for c in (sys.argv[3] if len(sys.argv) > 3 else "1,2,3,4").split(",")]
    D = "planck_runs/mcmc/"
    P = yaml_load_file(f"{D}{model}_1.updated.yaml")["params"]
    names = open(f"{D}{model}_1.1.txt").readline().lstrip("# ").split()
    pars = [p for p, v in P.items() if isinstance(v, dict) and "prior" in v and p in names]
    ix = {n: i for i, n in enumerate(names)}
    parts = [(lambda a: a[int(burn * len(a)):])(np.loadtxt(f"{D}{model}_{c}.1.txt")) for c in chains]
    d = np.vstack(parts); lab = np.concatenate([np.full(len(p), c) for p, c in zip(parts, chains)])
    o = evidence(d[:, [ix[p] for p in pars]], d[:, 0], d[:, ix["minuslogpost"]], lab, chains)
    print(report(f"{model} chains {chains} burn {burn}", o))
