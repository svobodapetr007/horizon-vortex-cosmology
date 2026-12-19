"""
Final analysis of the 4 independent chains of vortex_pr4act_mcmc.py (research, 1 Dec 2026).

Burn-in: first 50 % of each chain (Cobaya's multi-chain convention). Prints
  1. per-parameter inter-chain R-1 (means) for all sampled parameters, sorted, and the parameters loading the worst
     eigen-direction of the multivariate R-1 (16-D, cosmology block, foreground block, calibration block);
  2. per-chain weighted means of every chi2 component (does one chain sit higher in CamSpec = drift to the 2nd valley?);
  3. posteriors: mean, 68 % (16-84 %), 95 % (2.5-97.5 %), 99 % upper edge, for the cosmology + derived parameters;
     a*^2 tail probabilities and the probability mass near a*^2 = 0;
  4. writes the combined covariance of the sampled parameters to planck_runs/mcmc/<model>_final.covmat
     (Cobaya format; seed for later chains) and the combined, burned-in samples to <model>_final_samples.txt.

Usage: python vortex_mcmc_final.py [<model>]      (default ratppf)
"""
import sys

import numpy as np
from cobaya.yaml import yaml_load_file

model = sys.argv[1] if len(sys.argv) > 1 else "ratppf"
ch, names = [], None
for k in range(1, 5):
    p = f"planck_runs/mcmc/{model}_{k}.1.txt"
    names = open(p).readline().lstrip("#").split()
    d = np.loadtxt(p)
    ch.append(d[len(d) // 2:])
col = {n: i for i, n in enumerate(names)}
upd = yaml_load_file(f"planck_runs/mcmc/{model}_1.updated.yaml")["params"]
samp = [p for p, v in upd.items() if isinstance(v, dict) and "prior" in v and p in col]
cos = [p for p in ("logA", "n_s", "omega_b", "omega_cdm", "tau_reio", "theta_s_100", "H0", "vtx_s") if p in samp]
fg = [p for p in ("amp_143", "amp_217", "amp_143x217", "n_143", "n_217", "n_143x217") if p in samp]
cal = [p for p in ("A_planck", "calTE", "calEE") if p in samp]
print(f"{model}: 4 chains, 50 % burn-in; rows {[len(c) for c in ch]}, weight {[int(c[:, 0].sum()) for c in ch]}")


def wmean(c, i):
    return np.average(c[:, i], weights=c[:, 0])


def wvar(c, i):
    return np.average((c[:, i] - wmean(c, i)) ** 2, weights=c[:, 0])


print("\n1. per-parameter inter-chain R-1 (var of chain means / mean within-chain var):")
R1 = {p: np.var([wmean(c, col[p]) for c in ch], ddof=1) / np.mean([wvar(c, col[p]) for c in ch]) for p in samp}
for p in sorted(R1, key=R1.get, reverse=True):
    print(f"   {p:12s} {R1[p]:.4f}")


def multiR(ps):
    idx = [col[p] for p in ps]
    mu = np.array([np.average(c[:, idx], axis=0, weights=c[:, 0]) for c in ch])
    W = np.mean([np.cov(c[:, idx].T, aweights=c[:, 0]) for c in ch], axis=0)
    L = np.linalg.cholesky(W); Li = np.linalg.inv(L)
    ev, V = np.linalg.eigh(Li @ np.cov(mu.T) @ Li.T)
    # loading of the worst direction on each parameter, in units of that parameter's posterior sigma
    v = Li.T @ V[:, -1]; load = v * np.sqrt(np.diag(W)); load /= np.abs(load).max()
    top = [f"{ps[j]} {load[j]:+.2f}" for j in np.argsort(-np.abs(load))[:5]]
    return ev.max(), top


for lab, ps in (("all sampled", samp), ("cosmology", [p for p in cos if p in samp]), ("foregrounds", fg),
                ("calibrations", cal)):
    r, top = multiR(ps)
    print(f"   multivariate R-1 {lab:13s} ({len(ps):2d}): {r:.4f}   worst direction: {', '.join(top)}")

print("\n2. per-chain weighted mean chi2 (and its spread across chains):")
for n in [n for n in names if n.startswith("chi2") or n == "minuslogpost"]:
    m = [wmean(c, col[n]) for c in ch]
    print(f"   {n:45s} " + "  ".join(f"{x:9.2f}" for x in m) + f"   max-min {max(m) - min(m):.2f}")

allc = np.vstack(ch); w = allc[:, 0]
om = (allc[:, col["omega_b"]] + allc[:, col["omega_cdm"]] + 0.06 / 93.14) / (allc[:, col["H0"]] / 100) ** 2
extra = {"Omega_m": om, "S8": allc[:, col["sigma8"]] * np.sqrt(om / 0.3)}
if "vtx_s" in col:
    extra["a_star"] = np.sqrt(np.clip(allc[:, col["vtx_s"]], 0, None))


def q(x, f):
    o = np.argsort(x); cw = np.cumsum(w[o]) / w.sum(); return x[o][np.searchsorted(cw, f)]


print("\n3. posteriors (combined; mean, 68 %, 95 %, 99 % upper):")
for p in [p for p in ("vtx_s", "H0", "omega_cdm", "omega_b", "logA", "n_s", "tau_reio", "theta_s_100", "sigma8",
                      "rs_drag") if p in col] + list(extra):
    x = extra[p] if p in extra else allc[:, col[p]]
    print(f"   {p:12s} {np.average(x, weights=w):.5f}  68 %: {q(x, .16):.5f} - {q(x, .84):.5f}   "
          f"95 %: {q(x, .025):.5f} - {q(x, .975):.5f}   99 % upper {q(x, .99):.5f}")
if "vtx_s" in col:
    s = allc[:, col["vtx_s"]]
    for cut in (0.01, 0.02, 0.05):
        print(f"   P(a*^2 < {cut}) = {w[s < cut].sum() / w.sum():.4f}")
    print(f"   P(a* > 0.462) = {w[np.sqrt(s) > 0.462].sum() / w.sum():.4f};  P(a*^2 > 0.224) [c = 0.35 wall] = "
          f"{w[s > 0.2244].sum() / w.sum():.4f}")
    print(f"   min a*^2 sampled {s.min():.5f}; weight with a*^2 in [0.2375, 0.25]: {w[s > 0.2375].sum() / w.sum():.4f}")
    print(f"   best sample: -lnpost {allc[:, col['minuslogpost']].min():.3f} at a*^2 = "
          f"{s[np.argmin(allc[:, col['minuslogpost']])]:.4f}")

cov = np.cov(allc[:, [col[p] for p in samp]].T, aweights=w)
with open(f"planck_runs/mcmc/{model}_final.covmat", "w") as fh:
    fh.write("# " + " ".join(samp) + "\n")
    np.savetxt(fh, cov, fmt="%.8e")
np.savetxt(f"planck_runs/mcmc/{model}_final_samples.txt", allc, header=" ".join(names), fmt="%.8g")
print(f"\n4. wrote planck_runs/mcmc/{model}_final.covmat ({len(samp)} params) and {model}_final_samples.txt "
      f"({len(allc)} rows)")
