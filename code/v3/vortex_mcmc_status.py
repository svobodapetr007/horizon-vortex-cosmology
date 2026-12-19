"""
Status of the 4 independent PR4 + ACT chains of vortex_pr4act_mcmc.py (research, 27 Nov 2026).

Reads planck_runs/mcmc/<model>_<k>.1.txt (k = 1..4), drops the first 30 % of each chain as burn-in, and prints:
accepted samples per chain, the inter-chain Gelman-Rubin R-1 of the means (per parameter, worst), and the combined
posterior of a*^2 (mean, 68 % and 99 % upper edge, P(a* > 0.462)), S8, H0, sigma8.
For model ratppf it also states the pre-registered braiding trigger: 99 % upper edge of a*^2 > 0.21 -> use
c(a*^2) = 1.5 c_min = 9 a*^2 / (6 a*^2 + 2.5) in the braided chain instead of c = 0.35.

Usage: python vortex_mcmc_status.py [<model>]      (default ratppf)
"""
import sys

import numpy as np

model = sys.argv[1] if len(sys.argv) > 1 else "ratppf"
chains, names = [], None
for k in range(1, 5):
    path = f"planck_runs/mcmc/{model}_{k}.1.txt"
    try:
        with open(path) as fh:
            names = fh.readline().lstrip("#").split()
        d = np.loadtxt(path, ndmin=2)
    except (OSError, ValueError):
        print(f"chain {k}: no samples yet"); continue
    d = d[int(0.3 * len(d)):]
    chains.append(d)
    print(f"chain {k}: {len(d)} rows after burn-in, weight sum {d[:, 0].sum():.0f}")
if len(chains) < 2:
    sys.exit("need at least 2 chains with samples")
col = {n: i for i, n in enumerate(names)}
params = [n for n in names[2:] if not n.startswith("chi2") and not n.startswith("minuslog")]


def wmean(d, i):
    return np.average(d[:, i], weights=d[:, 0])


def wvar(d, i):
    m = wmean(d, i); return np.average((d[:, i] - m) ** 2, weights=d[:, 0])


R = {}
for p in params:
    i = col[p]
    means = np.array([wmean(c, i) for c in chains]); vars_ = np.array([wvar(c, i) for c in chains])
    W = vars_.mean()
    if W > 0:
        R[p] = means.var(ddof=1) / W
worst = max(R, key=R.get)
print(f"inter-chain R-1 (means): worst {worst} = {R[worst]:.3f};  " +
      ", ".join(f"{p} {R[p]:.3f}" for p in ("vtx_s", "H0", "omega_cdm", "logA", "A_planck") if p in R))

# Multivariate inter-chain R-1 over the sampled parameters (max eigenvalue of W^-1 B, as Cobaya's stop criterion);
# stricter than the per-parameter values above. The chains start from the same best point (under-dispersed), so this
# is optimistic early on; Cobaya's own per-chain split R-1 is in log_<model>_<k>.txt.
try:
    from cobaya.yaml import yaml_load_file
    upd = yaml_load_file(f"planck_runs/mcmc/{model}_1.updated.yaml")["params"]
    samp = [p for p, v in upd.items() if isinstance(v, dict) and "prior" in v and p in col]
    idx = [col[p] for p in samp]
    mu = np.array([np.average(c[:, idx], axis=0, weights=c[:, 0]) for c in chains])
    Wm = np.mean([np.cov(c[:, idx].T, aweights=c[:, 0]) for c in chains], axis=0)
    Li = np.linalg.inv(np.linalg.cholesky(Wm))
    print(f"multivariate inter-chain R-1 ({len(samp)} sampled params): "
          f"{np.linalg.eigvalsh(Li @ np.cov(mu.T) @ Li.T).max():.3f}   (target 0.02)")
except Exception as e:
    print(f"multivariate R-1 not computed: {e}")

allc = np.vstack(chains); w = allc[:, 0]


def summary(p):
    x = allc[:, col[p]]; o = np.argsort(x); cw = np.cumsum(w[o]) / w.sum()
    q = lambda f: x[o][np.searchsorted(cw, f)]
    return np.average(x, weights=w), q(0.16), q(0.84), q(0.99)


if "vtx_s" in col:
    m, lo, hi, u99 = summary("vtx_s")
    pa = w[np.sqrt(np.clip(allc[:, col["vtx_s"]], 0, None)) > 0.462].sum() / w.sum()
    print(f"a*^2 = {m:.4f}  (68 %: {lo:.4f} - {hi:.4f}; 99 % upper {u99:.4f});  P(a* > 0.462) = {pa:.3f}")
    if model == "ratppf":
        print("  pre-registered braiding trigger: " + ("SWITCH to c = 1.5 c_min(a*^2)" if u99 > 0.21 else "keep c = 0.35 fixed")
              + f"  (99 % upper edge {u99:.4f} vs 0.21)")
om = None
if all(k in col for k in ("omega_b", "omega_cdm", "H0")):
    om = (allc[:, col["omega_b"]] + allc[:, col["omega_cdm"]] + 0.06 / 93.14) / (allc[:, col["H0"]] / 100) ** 2
if om is not None and "sigma8" in col:
    S8 = allc[:, col["sigma8"]] * np.sqrt(om / 0.3)
    mS = np.average(S8, weights=w); sS = np.sqrt(np.average((S8 - mS) ** 2, weights=w))
    print(f"S8 = {mS:.4f} +- {sS:.4f}")
for p in ("H0", "sigma8", "omega_cdm"):
    if p in col:
        m, lo, hi, _ = summary(p); print(f"{p} = {m:.4f}  (68 %: {lo:.4f} - {hi:.4f})")
