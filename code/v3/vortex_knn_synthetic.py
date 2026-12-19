"""Ground-truth test of vortex_knn_evidence.evidence on N(0, I_d) posteriors (exact ln Z = 0). 8 Dec 2026.
Compares i.i.d. draws with Metropolis chains (4 chains, integer repeat weights, proposal 2.38/sqrt(d)) at the
unique-sample counts of the real runs. Usage: python vortex_knn_synthetic.py"""
import numpy as np
from vortex_knn_evidence import evidence, KS

def mlp_of(X): return 0.5 * (X ** 2).sum(1) + X.shape[1] / 2 * np.log(2 * np.pi)

def metropolis(d, n_acc, rng, scale_fac=1.0):
    s = scale_fac * 2.38 / np.sqrt(d); x = rng.standard_normal(d); lp = -0.5 * x @ x
    pts, ws = [x.copy()], [1]; burn = []
    while len(pts) < 2 * n_acc:                       # 50 % burn like the real analysis
        y = x + s * rng.standard_normal(d); lq = -0.5 * y @ y
        if np.log(rng.random()) < lq - lp: x, lp = y, lq; pts.append(x.copy()); ws.append(1)
        else: ws[-1] += 1
    return np.array(pts[n_acc:]), np.array(ws[n_acc:], float)

def summarize(tag, runs):
    g = np.mean([o["gauss"] for o in runs])
    wi = {k: np.mean([o["within"][k] for o in runs]) for k in KS}
    cr = {k: np.mean([o["cross"][k] for o in runs]) for k in KS}
    acc = np.mean([o["N"] / o["W"] for o in runs])
    print(f"{tag}: gauss {g:+.3f} | within " + " ".join(f"{wi[k]:+.2f}" for k in KS)
          + " | cross " + " ".join(f"{cr[k]:+.2f}" for k in KS) + f" | acc {acc:.2f}")
    return g, wi, cr

R = {}
for d, n in ((15, 730), (16, 2690)):                   # per-chain unique counts: LCDM (prelim) and Chains 1/2
    for mode in ("iid", "mh"):
        runs = []
        for seed in range(4):
            rng = np.random.default_rng(100 * d + seed)
            if mode == "iid":
                X = rng.standard_normal((4 * n, d)); w = np.ones(4 * n)
            else:
                ch = [metropolis(d, n, rng) for _ in range(4)]
                X = np.vstack([c[0] for c in ch]); w = np.concatenate([c[1] for c in ch])
            lab = np.repeat([1, 2, 3, 4], len(X) // 4) if mode == "iid" else \
                np.concatenate([np.full(len(c[0]), i + 1) for i, c in enumerate(ch)])
            runs.append(evidence(X, w, mlp_of(X), lab, [1, 2, 3, 4]))
        R[(d, mode)] = summarize(f"d={d} n/chain={n} {mode:3s} (4 seeds; exact lnZ = 0)", runs)
# same-size control: d=15 at the Chain 1/2 count, to separate dimension from sample size
for mode in ("mh",):
    runs = []
    for seed in range(4):
        rng = np.random.default_rng(999 + seed); ch = [metropolis(15, 2690, rng) for _ in range(4)]
        X = np.vstack([c[0] for c in ch]); w = np.concatenate([c[1] for c in ch])
        lab = np.concatenate([np.full(len(c[0]), i + 1) for i, c in enumerate(ch)])
        runs.append(evidence(X, w, mlp_of(X), lab, [1, 2, 3, 4]))
    R[(15, "mh_big")] = summarize("d=15 n/chain=2690 mh  (control)", runs)
print("\nimplied ln B bias (16D Chains-1/2-like minus 15D LCDM-like), MH:")
for key in ("within", "cross"):
    i = 1 if key == "within" else 2
    print(f"  {key}: " + " ".join(f"k={k} {R[(16,'mh')][i][k]-R[(15,'mh')][i][k]:+.2f}" for k in KS))
print(f"  gauss: {R[(16,'mh')][0]-R[(15,'mh')][0]:+.3f}")
