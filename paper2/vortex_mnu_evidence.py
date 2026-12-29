"""
Evidence and mass-ordering analysis of the free sum-m_nu chains (research, 28 Dec 2026).

Four routes to ln B(PPF vs LCDM), both with sum m_nu ~ U[0, 0.6] eV:
  gauss : multivariate Gaussian from moments (the v3 estimator); suspect here, the posterior piles up at sum m_nu = 0
  semi  : ln Z = -<ln post> + H[m] + H[theta | m]; H[m] from a 1-D log-cubic density fit on m >= 0 (no Gaussian
          assumption at the wall), theta | m Gaussian with a mean quadratic in m
  k-NN  : vortex_knn_evidence.evidence, within-chain and cross-chain
  SD    : Savage-Dickey through the nested point sum m_nu = 0.06 eV (the v3 mass):
          ln B_free = ln B_v3 + ln p_LCDM(0.06) - ln p_PPF(0.06), p = marginal posterior density of sum m_nu
'synthetic' tests gauss / semi / k-NN on Metropolis chains of a unit Gaussian truncated at a wall whose position is
matched to each model (exact ln Z known).
Ordering: prior sum m_nu >= 0.059 (NO) or >= 0.10 eV (IO) by slicing (degenerate masses are an approximation).
Usage: python vortex_mnu_evidence.py | synthetic
"""
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm

from vortex_knn_evidence import KS, evidence

D = "planck_runs/mcmc/"; LNB_V3 = 5.542; MMAX = 0.6
rng = np.random.default_rng(28)


def logfit(m, w, deg=3, top=None):
    """ML fit of p(m) = exp(poly(m/s)) / norm on [0, top]; returns density function and differential entropy."""
    top = top or m.max() * 1.05; s = np.average(m, weights=w); g = np.linspace(0, top, 4001); dg = g[1] - g[0]
    P = np.array([(m / s) ** j for j in range(1, deg + 1)]); G = np.array([(g / s) ** j for j in range(1, deg + 1)])
    mom = np.average(P, axis=1, weights=w); tw = np.full(len(g), dg); tw[[0, -1]] /= 2

    def f(c):
        e = c @ G; mx = e.max(); I = np.exp(e - mx) @ tw; q = np.exp(e - mx) * tw / I
        return mx + np.log(I) - c @ mom, G @ q - mom
    r = minimize(f, np.r_[-1.0, np.zeros(deg - 1)], jac=True, method="BFGS")
    c = r.x; e = c @ G; lnI = e.max() + np.log(np.exp(e - e.max()) @ tw)
    return (lambda x: np.exp(sum(c[j - 1] * (x / s) ** j for j in range(1, deg + 1)) - lnI)), lnI - c @ mom


def semi(T, m, w, mlp):
    s = m / np.average(m, weights=w); A = np.c_[np.ones(len(m)), s, s ** 2]; sw = np.sqrt(w)[:, None]
    b = np.linalg.lstsq(A * sw, T * sw, rcond=None)[0]; C = np.cov((T - A @ b).T, aweights=w); d = T.shape[1]
    return -np.average(mlp, weights=w) + logfit(m, w)[1] + d / 2 * (1 + np.log(2 * np.pi)) \
        + 0.5 * np.linalg.slogdet(C)[1]


def load(model):
    names = open(f"{D}{model}_mnu_1.1.txt").readline().lstrip("# ").split(); ix = {n: i for i, n in enumerate(names)}
    from cobaya.yaml import yaml_load_file
    P = yaml_load_file(f"{D}{model}_mnu_1.updated.yaml")["params"]
    pars = [p for p, v in P.items() if isinstance(v, dict) and "prior" in v and p in ix and p != "mnu"]
    ch = [(lambda a: a[len(a) // 2:])(np.loadtxt(f"{D}{model}_mnu_{k}.1.txt")) for k in range(1, 5)]
    return [dict(T=c[:, [ix[p] for p in pars]], m=c[:, ix["mnu"]], w=c[:, 0], mlp=c[:, ix["minuslogpost"]]) for c in ch]


def cat(ch): return {k: np.concatenate([c[k] for c in ch]) for k in ch[0]}


def all_est(ch):
    a = cat(ch); lab = np.concatenate([np.full(len(c["w"]), i + 1) for i, c in enumerate(ch)])
    o = evidence(np.c_[a["T"], a["m"]], a["w"], a["mlp"], lab, list(range(1, len(ch) + 1)))
    return {"gauss": o["gauss"], "semi": semi(a["T"], a["m"], a["w"], a["mlp"]),
            **{f"within{k}": o["within"][k] for k in KS[1:]}, **{f"cross{k}": o["cross"][k] for k in KS[1:]}}


def corrected(ch, key):
    f = (lambda a: semi(a["T"], a["m"], a["w"], a["mlp"])) if key == "semi" else \
        (lambda a: evidence(np.c_[a["T"], a["m"]], a["w"], a["mlp"])["gauss"])
    full = f(cat(ch)); h = [f(cat(ch[:2])), f(cat(ch[2:]))]
    return full, h, 2 * full - np.mean(h)          # 1/N bias doubles in halves


def trunc_wall(ch):
    """wall position c (sigma units) of a truncated Gaussian matched to the mean/sd ratio of m."""
    a = cat(ch); mu = np.average(a["m"], weights=a["w"]); sd = np.sqrt(np.average((a["m"] - mu) ** 2, weights=a["w"]))
    g = np.linspace(-3, 4, 7001); h = norm.pdf(g) / norm.sf(g)       # x > g: mean - g = h - g, var = 1 + g h - h^2
    return g[np.argmin(np.abs((h - g) / np.sqrt(1 + g * h - h * h) - mu / sd))]


def synth(d, n_acc, c, r):
    s = 2.38 / np.sqrt(d); x = r.standard_normal(d); x[0] = c + abs(x[0]) * 0.5; lp = -0.5 * x @ x
    pts, ws = [x], [1]
    while len(pts) < 2 * n_acc:
        y = x + s * r.standard_normal(d)
        if y[0] > c and np.log(r.random()) < -0.5 * y @ y - lp:
            x, lp = y, -0.5 * y @ y; pts.append(x); ws.append(1)
        else:
            ws[-1] += 1
    X = np.array(pts[n_acc:]); w = np.array(ws[n_acc:], float)
    return dict(T=X[:, 1:], m=X[:, 0] - c, w=w, mlp=0.5 * (X ** 2).sum(1) + d / 2 * np.log(2 * np.pi))


M = {m: load(m) for m in ("ratppf", "lcdm")}
if len(sys.argv) > 1 and sys.argv[1] == "synthetic":
    B = {}
    for m, d in (("ratppf", 17), ("lcdm", 16)):
        c = trunc_wall(M[m]); n = int(np.mean([len(x["w"]) for x in M[m]])); ex = norm.logsf(c); E = []
        for seed in range(8):
            r = np.random.default_rng(500 * d + seed); E.append(all_est([synth(d, n, c, r) for _ in range(4)]))
        B[m] = {k: np.array([e[k] - ex for e in E]) for k in E[0]}
        print(f"{m}: d {d}, wall at {c:+.2f} sigma, {n} unique/chain, 8 seeds; estimator minus exact ln Z:")
        print("   " + "  ".join(f"{k} {v.mean():+.3f}+-{v.std(ddof=1):.3f}" for k, v in B[m].items()), flush=True)
    print("implied bias of ln B(PPF-LCDM): " + "  ".join(
        f"{k} {B['ratppf'][k].mean() - B['lcdm'][k].mean():+.3f}" for k in B["lcdm"]))
    sys.exit()

est = {m: all_est(M[m]) for m in M}
for m in M: print(m, "  ".join(f"{k} {v:.3f}" for k, v in est[m].items()))
print("ln B raw:", "  ".join(f"{k} {est['ratppf'][k] - est['lcdm'][k]:+.3f}" for k in est["lcdm"]))
for key in ("gauss", "semi"):
    c = {m: corrected(M[m], key) for m in M}
    print(f"{key}: halves/corrected", {m: (np.round(c[m][1], 3).tolist(), round(c[m][2], 3)) for m in M},
          f"ln B corrected {c['ratppf'][2] - c['lcdm'][2]:+.3f}")

# block bootstrap of the marginal quantities
BL = 500; steps = {m: [np.repeat(c["m"], c["w"].astype(int)) for c in M[m]] for m in M}


def boot(m, n=400):
    bl = [x[i:i + BL] for x in steps[m] for i in range(0, len(x) - BL + 1, BL)]
    for _ in range(n): yield np.concatenate([bl[j] for j in rng.integers(0, len(bl), len(bl))])


def stats(x):
    o = np.ones(len(x)); no, io = x[x >= .059], x[x >= .10]
    out = [logfit(x, o, dg)[0](0.06) for dg in (2, 3, 4)] + [np.mean((x > .05) & (x < .07)) / .02]
    return np.array(out + [logfit(x, o)[0](1e-9), len(no) / len(x), len(io) / len(x), np.quantile(no, .95), np.quantile(io, .95)])


full = {m: stats(np.concatenate(steps[m])) for m in M}; bs = {m: np.array([stats(x) for x in boot(m)]) for m in M}
lab = ["p(.06) deg2", "deg3", "deg4", "bin .05-.07", "p(0)", "P(NO)", "P(IO)", "95% | NO", "95% | IO"]
for m in M: print(m, "  ".join(f"{l} {v:.4g}+-{e:.2g}" for l, v, e in zip(lab, full[m], bs[m].std(0))))
dl = np.log(bs["ratppf"]) - np.log(bs["lcdm"]); d0 = np.log(full["ratppf"]) - np.log(full["lcdm"])
print("Savage-Dickey ln B_free:", "  ".join(f"{lab[i]} {LNB_V3 - d0[i]:+.3f}+-{dl[:, i].std():.3f}" for i in range(4)))
for m in M: print(f"{m}: ln Z(free) - ln Z(0.06) = {np.log(1 / MMAX) - np.log(full[m][1]):+.3f}  [prior 0-0.6]; "
                  f"ln B(NO vs free) {np.log(full[m][5] / ((MMAX - .059) / MMAX)):+.3f}, ln B(IO vs free) {np.log(full[m][6] / ((MMAX - .1) / MMAX)):+.3f}, "
                  f"ln B(IO vs NO) {np.log(full[m][6] / full[m][5] * (MMAX - .059) / (MMAX - .1)):+.3f}")
print(f"change of ln B(PPF-LCDM) with ordering prior: NO {d0[5]:+.3f}+-{dl[:, 5].std():.3f}   IO {d0[6]:+.3f}+-{dl[:, 6].std():.3f}")
