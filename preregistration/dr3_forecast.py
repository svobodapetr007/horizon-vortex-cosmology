"""
DESI DR3 / Euclid BAO forecast for the rational law (research, 28 Dec 2026, before any DESI DR3 cosmology result).
Self-contained apart from ../code (vortex_full_tests.py and its data; run ../code/fetch_data.sh first).

Mock (Asimov, noise-free) data are generated from a truth model and refitted with LCDM, the rational law, the rational
shape with a free crossing (ratk) and w0wa. Because the mocks have no noise, chi2_min of a wrong model is the expected
Delta chi2 against the truth (excluding the noise contribution).
Data blocks (Gaussian):
  CMB   Planck 2018 distance priors (R, l_A, omega_b), as in vortex_full_tests.py; r_d tied to omega_b, omega_m by
        r_d = 147.05 (omega_m/0.1432)^-0.23 (omega_b/0.02236)^-0.13 Mpc (N_eff fixed)
  SN    DES-Dovekie today (full covariance, offset marginalised), compressed exactly onto spline nodes
  BAO   dr2      the published DESI DR2 covariance
        dr3cons  DR2 covariance x 3/5 (five years instead of three, no other gain)
        dr3full  DESI forecast table, 14,000 deg^2 (arXiv:2306.06307 Table 7, sigma(D_A/r_d), sigma(H r_d)), corr -0.4
                 between D_M and D_H (reproduces the table's isotropic column)
        +eucl1   Euclid DR1-like BAO, reconstructed mocks (arXiv:2605.03446 Table 5: z = 0.9 and 1.8; 1.2 and 1.5 are
                 interpolated here); +euclW: the same scaled by sqrt(1900/14000) (full wide survey; my scaling)
                 Euclid is treated as independent of DESI, although sky and redshift overlap: optimistic.
Usage: python dr3_forecast.py       Output: results/dr3_forecast.txt
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.environ.get("VORTEX_CODE", os.path.join(HERE, "..", "code"))
sys.path.insert(0, CODE)                                         # v1-v3 modules (vortex_full_tests, vortex_desy5)
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

import vortex_full_tests as ft


def rho_ratk(z, om, s2, k):
    """rho_DE(z)/rho_DE(0) for w = -1 + 2 s2 (k - u)/(k + u), u = om (1+z)^3; the rational law is k = 1."""
    u, u0 = om * (1 + z) ** 3, om
    return ((u / (k + u) ** 2) / (u0 / (k + u0) ** 2)) ** (2 * s2)


C, OG = ft.C, ft.OMEGA_G_H2
ZG = np.r_[np.linspace(0, 3.6, 1201)]; DZG = ZG[1] - ZG[0]
NODES = np.r_[0.005, np.linspace(0.02, 0.3, 12), np.linspace(0.36, 1.25, 14)]
BINS = [0.0, 0.2, 0.47, 1.0, 1e9]


def fDE(model, z, om, p):
    if model == "LCDM": return np.ones_like(z)
    if model == "rational": return rho_ratk(z, om, p[0], 1.0)
    if model == "ratk": return rho_ratk(z, om, p[0], p[1])
    if model == "w0wa": return ft.de_cpl(z, p[0], p[1])
    if model == "wbin":                                         # piecewise-constant w
        x = np.log1p(z); out = np.zeros_like(x)
        for i, w in enumerate(p):
            a, b = np.log1p(BINS[i]), np.log1p(BINS[i + 1]); out += 3 * (1 + w) * np.clip(x - a, 0, b - a)
        return np.exp(out)


def theory(model, th, zb):
    h, om, ob = th[0], th[1], th[2] / 100; p = th[3:]; orr = ft.omega_r(h); omh2 = om * h * h
    E = lambda z: np.sqrt(om * (1 + z) ** 3 + orr * (1 + z) ** 4 + (1 - om - orr) * fDE(model, z, om, p))
    iE = 1 / E(ZG); cum = np.r_[0, np.cumsum(0.5 * (iE[:-1] + iE[1:]) * DZG)]; dH0 = C / (100 * h)
    cs = CubicSpline(ZG, cum); sn = 5 * np.log10(cs(NODES))
    rd = 147.05 * (omh2 / 0.1432) ** -0.23 * (ob / 0.02236) ** -0.13
    bao = np.r_[dH0 * cs(zb) / rd, dH0 / E(zb) / rd]
    zs = ft.z_star(ob, omh2); u0, u1 = np.log1p(3.6), np.log1p(zs)
    zz = np.expm1(0.5 * (u1 - u0) * ft.GLX + 0.5 * (u1 + u0))
    I = cum[-1] + np.sum(0.5 * (u1 - u0) * ft.GLW * (1 + zz) / E(zz)); v0, v1 = np.log1p(zs), np.log1p(1e8)
    zr = np.expm1(0.5 * (v1 - v0) * ft.GLX + 0.5 * (v1 + v0)); R = 3 * ob / (4 * OG) / (1 + zr)
    rs = dH0 * np.sum(0.5 * (v1 - v0) * ft.GLW * (1 + zr) / np.sqrt(3 * (1 + R)) / E(zr))
    return sn, bao, np.array([np.sqrt(om) * I, np.pi * dH0 * I / rs, ob])


# ---- SN block: exact quadratic form on the spline nodes
_cwd = os.getcwd(); os.chdir(CODE); _, zsn, zh, mu, P = ft.load_dovekie(); os.chdir(_cwd); one = np.ones(len(mu))
Pm = P - np.outer(P @ one, P @ one) / (one @ P @ one)
W = np.array([CubicSpline(np.log(NODES), e)(np.log(zsn)) for e in np.eye(len(NODES))]).T
base = lambda z: 5 * np.log10(z)                                # smooth reference removed before splining
PSN = W.T @ Pm @ W; bSN = W.T @ Pm @ (mu - 5 * np.log10(1 + zh) - base(zsn)); cSN = None
ev, U = np.linalg.eigh(PSN); keep = ev > ev.max() * 1e-12; LSN = (U[:, keep] * np.sqrt(ev[keep])).T
snD = (U[:, keep] @ (U[:, keep].T @ bSN / ev[keep]))            # GLS node vector of the real data

# ---- BAO sets: (z, list of blocks (C_DM_frac, C_DH_frac, rho)); DV-only BGS of DR2 handled as an extra row
DR2M = os.path.join(HERE, "data", "desi_gaussian_bao_ALL_GCcomb_mean.txt")
m = np.loadtxt(DR2M, usecols=(0, 1))
q = [l.split()[2] for l in open(DR2M) if l[0] != "#"]
CD = np.loadtxt(os.path.join(HERE, "data", "desi_gaussian_bao_ALL_GCcomb_cov.txt"))
T7 = """0.05 6.65 13.92;0.15 2.57 5.40;0.25 1.64 3.41;0.35 1.37 2.70;0.45 1.25 2.38;0.55 1.05 1.99;0.65 .92 1.74;0.75 .84 1.56
0.85 .78 1.44;0.95 .87 1.52;1.05 1.25 2.04;1.15 1.24 1.80;1.25 1.26 1.80;1.35 1.30 1.82;1.45 1.37 1.89;1.55 1.87 2.46;1.65 3.39 4.76
1.75 3.48 4.87;1.85 3.67 5.14;1.95 3.83 5.36;2.05 4.22 5.90;2.15 2.02 2.16;2.25 2.14 2.24;2.35 2.33 2.36;2.45 2.56 2.52;2.55 2.9 2.77
2.65 3.38 3.11;2.75 3.95 3.5;2.85 4.69 4.05;2.95 5.59 4.71;3.05 6.73 5.51;3.15 8.47 6.78;3.25 10.73 8.41;3.35 14.48 11.1;3.45 19.92 14.8"""
T7 = np.array([[float(x) for x in r.split()] for r in T7.replace("\n", ";").split(";")])
EU = np.array([[0.9, 2.0, 3.4], [1.2, 1.9, 3.1], [1.5, 1.8, 2.8], [1.8, 1.7, 2.5]])


def aniso(T, scale=1.0):
    return [("frac", z, a * scale / 100, b * scale / 100, -0.4) for z, a, b in T]


SETS = {"dr2": [("cov", 1.0)], "dr3cons": [("cov", 0.6)], "dr3full": aniso(T7)}
for s in ("dr3cons", "dr3full"):
    SETS[s + "+eucl1"] = SETS[s] + aniso(EU); SETS[s + "+euclW"] = SETS[s] + aniso(EU, np.sqrt(1900 / 14000))
LCMB = np.linalg.cholesky(ft.CMB_PREC).T
zq = m[:, 0]; zu = np.unique(zq)


def whiten(name):
    """returns z array and function residual(model bao vector, truth bao vector) -> whitened residuals"""
    items = SETS[name]; fr = [i for i in items if i[0] == "frac"]; cv = [i for i in items if i[0] == "cov"]
    zb = np.r_[zu if cv else [], [i[1] for i in fr]]; n = len(zb)
    if cv: LI = np.linalg.inv(np.linalg.cholesky(CD * cv[0][1]))

    def dvec(b):                                                # DR2-format vector from (DM, DH) at zb
        dm, dh = b[:len(zu)], b[n:n + len(zu)]; i = np.searchsorted(zu, zq)
        return np.array([dm[j] if a == "DM_over_rs" else dh[j] if a == "DH_over_rs" else (zu[j] * dm[j] ** 2 * dh[j]) ** (1 / 3)
                         for a, j in zip(q, i)])
    off = len(zu) if cv else 0
    a1 = np.array([i[2] for i in fr]); a2 = np.array([i[3] for i in fr]); r = -0.4

    def res(b, t):
        out = []
        if cv: out.append(LI @ (dvec(b) - (t if t.ndim and len(t) == 13 else dvec(t))))
        if fr:
            x = (b[off:n] / t[off:n] - 1) / a1; y = (b[n + off:] / t[n + off:] - 1) / a2
            out += [x, (y - r * x) / np.sqrt(1 - r * r)]
        return np.concatenate(out)
    return zb, res


START = {"LCDM": [[]], "rational": [[0.13]], "ratk": [[0.15, 0.9], [0.1, 1.3]], "w0wa": [[-0.82, -0.65], [-0.95, -0.2]],
         "wbin": [[-0.9, -0.95, -1.1, -1.2]]}


def fit(model, name, D, sn=1.0, cmb=True, fix=None):
    """D = (sn nodes, bao, cmb); sn = weight of the SN chi2 (0: none); fix = {index: value}.
    Returns best parameters, chi2, covariance (Jacobian by central differences with absolute steps)."""
    zb, bres = whiten(name)

    fix = fix or {}

    def full(y):
        y = list(y); return np.array([fix[i] if i in fix else y.pop(0) for i in range(3 + len(START[model][0]))])

    def f(y):
        th = full(y); s, b, c = theory(model, th, zb)
        r = [bres(b, D[1]), LCMB @ (c - D[2]) if cmb else np.array([(th[2] - 2.236) / .055])]   # else: BBN-like omega_b
        if sn: r.append(np.sqrt(sn) * (LSN @ (s - base(NODES) - D[0])))
        r = np.concatenate(r); return np.where(np.isfinite(r), r, 1e3)
    fr = [i for i in range(3 + len(START[model][0])) if i not in fix]; xs = np.array([.005, .005, .015] + [.05] * 9)[fr]
    best = None
    for st in START[model]:
        jac = lambda y: np.array([(f(y + e) - f(y - e)) / (2 * e.max()) for e in np.diag(1e-3 * xs)]).T
        r = least_squares(f, np.array([0.675, 0.313, 2.236] + st)[fr], jac=jac, x_scale=xs, xtol=1e-11, ftol=1e-11, gtol=1e-11)
        if best is None or r.cost < best.cost: best = r
    return full(best.x), 2 * best.cost, np.linalg.pinv(best.jac.T @ best.jac)


def zc(model, th):
    if model in ("rational", "ratk"): return ((th[4] if model == "ratk" else 1) / th[1]) ** (1 / 3) - 1
    x = -(1 + th[3]) / th[4]; return x / (1 - x)                # CPL: w0 + wa z/(1+z) = -1


def perr(fn, th, cov):
    g = np.array([(fn(th + e) - fn(th - e)) / (2 * e.max()) for e in np.diag(1e-5 * np.ones(len(th)))]); return np.sqrt(g @ cov @ g)


if __name__ == "__main__":
    out = []; pr = lambda s="": (out.append(s), print(s, flush=True)); sg = lambda c, i: c[i, i] ** .5
    for lo, hi, ref in ((0, 1.1, .28), (1.1, 1.9, .39), (1.9, 3.5, .46)):
        t = T7[(T7[:, 0] > lo) & (T7[:, 0] < hi)]; a, b = t[:, 1], t[:, 2]; v = .84 * a * a * b * b / (a * a + b * b + .8 * a * b)
        pr(f"Table 7 check: aggregate isotropic {lo}<z<{hi}: {np.sum(1 / v) ** -.5:.3f} % (abstract {ref})")
    real = (snD, m[:, 1], ft.CMB_MEAN); truth = {}
    pr("\n== real data today: DES-Dovekie + DESI DR2 + Planck distance priors (r_d tied)")
    for mod in ("LCDM", "rational", "ratk", "w0wa"):
        x, c, cov = fit(mod, "dr2", real); truth[mod] = x
        s = f"  {mod:9s} chi2-rel {c:7.2f}  H0 {100 * x[0]:.2f}+-{100 * sg(cov, 0):.2f}  Om {x[1]:.4f}+-{sg(cov, 1):.4f}"
        s += "".join(f"  p{i} {x[i]:+.3f}+-{sg(cov, i):.3f}" for i in range(3, len(x)))
        if mod != "LCDM": s += f"  z_c {zc(mod, x):.3f}+-{perr(lambda t: zc(mod, t), x, cov):.3f}"
        pr(s)

    def mock(tr, name, th=None):
        th = truth[tr] if th is None else th; zb, _ = whiten(name); s, b, c = theory(tr, th, zb); return s - base(NODES), b, c
    pr("\n== error check by data combination (truth: LCDM for Om, w0wa best fit for w0, wa)")
    for name in ("dr2", "dr3cons", "dr3full"):
        _, _, c1 = fit("LCDM", name, mock("LCDM", name), sn=0, cmb=False); _, _, c2 = fit("w0wa", name, mock("w0wa", name), sn=0)
        _, _, c3 = fit("w0wa", name, mock("w0wa", name)); _, _, c4 = fit("w0wa", name, mock("w0wa", name), sn=4)
        pr(f"  {name:9s} BAO only LCDM s(Om) {sg(c1, 1):.4f} | BAO+CMB s(w0,wa) {sg(c2, 3):.3f},{sg(c2, 4):.3f} | +SN {sg(c3, 3):.3f},"
           f"{sg(c3, 4):.3f} | +SN with errors halved {sg(c4, 3):.3f},{sg(c4, 4):.3f}")
    CASES = [(n, 1) for n in SETS] + [("dr2", 4), ("dr3full", 4), ("dr3full+euclW", 4), ("dr3full+euclW", 16)]
    for tr in ("rational", "w0wa", "LCDM"):
        pr(f"\n== truth = {tr} at today's best fit {np.round(truth[tr], 4).tolist()}" + ("" if tr == "LCDM" else f", z_c = {zc(tr, truth[tr]):.3f}")
           + "; numbers after a model name: expected chi2 excess over the truth")
        for name, wsn in CASES:
            D = mock(tr, name); L = f"  {name + ('' if wsn == 1 else f' SNerr/{wsn ** .5:.0f}'):21s}"
            for mod in ("LCDM", "rational", "ratk", "w0wa"):
                if tr == "LCDM" and mod == "ratk": continue     # crossing undefined at zero amplitude
                x, ch, cov = fit(mod, name, D, sn=wsn); L += f" | {mod} {ch:5.2f}"
                e = "" if mod == "LCDM" or tr == "LCDM" else f" zc {zc(mod, x):.3f}+-{perr(lambda t: zc(mod, t), x, cov):.4f}"
                if mod == "rational": L += f" a2 {x[3]:.3f}+-{sg(cov, 3):.3f}"
                if mod == "w0wa": L += f" s {sg(cov, 3):.3f},{sg(cov, 4):.3f}"
                L += e
            pr(L)
    pr("\n== how far from the lock must the true crossing be?  expected chi2 excess of the locked law over a free crossing, truth = "
       "free-crossing law with u_c = k (other parameters at their best fit to today's data for that k)")
    KG = (0.5, 0.6, 0.7, 0.8, 1.0, 1.35, 1.75, 2.2); tk = {k: fit("ratk", "dr2", real, fix={4: k})[0] for k in KG}
    pr("  true z_c             " + "  ".join(f"{zc('ratk', tk[k]):5.2f}" for k in KG))
    for name, wsn in (("dr2", 1), ("dr3cons", 1), ("dr3full", 1), ("dr3full+euclW", 1), ("dr3full+euclW", 4)):
        pr(f"  {name + ('' if wsn == 1 else ' SNerr/2'):21s}" + "  ".join(f"{fit('rational', name, mock('ratk', name, tk[k]), sn=wsn)[1]:5.2f}" for k in KG))
    pr(f"\n== binned w (edges {BINS[:-1]}, inf), truth = rational: best fit +- error")
    for name, wsn in CASES:
        x, ch, cov = fit("wbin", name, mock("rational", name), sn=wsn)
        pr(f"  {name + ('' if wsn == 1 else f' SNerr/{wsn ** .5:.0f}'):21s} " + "  ".join(f"{x[i]:+.3f}+-{sg(cov, i):.3f}" for i in range(3, 7)))
    open(os.path.join(HERE, "results", "dr3_forecast.txt"), "w").write("\n".join(out) + "\n")
