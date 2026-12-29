"""
Marginal likelihood and posterior of beta = c / c_min(a*^2) from 100 draws of the beta = 1.5 chain (28 Dec 2026).
CMB: planck_runs/mcmc/beta_post_{0-3,b0-b3,c0-c3}.txt (full likelihood, vortex_beta_posterior.py).  ISW: unWISE Blue + Green with measured
windows for the same draws and betas (vortex_isw_unwise_measured.py), folded in draw by draw.
ln B is relative to LCDM: 7.336 (v3, beta = 1.5) + ln < integral dbeta pi(beta) exp(-dchi2/2) >.
Output: planck_runs/mcmc/beta_final_report.txt
"""
import glob
import numpy as np
from scipy.interpolate import PchipInterpolator


def khat(lw):
    """Pareto tail index of importance weights (Zhang & Stephens 2009 fit with the PSIS prior of Vehtari et al.); lw = ln weights."""
    x = np.sort(np.exp(lw - lw.max())); S = len(x); m = int(np.ceil(min(.2 * S, 3 * np.sqrt(S)))); t = x[-m:] - x[-m - 1]
    if t[0] <= 0 or t[-1] <= 1e-12: return np.nan
    M = 30 + int(np.sqrt(m)); b = 1 / t[-1] + (1 - np.sqrt(M / (np.arange(1, M + 1) - .5))) / 3 / t[int(m / 4 + .5) - 1]; k = np.array([np.mean(np.log1p(-v * t)) for v in b])
    L = m * (np.log(-b / k) - k - 1); w = np.array([1 / np.exp(L - v).sum() for v in L]); k = np.mean(np.log1p(-(b @ w) * t)); return (k * m + .5 * 10) / (m + 10)


B = np.array([1, 1.25, 1.5, 2, 3, 4, 5, 6.5]); J0 = 2; LNB = 7.336; M = "planck_runs/mcmc/"; rng = np.random.default_rng(1); R = {}
for f in glob.glob(M + "beta_post_[0-3].txt") + glob.glob(M + "beta_post_b[0-3].txt") + glob.glob(M + "beta_post_c[0-3].txt"):
    for l in open(f):
        if l[0] != "#": t = l.split("#")[0].split(); R.setdefault(int(t[0]), {})[float(t[2])] = np.array(t[3:], float)
f = M + "ratbraid_final_samples.txt"; nm = open(f).readline().lstrip("# ").split(); S = np.loadtxt(f); c = {n: i for i, n in enumerate(nm)}
idx = np.random.default_rng(77).choice(len(S), 100, p=S[:, 0] / S[:, 0].sum()); draws = [r for r in idx if r in R and all(b in R[r] for b in B)]; n = len(draws)          # repeats count twice
X = np.array([[R[r][b] - R[r][1.5] for b in B] for r in draws]); T = X.sum(2); bad = ~np.isfinite(T); T[bad] = 1e3; P = S[draws]; a2 = P[:, c["vtx_s"]]; h = P[:, c["H0"]] / 100
par = {"logA": P[:, c["logA"]], "tau": P[:, c["tau_reio"]], "Omega_m": (P[:, c["omega_b"]] + P[:, c["omega_cdm"]] + .06 / 93.14) / h ** 2, "H0": 100 * h, "a*^2": a2, "n_s": P[:, c["n_s"]]}
st = np.array([sum(P[k, c["chi2__" + q]] for q in ("planck_2018_lowl.TT", "planck_2018_lowl.EE", "planck_NPIPE_highl_CamSpec.TTTEEE", "act_dr6_lenslike.ACTDR6LensLike")) for k in range(n)]); rec = np.array([R[r][1.5].sum() for r in draws])
out = [f"{n} draws ({len(set(draws))} distinct); failed evaluations {bad.sum()}; recomputed minus stored chi2 at beta = 1.5: mean {np.mean(rec - st):+.3f}, largest {np.abs(rec - st).max():.3f}"]
g = lambda d: np.log(np.mean(np.exp(-(d - d.min()) / 2), 0)) - d.min() / 2; bi = rng.integers(0, n, (1000, n)); wt = lambda d: (lambda w: w / w.sum())(np.exp(-(d - d.min()) / 2)); ess = lambda d: 1 / (wt(d) ** 2).sum()
out.append(" beta  ln[Z/Z(1.5)]     ESS  largest weight | mean dchi2 lowTT CamSpec lensing | correlation of ln(weight) with " + "  ".join(par))
for j, b in enumerate(B):
    d = T[:, j]; e = np.std([g(d[i]) for i in bi]); co = "  ".join("  -  " if j == J0 else f"{np.corrcoef(-d, v)[0, 1]:+.2f}" for v in par.values())
    out.append(f"{b:5.2f}  {g(d):+6.2f} +- {e:.2f}   {ess(d):5.1f}   {wt(d).max():.2f}          | {np.nanmean(X[:, j, 0]):+6.2f} {np.nanmean(X[:, j, 2]):+6.2f} {np.nanmean(X[:, j, 3]):+6.2f}      | {co}")
out.append("shift of the reweighted mean, in posterior standard deviations: " + "  ".join(par))
for j, b in enumerate(B):
    if j != J0: w = wt(T[:, j]); out.append(f"{b:5.2f}  " + "  ".join(f"{(w @ v - v.mean()) / v.std():+.2f}" for v in par.values()))

x = np.linspace(1, 1 / .15, 1500); dx = x[1] - x[0]; ext = lambda t: np.exp(-np.array([PchipInterpolator(B, y, extrapolate=True)(x) for y in t]) / 2)      # per draw, 6.5-6.67 extrapolated
PR = {"flat in 1/beta, [0.15, 1]": x ** -2. / .85, "log-uniform, [1, 6.67]": 1 / x / np.log(1 / .15), "flat in beta, [1, 6.5]": (x <= 6.5) / 5.5, "flat in beta, [1, 5]": (x <= 5) / 4, "flat in beta, [1, 4]": (x <= 4) / 3}
q = lambda p, y: np.interp(y, np.cumsum(p) / p.sum(), x)


def table(title, L, base):
    out.append(f"\n{title}\n  prior                        ln B vs LCDM      median beta   68%            95% upper        ESS   mean a*^2")
    for t, pr in PR.items():
        w = (L * pr).sum(1) * dx; p = L.mean(0) * pr; bs = [(np.log(w[i].mean()), q(L[i].mean(0) * pr, .95)) for i in bi[:400]]
        out.append(f"  {t:27s}  {base + np.log(w.mean()):5.2f} +- {np.std([s[0] for s in bs]):.2f}   {q(p, .5):5.2f}        {q(p, .16):.2f}-{q(p, .84):.2f}   {q(p, .95):5.2f} +- {np.std([s[1] for s in bs]):.2f}   {w.sum() ** 2 / (w ** 2).sum():5.1f}   {w @ a2 / w.sum():.3f}")




def gate(title, D):
    lim = min(1 - 1 / np.log10(n), .7); out.append(f"\n{title}\n beta   ESS   largest weight   k-hat (limit {lim:.2f}, unreliable > 0.7)   shift of <a*^2> in sd")
    for j, b in enumerate(B):
        w = wt(D[:, j]); out.append(f"{b:5.2f}  {ess(D[:, j]):5.1f}      {w.max():.2f}              {khat(-D[:, j] / 2) if np.ptp(D[:, j]) > 1e-9 else np.nan:+.2f}                                   {(w @ a2 - a2.mean()) / a2.std():+.2f}")


gate("RELIABILITY, CMB only", T)
L = ext(T); table("CMB only (v3 likelihood stack)", L, LNB)
SMAG = {"Blue": (.455, 1.50, 7), "Green": (.648, 2.23, 20)}; ell = np.arange(2, 101); dat = np.array([.73, 1.]); C = np.outer([.34, .39], [.34, .39]) * (.6 * np.eye(2) + .4); I = np.linalg.inv(C); c2 = lambda a: np.einsum("...i,ij,...j", a - dat, I, a - dat)
try:
    A = np.full((n, len(B), 2), np.nan)
    for j, b in enumerate(B):
        D = {}
        for k in range(4):
            r = np.load(M + f"isw_unwise_meas_{'' if b == 1.5 else f'beta{b}_'}{k}.npz"); nn = list(r["names"]); a = []
            for s, (sm, bs, l0) in SMAG.items():
                i = nn.index(s + "_xcorr"); G = 5 * sm - 2; m = ell >= l0; W = ((2 * ell + 1) / (r["tt"] * r["ref_gg"][i]))[m]; g0 = r["ref_gg"][i][m]; gg = r["br_gg"][:, i][:, m]
                bn = np.sqrt((W * g0 * g0).sum() / (W * gg * g0).sum(1))[:, None]; T0 = bs * r["ref_tg"][i][m] + G * r["ref_tm"][i][m]; Tm = bs * bn * r["br_tg"][:, i][:, m] + G * r["br_tm"][:, i][:, m]; a.append((W * Tm * T0).sum(1) / (W * T0 ** 2).sum())
            D.update(zip(r["row"].astype(int), np.array(a).T))
        A[:, j] = [D[r] for r in draws]
    K = c2(A) - c2(np.ones(2)); out.append("\nISW, same draws: beta: A Blue / A Green (mean), ln<exp(-dchi2/2)> vs LCDM without CMB weights: " + "; ".join(f"{b:g}: {A[:, j, 0].mean():.2f} / {A[:, j, 1].mean():.2f}, {g(K[:, j]):+.2f}" for j, b in enumerate(B)))
    gate("RELIABILITY, CMB + ISW", T + K)
    table("CMB + unWISE Blue + Green ISW (dchi2 vs LCDM added draw by draw)", ext(T + K), LNB); out.append(f"  fixed beta = 1.5 with ISW: ln B {LNB + g(K[:, J0]):.2f}")
except FileNotFoundError as e: out.append(f"\nISW not complete yet: {e.filename}")
print("\n".join(out)); open(M + "beta_final_report.txt", "w").write("\n".join(out) + "\n")
