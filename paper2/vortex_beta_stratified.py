"""
Stratified version of the beta reweighting (28 Dec 2026): 100 random draws + 24 extra draws at low a*^2 (8 in -1.5..-1 sd, 16 below -1.5 sd).
Z(beta) = sum_strata (chain share) x mean of exp(-dchi2/2) in the stratum.  beta = 1 and 1.25 were not run for the extra draws (they do not
need low a*^2); there the 100 draws are used, still weighted by stratum.  Also tests the quadratic surrogate on the 24 new points.
Output: planck_runs/mcmc/beta_stratified_report.txt
"""
import contextlib, io
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): exec(open("vortex_beta_final.py").read().split('print("\\n".join(out))')[0])
w0 = S[:, 0] / S[:, 0].sum(); aS = S[:, c["vtx_s"]]; mu = w0 @ aS; sd = np.sqrt(w0 @ (aS - mu) ** 2); st_ = lambda a: np.digitize((a - mu) / sd, [-1.5, -1.0]); share = np.array([w0[st_(aS) == k].sum() for k in range(3)])
rows = np.loadtxt(M + "beta_lowa2_rows.txt", dtype=int); Q = {}
for f in glob.glob(M + "beta_post_low[0-3].txt"):
    for l in open(f):
        if l[0] != "#": t = l.split("#")[0].split(); Q.setdefault(int(t[0]), {})[float(t[2])] = np.array(t[3:], float)
Tn = np.array([[(Q[r][b] - Q[r][1.5]).sum() if b in Q[r] else np.nan for b in B] for r in rows]); An = np.full((len(rows), len(B), 2), np.nan)
for j, b in enumerate(B):
    if b in (1, 1.25): continue
    D = {}
    for k in range(4):
        r = np.load(M + f"isw_unwise_meas_{'' if b == 1.5 else f'beta{b}_'}low_{k}.npz"); nn = list(r["names"]); a = []
        for s, (sm, bs, l0) in SMAG.items():
            i = nn.index(s + "_xcorr"); G = 5 * sm - 2; m = ell >= l0; W = ((2 * ell + 1) / (r["tt"] * r["ref_gg"][i]))[m]; g0 = r["ref_gg"][i][m]; gg = r["br_gg"][:, i][:, m]
            bn = np.sqrt((W * g0 * g0).sum() / (W * gg * g0).sum(1))[:, None]; T0 = bs * r["ref_tg"][i][m] + G * r["ref_tm"][i][m]; Tm = bs * bn * r["br_tg"][:, i][:, m] + G * r["br_tm"][:, i][:, m]; a.append((W * Tm * T0).sum(1) / (W * T0 ** 2).sum())
        D.update(zip(r["row"].astype(int), np.array(a).T))
    An[:, j] = [D[r] for r in rows]
Kn = c2(An) - c2(np.ones(2)); an = aS[rows]; aa = np.r_[a2, an]; sa = st_(aa); res = [f"a*^2 {mu:.3f} +- {sd:.3f}; chain shares of the strata (below -1.5 sd, -1.5 to -1, above): {np.round(share, 3)}; draws: {[int((sa == k).sum()) for k in range(3)]}"]
res.append("extra draws, mean dchi2 (CMB) vs beta = 1.5: " + ", ".join(f"{b:g}: {v:+.2f} (min {u:+.2f})" for b, v, u in zip(B, Tn.mean(0), Tn.min(0)) if np.isfinite(v)))


def est(D, i):                                                                                    # i: indices into the combined draws
    Zb, ES, SH = [], [], []
    for j in range(len(B)):
        ii = i[np.isfinite(D[i, j])]; s = sa[ii]; ct = np.array([(s == k).sum() for k in range(3)]); v = share[s] / ct[s] * np.exp(-D[ii, j] / 2); Zb.append(np.log(v.sum())); ES.append(v.sum() ** 2 / (v ** 2).sum()); SH.append((v @ aa[ii] / v.sum() - mu) / sd)
        MX.append(v.max() / v.sum())
    return np.array(Zb), ES, SH


for title, D in (("CMB only", np.r_[T, Tn]), ("CMB + ISW", np.r_[T + K, Tn + Kn])):
    MX = []; lz, es, sh = est(D, np.arange(len(aa))); mx = MX[:]; d0 = [g(D[:n, j]) for j in range(len(B))]
    bs = np.array([est(D, np.concatenate([rng.choice(np.where(sa == k)[0], (sa == k).sum()) for k in range(3)]))[0] for _ in range(400)])
    res += [f"\n{title}\n beta   ln Z stratified    ln Z 100 draws    ESS   largest weight   shift of a*^2 (sd)"] + [f"{B[j]:5.2f}   {lz[j]:+6.2f} +- {bs[:, j].std():.2f}      {d0[j]:+6.2f}          {es[j]:5.1f}     {mx[j]:.2f}            {sh[j]:+.2f}" for j in range(len(B))]
    ip = lambda l: np.exp(PchipInterpolator(B, l, extrapolate=True)(x))
    for t, pr in PR.items(): z = [np.log((ip(l) * pr).sum() * dx) for l in bs]; u = [q(ip(l) * pr, .95) for l in bs]; res.append(f"   {t:27s} ln B {LNB + np.log((ip(lz) * pr).sum() * dx):.2f} +- {np.std(z):.2f}  (100 draws {LNB + np.log((ip(d0) * pr).sum() * dx):.2f});  median beta {q(ip(lz) * pr, .5):.2f}, 95% upper {q(ip(lz) * pr, .95):.2f} +- {np.std(u):.2f}")
print("\n".join(res)); open(M + "beta_stratified_report.txt", "w").write("\n".join(res) + "\n")
