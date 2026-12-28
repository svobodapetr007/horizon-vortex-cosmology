"""
Test statistics and pass/fail rules for DESI DR3 against the frozen v3.0 predictions (28 Dec 2026).

  G     -2 ln p(d_new | LCDM) + 2 ln p(d_new | law), frozen v3.0 predictive distributions, nothing refitted; > 0 favours the law.
        d_new = the information DR3 adds to DR2: C_new^-1 = C3^-1 - C2^-1, d_new = C_new (C3^-1 d3 - C2^-1 d2)
  Tn    chi2 of d_new against the law's predictive distribution (C_new + posterior covariance)
  lead  chi2(LCDM) - chi2(law); lock = chi2(law) - chi2(law with a free crossing); both refitted to
        DR3 + DES-Dovekie + Planck 2018 distance priors (dr3_forecast.py)
  ceiling  a*^2 refitted with no limits; fails if the best fit is above 1/4 and chi2(a*^2 = 1/4) - chi2(best) > 9
Usage: python dr3_rules.py simulate <rational|LCDM|w0wa|early|late> <N> <F>    mock DR3 with C3 = F C2, given the real DR2, SN, CMB
       python dr3_rules.py report                                             summary -> results/rules_calibration.txt
       python dr3_rules.py evaluate <mean file> <cov file>                    apply the rules (files in the DESI/Cobaya format)
'early' / 'late': free-crossing law with u_c = 0.5 / 2.2 (z_c ~ 0.18 / 0.92), other parameters refitted to today's data.
If DR3 uses other effective redshifts, d2 is first moved to them with the ratio of the frozen LCDM means; if its bins cannot be
matched one to one with DR2, G and Tn are computed on the full DR3 vector instead and labelled so.
"""
import sys

import numpy as np
from scipy.stats import chi2 as chi2d

import dr3_forecast as fc
from dr3_forecast import CD, HERE, LCMB, LSN, NODES, base, fit, ft, m, os, q, snD, theory, zc, zq

RES = os.path.join(HERE, "results")
Z = np.load(os.path.join(RES, "frozen_predictions.npz")); FROZEN = {k: (Z[k + "_mean"], Z[k + "_cov"]) for k in ("rational", "LCDM", "w0wa")}


def compress(b, zz, quantity):
    zu = np.unique(zz); n = len(zu); j = np.searchsorted(zu, zz)
    return np.array([b[i] if t[1] == "M" else b[n + i] if t[1] == "H" else (zu[i] * b[i] ** 2 * b[n + i]) ** (1 / 3) for t, i in zip(quantity, j)])


def refit(d, C, zz, quantity):
    """chi2, best fit of LCDM, law, free-crossing law to a BAO vector + real SN + CMB priors."""
    LI = np.linalg.inv(np.linalg.cholesky(C)); fc.whiten = lambda name: (np.unique(zz), lambda b, t: LI @ (compress(b, zz, quantity) - t))
    return {k: fit(k, None, (snD, d, ft.CMB_MEAN)) for k in ("LCDM", "rational", "ratk")}


def stats(dn, Cn, pred, r):
    def l(k):
        S = Cn + pred[k][1]; e = dn - pred[k][0]; c = e @ np.linalg.solve(S, e); return c, c + np.linalg.slogdet(S)[1]
    return dict(G=l("LCDM")[1] - l("rational")[1], Tn=l("rational")[0], lead=r["LCDM"][1] - r["rational"][1], lock=r["rational"][1] - r["ratk"][1],
                a2=r["rational"][0][3], a2_err=r["rational"][2][3, 3] ** .5, zc_free=zc("ratk", r["ratk"][0]), k_err=r["ratk"][2][4, 4] ** .5)


KEYS = ("G", "Tn", "lead", "lock", "a2", "zc_free")
if __name__ == "__main__" and sys.argv[1] == "simulate":
    tr, N, F = sys.argv[2], int(sys.argv[3]), float(sys.argv[4]); rng = np.random.default_rng([ord(c) for c in tr])
    mod = "ratk" if tr in ("early", "late") else tr; fx = {"early": {4: 0.5}, "late": {4: 2.2}}.get(tr, {})
    x, _, cov = fit(mod, "dr2", (snD, m[:, 1], ft.CMB_MEAN), fix=fx); free = [i for i in range(len(x)) if i not in fx]; Cn = CD * F / (1 - F); L = np.linalg.cholesky(Cn); out = []
    hi = {"rational": .25, "ratk": 1.0}.get(mod)
    while len(out) < N:
        th = x.copy(); th[free] = rng.multivariate_normal(x[free], cov[np.ix_(free, free)] if len(cov) == len(x) else cov)
        if hi and not 0 <= th[3] <= hi: continue
        dn = compress(theory(mod, th, np.unique(zq))[1], zq, q) + L @ rng.standard_normal(len(zq)); d3 = F * m[:, 1] + (1 - F) * dn
        s = stats(dn, Cn, FROZEN, refit(d3, F * CD, zq, q)); out.append([s[k] for k in KEYS])
    np.save(os.path.join(RES, f"sim_{tr}_{F}.npy"), np.array(out))
elif __name__ == "__main__" and sys.argv[1] == "report":
    r = refit(m[:, 1], CD, zq, q); out = [f"today, compressed likelihood with DR2: lead {r['LCDM'][1] - r['rational'][1]:.2f}, lock {r['rational'][1] - r['ratk'][1]:.2f}, a2 {r['rational'][0][3]:.3f}"]
    for F in (0.6, 0.44):
        out += ["", f"C3 = {F} C2 (errors x {F ** .5:.2f})", "truth     G mean/sd      P(G>0) P(G<-3) P(G<-6) | Tn mean P(Tn>22.4) P(Tn>29.8) | lead mean/sd  P(<6)  P(<4) | lock mean  P(>4)  P(>6.25) | a2 mean/sd    | free z_c mean/sd | any fail  any warning or fail"]
        for tr in ("rational", "LCDM", "w0wa", "early", "late"):
            G, T, le, lo, a, zz = np.load(os.path.join(RES, f"sim_{tr}_{F}.npy")).T; P = np.mean; fail = (T > 29.82) | (G < -6) | (le < 4) | (lo > 6.25)
            out.append(f"{tr:9s} {G.mean():+5.2f} / {G.std():4.2f}   {P(G > 0):.2f}   {P(G < -3):.3f}   {P(G < -6):.3f}  | {T.mean():5.1f}    {P(T > 22.36):.3f}     {P(T > 29.82):.3f}   | {le.mean():5.2f} / {le.std():4.2f}  {P(le < 6):.3f}  {P(le < 4):.3f} | "
                       f"{lo.mean():6.2f}    {P(lo > 4):.3f}  {P(lo > 6.25):.3f}    | {a.mean():.3f} / {a.std():.3f} | {zz.mean():.3f} / {zz.std():.3f}    | {P(fail):.3f}     {P(fail | (T > 22.36) | (G < -3) | (le < 6) | (lo > 4)):.3f}")
        out.append(f"({len(G)} mocks per truth)")
    print("\n".join(out)); open(os.path.join(RES, "rules_calibration.txt"), "w").write("\n".join(out) + "\n")
elif __name__ == "__main__" and sys.argv[1] == "evaluate":
    from dr3_predictions import frozen
    d3 = np.loadtxt(sys.argv[2], usecols=(0, 1)); q3 = [l.split()[2] for l in open(sys.argv[2]) if l.strip() and l[0] != "#"]; C3 = np.loadtxt(sys.argv[3]); z3, d3 = d3[:, 0], d3[:, 1]
    pred = frozen(z3, q3); r = refit(d3, C3, z3, q3); dn, Cn, note = d3, C3, "full DR3 vector (bins not matched to DR2, or DR3 not tighter than DR2 in every direction)"
    if len(q3) == len(q):                                          # match each DR2 row to the DR3 row of the same quantity nearest in z
        J = [min((i for i in range(len(q)) if q[i] == t), key=lambda i: abs(zq[i] - z), default=None) for z, t in zip(z3, q3)]
        if None not in J and len(set(J)) == len(J) and max(abs(zq[J] - z3)) < 0.1:
            s = pred["LCDM"][0] / FROZEN["LCDM"][0][J]; d2 = m[J, 1] * s; C2 = CD[np.ix_(J, J)] * np.outer(s, s); W = np.linalg.inv(C3) - np.linalg.inv(C2)
            if np.linalg.eigvalsh(W).min() > 0: Cn = np.linalg.inv(W); dn = Cn @ (np.linalg.solve(C3, d3) - np.linalg.solve(C2, d2)); note = "information added to DR2"
    s = stats(dn, Cn, pred, r); n = len(d3); t2, t3 = chi2d.isf(0.05, n), chi2d.isf(0.005, n)
    v = lambda x, a, b: "FAIL" if x > b else "WARNING" if x > a else "pass"
    print(f"Rules 1 and 2 use: {note}")
    print(f"1 consistency  Tn = {s['Tn']:.2f} for {n} bins (limits {t2:.1f}, {t3:.1f})   {v(s['Tn'], t2, t3)}")
    print(f"2 law vs LCDM  G = {s['G']:+.2f}   {v(-s['G'], 3, 6)}")
    print(f"3 lead         {s['lead']:.2f}   {v(-s['lead'], -6, -4)}")
    print(f"4 lock         {s['lock']:.2f}, free z_c = {s['zc_free']:.3f}   {v(s['lock'], 4, 6.25)}")
    cl = max(0, fit("rational", None, (snD, d3, ft.CMB_MEAN), fix={3: .25})[1] - r["rational"][1])      # whitening still set by refit()
    print(f"5 ceiling      a*^2 = {s['a2']:.3f} +- {s['a2_err']:.3f} without limits, chi2(1/4) - chi2(best) = {cl:.2f}   {'FAIL' if s['a2'] > .25 and cl > 9 else 'pass'}")
