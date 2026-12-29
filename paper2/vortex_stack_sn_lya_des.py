"""
Exact stacking of SN sample x Lya full shape x DES Y6 on the v3.0 chains: per-sample chi2 changes are added before averaging (29 Dec 2026).
SN: chi2 per sample from vortex_sn_swap.py; Lya: vortex_lya_fs.py; DES Y6: compressed S8, Omega_m with the LCDM-equivalent S8 (desy6 scripts).
Cross-check for the rational law: Savage-Dickey, ln B = ln[prior(0) / posterior density at a*^2 = 0], from the law's chain alone.
Output: planck_runs/mcmc/stack_report.txt
"""
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()): exec(open("vortex_des_y6_checks.py").read())
out = []; SNC = {"DES-Dovekie": 1, "Pantheon+": 2, "DES-Y5": 4}; COMB = ("base", "+Lya", "+DES", "+both"); MO = ("lcdm", "w0wa", "ratppf", "ratbraid"); X = {}; rng = np.random.default_rng(3)
for m in MO:
    S, q, w, om, s8, ly = Q[m]; s = np.loadtxt(M + f"sn_swap/{m}_sn.txt"); assert len(s) == len(w) and np.all(s[:, 0] == np.arange(len(w)))
    fs = [np.ones(1)] * 2 if m == "lcdm" else ratio(m, q, om); de = {"mean": np.mean(fs, 0), "shear": fs[0], "lens": fs[1]}; X[m] = dict(w=w, a=q("vtx_s") if "rat" in m else None, sn=s, ly=ly, des={k: -.5 * c2d(s8 * v, om, d) for k, v in de.items()}, om=om)
def LL(m, sn, cb, dk="mean"): x = X[m]; l = -.5 * (x["sn"][:, SNC[sn]] - x["sn"][:, 1]); return l + (x["ly"] if cb in ("+Lya", "+both") else 0) + (x["des"][dk] if cb in ("+DES", "+both") else 0)
def lnz(m, l): k = l.max(); return np.log(X[m]["w"] @ np.exp(l - k)) + k
def boot(m, l):                                                            # blocks of 50 rows keep the chain correlation
    n = len(l); nb = n // 50; I = np.arange(nb * 50).reshape(nb, 50); r = X[m]["w"] * np.exp(l - l.max()); A, B = r[:nb * 50].reshape(nb, 50).sum(1), X[m]["w"][:nb * 50].reshape(nb, 50).sum(1); i = rng.integers(0, nb, (400, nb)); return np.std(np.log(A[i].sum(1) / B[i].sum(1)))
def sddr(m, l):
    a, r = X[m]["a"], X[m]["w"] * np.exp(l - l.max()); r = r / r.sum(); R = []
    for hi, deg in ((.16, 2), (.18, 2), (.20, 3), (.22, 3)):
        e = np.linspace(.02, hi, 13); c_ = .5 * (e[1:] + e[:-1]); H = np.histogram(a, e, weights=r)[0]; v = np.histogram(a, e, weights=r ** 2)[0]; ok = H > 0; R.append(np.log(4) - np.polyval(np.polyfit(c_[ok], np.log(H[ok] / (e[1] - e[0])), deg, w=(H[ok] / np.sqrt(v[ok]))), 0))
    return np.mean(R), np.ptp(R) / 2
T = {}
out.append("ln B vs LCDM; +- is the reweighting error only (v3.0 evidence error ~0.3 comes on top)\n" + f"{'SN sample':12s} {'data':6s} " + "".join(f"{m:>16s}" for m in MO[1:]) + "     law - w0wa   ESS % LCDM/w0wa/law/braided      k-hat                    law from a*^2 -> 0    a*^2 (law)")
for sn in SNC:
    for cb in COMB:
        z, e, es, kh = {}, {}, {}, {}
        for m in MO:
            l = LL(m, sn, cb); z[m] = lnz(m, l); e[m] = boot(m, l); p = X[m]["w"] * np.exp(l - l.max()); p /= p.sum(); es[m] = 100 * (X[m]["w"] ** 2).sum() / (p ** 2).sum(); kh[m] = khat(l[rng.choice(len(l), 3000, p=X[m]["w"])]) if np.ptp(l) > 1e-9 else np.nan
            if m == "ratppf": A = p @ X[m]["a"], np.sqrt(p @ (X[m]["a"] - p @ X[m]["a"]) ** 2)
        B = {m: LN[m] + z[m] - z["lcdm"] for m in LN}; T[sn, cb] = B; sd = sddr("ratppf", LL("ratppf", sn, cb))
        out.append(f"{sn:12s} {cb:6s} " + "".join(f"  {B[m]:+6.2f} +- {np.hypot(e[m], e['lcdm']):.2f}" for m in LN) + f"     {B['ratppf'] - B['w0wa']:+.2f}       " + "/".join(f"{es[m]:3.0f}" for m in MO) + "        " + "/".join(f"{kh[m]:+.2f}" for m in MO) + f"   {sd[0]:+.2f} +- {sd[1]:.2f}   {A[0]:.3f} +- {A[1]:.3f}")
add = lambda sn, cb, m: T[sn, "base"][m] + T["DES-Dovekie", cb][m] - T["DES-Dovekie", "base"][m]
out.append("\nsum of separate shifts (the earlier estimate) vs exact, law, Pantheon+: " + ", ".join(f"{cb} {add('Pantheon+', cb, 'ratppf'):+.2f} / {T['Pantheon+', cb]['ratppf']:+.2f}" for cb in COMB[1:]))
for sn in ("DES-Dovekie", "Pantheon+"): out.append(f"DES weighting, {sn}, +both: " + "; ".join(f"{k}: " + ", ".join(f"{m} {LN[m] + lnz(m, LL(m, sn, '+both', k)) - lnz('lcdm', LL('lcdm', sn, '+both', k)):+.2f}" for m in LN) for k in ("shear", "mean", "lens")))
print("\n".join(out)); open(M + "stack_report.txt", "w").write("\n".join(out) + "\n")
