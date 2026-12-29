"""
Bayesian Suspiciousness of SN / BAO / CMB splits in LCDM, w0waCDM and the rational law (research, 28 Dec 2026).

Geometric concordance check only: DES-Dovekie (full covariance, offset marginalised), DESI DR2 BAO, Planck 2018 distance priors
(R, l_A, omega_b).  No CMB lensing, ISW or high-l information.
  ln R = ln Z_AB - sum ln Z_i;  ln I = sum D_KL,i - D_KL,AB;  ln S = ln R - ln I = <lnL>_AB - sum <lnL>_i  (no evidence needed)
  d = sum d_i - d_AB with d_i = 2 Var(ln L);  p = P(chi2_d > d - 2 ln S)   (Ong, Yallup & Handley, arXiv:2603.05472, eqs. 11-16)
Priors as in that paper: H0 U[20, 100], omega_b U[0.005, 0.1], omega_c U[0.001, 0.99], w0 U[-3, 1], wa U[-3, 2] with w0 + wa < 0 (my
addition); a*^2 U[0, 1/4].  r_d: sound-horizon integral to the Eisenstein-Hu drag redshift, normalised to 147.05 Mpc at the Planck point.
Usage: python vortex_suspiciousness.py run <LCDM|rational|w0wa> <S|B|C|SB|SC|BC|SBC> [nlive=600] [seed=1]    -> planck_runs/susp/
       python vortex_suspiciousness.py report
"""
import os, sys
import numpy as np
sys.path.insert(0, "../preregistration"); os.environ["VORTEX_CODE"] = os.getcwd()
AMAX = float(os.environ.get("AMAX", ".25")); OUT = "planck_runs/susp/" if AMAX == .25 else f"planck_runs/susp_a{AMAX:g}/"; os.makedirs(OUT, exist_ok=True)
MODELS = ("LCDM", "rational", "w0wa"); SUB = ("S", "B", "C", "SB", "SC", "BC", "SBC")


def setup():
    from scipy.interpolate import CubicSpline
    import dr3_forecast as fc
    from dr3_forecast import C, CODE, GX, LCMB, LSN, NODES, OG, ZG, DZG, base, fDE, ft, m, snD, whiten
    return locals()


def make(model, use):
    from scipy.interpolate import CubicSpline
    import dr3_forecast as f
    ft = f.ft; C, OG, ZG, DZG = f.C, f.OG, f.ZG, f.DZG; bn = f.base(f.NODES); zb, bres = f.whiten("dr2"); D = f.m[:, 1]

    def zdrag(ob, om): b1 = .313 * om ** -.419 * (1 + .607 * om ** .674); b2 = .238 * om ** .223; return 1291 * om ** .251 / (1 + .659 * om ** .828) * (1 + b1 * ob ** b2)

    def rs(z, ob, omh2, h, orr):                                            # early sound horizon in Mpc (matter + radiation)
        v0, v1 = np.log1p(z), np.log1p(1e8); x = np.expm1(.5 * (v1 - v0) * ft.GLX + .5 * (v1 + v0)); R = 3 * ob / (4 * OG) / (1 + x)
        E = np.sqrt(omh2 / h ** 2 * (1 + x) ** 3 + orr * (1 + x) ** 4); return C / (100 * h) * np.sum(.5 * (v1 - v0) * ft.GLW * (1 + x) / np.sqrt(3 * (1 + R)) / E)
    norm = 147.05 / rs(zdrag(.02236, .1432), .02236, .1432, .6736, ft.omega_r(.6736))

    def lnL(H0, ob, oc, *p):
        h = H0 / 100; omh2 = ob + oc + 0.06 / 93.14; om = omh2 / h ** 2; orr = ft.omega_r(h)
        if model == "w0wa" and p[0] + p[1] >= 0: return -1e30
        E2 = om * (1 + ZG) ** 3 + orr * (1 + ZG) ** 4 + (1 - om - orr) * f.fDE(model, ZG, om, p)
        if not np.all(np.isfinite(E2)) or E2.min() <= 1e-6: return -1e30
        iE = 1 / np.sqrt(E2); cum = np.r_[0, np.cumsum(.5 * (iE[:-1] + iE[1:]) * DZG)]; cs = CubicSpline(ZG, cum); L = 0.; dH = C / (100 * h)
        if "S" in use: r = f.LSN @ (5 * np.log10(cs(f.NODES)) - bn - f.snD); L -= .5 * r @ r
        if "B" in use: rd = norm * rs(zdrag(ob, omh2), ob, omh2, h, orr); r = bres(np.r_[dH * cs(zb), dH * CubicSpline(ZG, iE)(zb)] / rd, D); L -= .5 * r @ r
        if "C" in use:
            zs = ft.z_star(ob, omh2); u0, u1 = np.log1p(3.6), np.log1p(zs); z = np.expm1(.5 * (u1 - u0) * ft.GLX + .5 * (u1 + u0))
            e2 = om * (1 + z) ** 3 + orr * (1 + z) ** 4 + (1 - om - orr) * f.fDE(model, z, om, p)
            if e2.min() <= 0: return -1e30
            I = cum[-1] + np.sum(.5 * (u1 - u0) * ft.GLW * (1 + z) / np.sqrt(e2)); r = f.LCMB @ (np.array([np.sqrt(om) * I, np.pi * dH * I / rs(zs, ob, omh2, h, orr), ob]) - ft.CMB_MEAN); L -= .5 * r @ r
        return L if np.isfinite(L) else -1e30
    lo = np.array([20, .005, .001] + {"LCDM": [], "rational": [0], "w0wa": [-3, -3]}[model]); hi = np.array([100, .1, .99] + {"LCDM": [], "rational": [AMAX], "w0wa": [1, 2]}[model])
    return lnL, lo, hi


if __name__ == "__main__" and sys.argv[1] == "run":
    import dynesty
    mod, use = sys.argv[2:4]; n = int(sys.argv[4]) if len(sys.argv) > 4 else 600; seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    L, lo, hi = make(mod, use); f = lambda x: L(*x)
    s = dynesty.NestedSampler(f, lambda u: lo + u * (hi - lo), len(lo), nlive=n, bound="multi", sample="rslice" if len(lo) > 3 else "auto", rstate=np.random.default_rng(seed)); s.run_nested(dlogz=.005, print_progress=False)
    r = s.results; w = np.exp(r.logwt - r.logz[-1]); w /= w.sum(); l = r.logl; ml = w @ l; ok = l > -1e29
    np.savez(OUT + f"{mod}_{use}_{seed}.npz", x=r.samples[ok], w=w[ok], l=l[ok], lnZ=r.logz[-1], lnZe=r.logzerr[-1], ml=ml, d=2 * (w[ok] @ (l[ok] - ml) ** 2), n=1 / (w ** 2).sum(), lmax=l.max(), calls=r.ncall.sum())
    print(f"{mod:8s} {use:3s} lnZ {r.logz[-1]:9.3f} +- {r.logzerr[-1]:.3f}  <lnL> {ml:9.3f}  d {2 * (w[ok] @ (l[ok] - ml) ** 2):.2f}  chi2min {-2 * l.max():.2f}  ESS {1 / (w ** 2).sum():.0f}  calls {r.ncall.sum()}", flush=True)
elif __name__ == "__main__" and sys.argv[1] == "report":
    from scipy.stats import chi2, norm
    R = {}; out = []; rng = np.random.default_rng(0)
    for m in MODELS:
        for u in SUB:
            f = OUT + f"{m}_{u}_1.npz"
            if os.path.exists(f): R[m, u] = np.load(f)

    def boot(r):                                                            # error of <lnL> and d: resample by weight, ESS-sized
        k = int(r["n"]); p = r["w"] / r["w"].sum(); i = rng.choice(len(p), (300, k), p=p); l = r["l"][i]; return l.mean(1), 2 * l.var(1)
    out.append("model     data  lnZ (+-)            <lnL>    D_KL    d     chi2min")
    for (m, u), r in R.items(): out.append(f"{m:8s}  {u:4s} {r['lnZ']:8.3f} +- {r['lnZe']:.3f}  {r['ml']:8.3f}  {r['ml'] - r['lnZ']:6.2f}  {r['d']:5.2f}  {-2 * r['lmax']:7.2f}")
    out.append("\nsplit                      model      ln R            ln I    ln S            d              tension (sigma)   dchi2min")
    for name, ab, parts in (("BAO vs SN", "SB", ("S", "B")), ("CMB vs BAO", "BC", ("B", "C")), ("CMB vs SN", "SC", ("S", "C")), ("CMB vs (BAO+SN)", "SBC", ("SB", "C")), ("SN vs (CMB+BAO)", "SBC", ("BC", "S")), ("three-way", "SBC", ("S", "B", "C"))):
        for m in MODELS:
            if any((m, u) not in R for u in (ab, *parts)): continue
            A = R[m, ab]; P = [R[m, u] for u in parts]; lr = A["lnZ"] - sum(p["lnZ"] for p in P); le = np.sqrt(A["lnZe"] ** 2 + sum(p["lnZe"] ** 2 for p in P))
            S = A["ml"] - sum(p["ml"] for p in P); d = sum(p["d"] for p in P) - A["d"]; bA, bP = boot(A), [boot(p) for p in P]; Sb = bA[0] - sum(b[0] for b in bP); db = np.maximum(sum(b[1] for b in bP) - bA[1], .05)
            sg = lambda s, d: norm.isf(chi2.sf(np.maximum(d - 2 * s, 0), d) / 2); sb = sg(Sb, db)
            out.append(f"{name:25s}  {m:9s} {lr:+6.2f} +- {le:.2f}  {lr - S:6.2f}  {S:+6.2f} +- {Sb.std():.2f}  {d:5.2f} +- {db.std():.2f}  {sg(S, max(d, .05)):5.2f} +- {sb.std():.2f}     {-2 * (A['lmax'] - sum(p['lmax'] for p in P)):6.2f}")
    out.append("\nln B vs LCDM: " + "; ".join(f"{u}: " + ", ".join(f"{m} {R[m, u]['lnZ'] - R['LCDM', u]['lnZ']:+.2f}+-{np.hypot(R[m, u]['lnZe'], R['LCDM', u]['lnZe']):.2f}" for m in MODELS[1:] if (m, u) in R) for u in SUB))
    print("\n".join(out)); open(OUT + "report.txt", "w").write("\n".join(out) + "\n")
