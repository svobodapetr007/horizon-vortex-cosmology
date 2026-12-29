"""
CMB-SPA preview with compressed CMB likelihoods (CMBComp, arXiv:2606.18455; numbers from its repository, cmb_data.py) (29 Dec 2026).
Stack: compressed CMB + DESI DR2 BAO (Lya BAO point or Lya full shape) + DES-Dovekie.  One common CMB likelihood per comparison: ln B between
models is meaningless if each model gets its own mean, so every compression is applied to all models.
Vectors at fixed z* = 1090: R = sqrt(omega_m) 100 D_M / c, l_A = pi D_M / r_s, omega_b (+ omega_cdm).  omega_m includes neutrinos, except in
CMB-4nuw, whose published mean is only consistent with omega_b + omega_cdm (as its README says).
Planck counterpart: same vector from the v3.0 chains (CamSpec NPIPE + low-l + ACT DR6 lensing), BAO and SN information removed by Gaussian
deconvolution; once from LCDM and once from w0wa chains, as CMBComp does for SPA.
Evidence: adaptive importance sampling (Student-t), flat priors as in v3.0.     Output: planck_runs/mcmc/cmbspa_preview.txt
"""
import os, sys
import numpy as np
sys.path.insert(0, "../preregistration"); os.environ["VORTEX_CODE"] = os.getcwd()
import dr3_forecast as fc
from vortex_lya_fs import E2, OLD, NEW, chi, zb, kind, CL, M, OG
G4, W4 = np.polynomial.legendre.leggauss(5); GL, WL = np.polynomial.legendre.leggauss(60); NOD = fc.NODES; ZU = np.unique(np.r_[NOD, zb]); iS = np.searchsorted(ZU, NOD); bn = fc.base(NOD); out = []
MOD = {"lcdm": "lcdm", "rat": "rat", "w0wa": "w0wa"}


def geom(P, mod):
    """SN residual vector, BAO vector, (R incl. nu, R cb, l_A) for arrays of parameters"""
    d = CL / (100 * P["h"]); e = np.r_[0, ZU]; cum = np.zeros((len(ZU) + 1, len(d))); iE = lambda z: 1 / np.sqrt(np.maximum(E2(z, P, mod)[0], 1e-8))
    for i in range(len(ZU)): a, b = e[i], e[i + 1]; cum[i + 1] = cum[i] + sum(.5 * (b - a) * w * iE(.5 * (b - a) * g + .5 * (a + b)) for g, w in zip(G4, W4))
    D = cum[1:]; l0, l1 = np.log1p(ZU[-1]), np.log(1091.); DS = D[-1] + sum(.5 * (l1 - l0) * w * np.exp(y) * iE(np.exp(y) - 1) for g, w in zip(GL, WL) for y in (.5 * (l1 - l0) * g + .5 * (l1 + l0),))
    u1 = np.sqrt(1 / 1091.); rs = 0.
    for g, w in zip(GL, WL): u = .5 * u1 * (g + 1); a = u * u; rs = rs + .5 * u1 * w * 2 * u / a ** 2 * iE(1 / a - 1) / np.sqrt(3 * (1 + 3 * P["ob"] * a / (4 * OG)))
    bao = np.empty((len(d), len(zb)))
    for i, z in enumerate(zb): dm = d * D[np.searchsorted(ZU, z)] / P["rd"]; dh = d * iE(z) / P["rd"]; bao[:, i] = dm if "DM" in kind[i] else dh if "DH" in kind[i] else (z * dm ** 2 * dh) ** (1 / 3)
    sn = (5 * np.log10(D[iS]).T - bn - fc.snD) @ fc.LSN.T; om = E2(0., P, mod)[1]; return (sn ** 2).sum(1), bao, np.sqrt(om) * DS, np.sqrt((P["ob"] + P["oc"])) / P["h"] * DS, np.pi * DS / rs


def rdfun(S):                                                              # r_d(omega_b, omega_cb) fitted to the chain's CLASS values
    X = np.c_[np.ones(len(S["rd"])), np.log(S["ob"]), np.log(S["ob"] + S["oc"]), S["mt"]]; k = np.linalg.lstsq(X, np.log(S["rd"]), rcond=None)[0]; out.append(f"   r_d fit: largest relative error {np.abs(X @ k - np.log(S['rd'])).max():.1e}"); return lambda ob, oc, mt: np.exp(k[0] + k[1] * np.log(ob) + k[2] * np.log(ob + oc) + k[3] * mt)


def chain(m):
    f = M + m + "_final_samples.txt"; nm = open(f).readline().lstrip("# ").split(); S = np.loadtxt(f); q = lambda n: S[:, nm.index(n)]; P = {"h": q("H0") / 100, "ob": q("omega_b"), "oc": q("omega_cdm"), "rd": q("rs_drag"), "Nm": 1, "m": .06, "Nur": 2.0328, "mt": np.full(len(S), .06), "w": q("weight") / q("weight").sum()}
    if "mnu" in m: P.update(Nm=3, mt=q("mnu"), m=q("mnu") / 3, Nur=.00641)
    if "w0wa" in m: P.update(w0=q("w0_fld"), wa=q("wa_fld"))
    if "rat" in m: P["s"] = q("vtx_s")
    P["chiSN"] = q("chi2__sn.desdovekie"); P["chiB"] = q("chi2__bao.desi_dr2.desi_bao_all"); return P


def planck_from(m, mod):
    P = chain(m); sn, bao, R, Rc, lA = geom(P, mod); w = P["w"]; x = np.c_[R, lA, P["ob"]]; mu = w @ x; C = (x - mu).T @ ((x - mu) * w[:, None]); g = chi(bao, OLD) + sn
    out.append(f"{m}: check vs stored chi2, largest difference BAO {np.abs(chi(bao, OLD) - P['chiB']).max():.3f}, SN (offset removed) {np.ptp(sn - P['chiSN']):.3f}")
    # local quadratic of the BAO + SN chi2, marginalised over the other directions: regress on x
    s = np.sqrt(np.diag(C)); y = (x - mu) / s; I = [(i, j) for i in range(3) for j in range(i, 3)]; X = np.c_[np.ones(len(y)), y, *[y[:, i] * y[:, j] for i, j in I]]; k = np.linalg.lstsq(X * np.sqrt(w)[:, None], g * np.sqrt(w), rcond=None)[0]; H = np.zeros((3, 3))
    for (i, j), v in zip(I, k[4:]): H[i, j] += v; H[j, i] += v
    Fp = np.linalg.inv(C / np.outer(s, s)); F = Fp - H / 2; b = -(-k[1:4] / 2); mc = np.linalg.solve(F, b); return mu + mc * s, np.linalg.inv(F) * np.outer(s, s)


def evid(mod, like, bao, P0, mnu=False, seed=0, n=30000, useSN=True):
    rng = np.random.default_rng(seed); nm = ["h", "ob", "oc"] + {"lcdm": [], "rat": ["s"], "w0wa": ["w0", "wa"]}[mod] + (["mt"] if mnu else []); lo = dict(h=.4, ob=.019, oc=.09, s=0., w0=-3., wa=-3., mt=0.); hi = dict(h=1., ob=.026, oc=.15, s=.25, w0=1., wa=2., mt=.6)
    X0 = np.array([P0[k] if k in P0 else np.abs(rng.normal(0, .05, len(P0["h"]))) for k in nm]).T; mu = P0["w"] @ X0; C = np.cov(X0.T, aweights=P0["w"]) * 2; d = len(nm); nu = 6; L_ = np.array([lo[k] for k in nm]); H_ = np.array([hi[k] for k in nm]); rd = P0["rdf"]
    from scipy.special import gammaln
    for it in range(6):
        N = n if it == 5 else 5000; Lc = np.linalg.cholesky(C); t = rng.standard_normal((N, d)) / np.sqrt(rng.chisquare(nu, N) / nu)[:, None]; x = mu + t @ Lc.T; lq = gammaln((nu + d) / 2) - gammaln(nu / 2) - d / 2 * np.log(nu * np.pi) - np.log(np.diag(Lc)).sum() - (nu + d) / 2 * np.log1p((t ** 2).sum(1) / nu)
        ok = np.all((x > L_) & (x < H_), 1); x, lq = x[ok], lq[ok]; P = {k: x[:, i] for i, k in enumerate(nm)}; mt = P.get("mt", np.full(len(x), .06)); P.update(rd=rd(P["ob"], P["oc"], mt), **(dict(Nm=3, m=mt / 3, Nur=.00641) if mnu else dict(Nm=1, m=.06, Nur=2.0328)))
        sn, b, R, Rc, lA = geom(P, mod); sn = sn * useSN; mean, cov, kind_ = like; v = np.c_[Rc if kind_ == "cb" else R, lA, P["ob"], P["oc"]][:, :len(mean)] - mean; c = sn + chi(b, bao) + np.einsum("ni,ij,nj->n", v, np.linalg.inv(cov), v); lw = -c / 2 - lq; lm = lw.max(); w = np.exp(lw - lm); Z = np.log(w.sum() / N) + lm; ess = w.sum() ** 2 / (w ** 2).sum(); w /= w.sum(); mu = w @ x; C = np.cov(x.T, aweights=w) * 1.3 + 1e-14 * np.eye(d)
    vol = sum(np.log(hi[k] - lo[k]) for k in ("s", "w0", "wa") if k in nm); q95 = np.nan
    if mnu: o = np.argsort(mt); q95 = np.interp(.95, np.cumsum(w[o]), mt[o])
    return dict(Z=Z - vol, ess=ess, c=c.min(), a2=(w @ P["s"], np.sqrt(w @ (P["s"] - w @ P["s"]) ** 2)) if mod == "rat" else None, w=(w @ P["w0"], np.sqrt(w @ (P["w0"] - w @ P["w0"]) ** 2), w @ P["wa"], np.sqrt(w @ (P["wa"] - w @ P["wa"]) ** 2)) if mod == "w0wa" else None, om=w @ E2(0., P, mod)[1], h=w @ P["h"], q95=q95)


sy = lambda t, n: np.array([float(x) for x in t.split()]).reshape(n, n)
SPA = {"SPA, CMB-3 (from LCDM)": (np.array([1.75371563, 301.817099, .0223810136]), sy("9.80795301e-06 -1.32679233e-06 -1.23163722e-07 -1.32679233e-06 4.81316522e-03 1.76149545e-06 -1.23163722e-07 1.76149545e-06 8.84292496e-09", 3), "m"),
       "SPA, CMB-3w (from w0wa)": (np.array([1.74812054, 301.841594, .0224506060]), sy("1.02132173e-05 -3.08317071e-06 -1.30302415e-07 -3.08317071e-06 4.98905121e-03 1.83446791e-06 -1.30302415e-07 1.83446791e-06 9.25803226e-09", 3), "m")}
SPN = {"SPA, CMB-4nu (from LCDM)": (np.array([1.75277391, 301.820777, .0223889722, .120971739]), sy("2.33070397e-05 -2.87734789e-05 -1.76597698e-07 4.08257293e-06 -2.87734789e-05 4.61484671e-03 1.81502764e-06 -1.16800219e-05 -1.76597698e-07 1.81502764e-06 9.14272244e-09 -3.54935793e-08 4.08257293e-06 -1.16800219e-05 -3.54935793e-08 1.05079385e-06", 4), "m"),
       "SPA, CMB-4nuw (from w0wa)": (np.array([1.74493163, 301.835745, .022435539, .119591339]), sy("1.26942814e-05 -1.47121704e-05 -1.60624162e-07 3.95366993e-06 -1.47121704e-05 4.77348212e-03 1.92437222e-06 -1.11725999e-05 -1.60624162e-07 1.92437222e-06 9.70178683e-09 -4.27546495e-08 3.95366993e-06 -1.11725999e-05 -4.27546495e-08 1.2558299e-06", 4), "cb")}
if __name__ == "__main__":
    import time; t0 = time.time(); PC = {}
    for t, m, mod in (("Planck, from LCDM chain", "lcdm", "lcdm"), ("Planck, from w0wa chain", "w0wa", "w0wa"), ("Planck, from law chain", "ratppf", "rat")): mu, C = planck_from(m, mod); PC[t] = (mu, C, "m"); out.append(f"{t}: R {mu[0]:.4f} +- {C[0, 0] ** .5:.4f}, l_A {mu[1]:.3f} +- {C[1, 1] ** .5:.3f}, omega_b {mu[2]:.5f} +- {C[2, 2] ** .5:.5f}")
    CH = {k: chain(m) for k, m in (("lcdm", "lcdm"), ("rat", "ratppf"), ("w0wa", "w0wa"))}; CN = {"lcdm": chain("lcdm_mnu"), "rat": chain("ratppf_mnu"), "w0wa": dict(chain("w0wa"))}
    for D in (CH, CN):
        for k in ("lcdm", "rat", "w0wa"): D[k]["rdf"] = rdfun(D[k]) if not (D is CN and k == "w0wa") else CN["lcdm"]["rdf"]
    CN["w0wa"].pop("mt")
    for ttl, L, D, nu in (("FIXED 0.06 eV", {**PC, **SPA}, CH, False), ("FREE NEUTRINO MASS, prior 0-0.6 eV", SPN, CN, True)):
        for bt, b in (("DR2 BAO", OLD), ("DR2 BAO with Lya full shape", NEW)):
            out.append(f"\n{ttl}, {bt} + DES-Dovekie\n  {'CMB':28s} ln B law   ln B w0wa   law - w0wa | a*^2             w0, wa                          chi2min LCDM/law/w0wa   ESS" + ("   mnu 95% LCDM/law/w0wa" if nu else ""))
            for t, l in L.items():
                r = {m: evid(m, l, b, D[m], nu) for m in MOD}; A, W = r["rat"]["a2"], r["w0wa"]["w"]
                out.append(f"  {t:28s} {r['rat']['Z'] - r['lcdm']['Z']:+6.2f}     {r['w0wa']['Z'] - r['lcdm']['Z']:+6.2f}      {r['rat']['Z'] - r['w0wa']['Z']:+6.2f}    | {A[0]:.3f} +- {A[1]:.3f}   {W[0]:.3f} +- {W[1]:.3f}, {W[2]:.2f} +- {W[3]:.2f}   " + "/".join(f"{r[m]['c']:.1f}" for m in MOD) + "  " + "/".join(f"{r[m]['ess']:.0f}" for m in MOD) + ("  " + "/".join(f"{r[m]['q95']:.3f}" for m in MOD) if nu else ""))
    out.append(f"\nfull v3.0 chains for comparison: law +5.54, w0wa +0.36 (DR2 BAO); +4.66, -0.54 (Lya full shape).   {time.time() - t0:.0f} s"); print("\n".join(out)); open(M + "cmbspa_preview.txt", "w").write("\n".join(out) + "\n")
