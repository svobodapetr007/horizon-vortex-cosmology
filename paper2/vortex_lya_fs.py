"""
DESI DR2 Lya full shape (BAO + broadband Alcock-Paczynski, arXiv:2607.27410v3, eq. 26) in place of the DR2 Lya BAO point (28 Dec 2026).
D_M/r_d = 39.32 +- 0.33, D_H/r_d = 8.600 +- 0.066, rho = 0.225 at z = 2.33.  Same forests as the BAO point, so it REPLACES it.
Importance reweighting of the v3.0 and free-neutrino-mass chains: delta ln Z = ln <exp(-(chi2_new - chi2_old)/2)>.
Checks: stored BAO chi2 reproduced from my distances; the LCDM BAO fit reproduces the paper's Omega_m and h r_d.   Output: planck_runs/mcmc/lya_fs_report.txt
"""
import re
import numpy as np
src = open("vortex_beta_final.py").read(); exec(src[src.index("def khat"):src.index("B = np.array([1, 1.25")])
M = "planck_runs/mcmc/"; CL = 299792.458; D = "../preregistration/data/desi_gaussian_bao_ALL_GCcomb_"; rows = [l.split() for l in open(D + "mean.txt") if l[0] != "#"]; zb = np.array([float(r[0]) for r in rows]); mb = np.array([float(r[1]) for r in rows]); kind = [r[2] for r in rows]; Cb = np.loadtxt(D + "cov.txt")
iH, iM = [i for i in range(len(zb)) if zb[i] == 2.33 and "DH" in kind[i]][0], [i for i in range(len(zb)) if zb[i] == 2.33 and "DM" in kind[i]][0]
def lya(m_M, s_M, m_H, s_H, rho):
    m, C = mb.copy(), Cb.copy(); m[iM], m[iH] = m_M, m_H
    for i in (iM, iH): C[i, :] = C[:, i] = 0
    C[iM, iM], C[iH, iH] = s_M ** 2, s_H ** 2; C[iM, iH] = C[iH, iM] = rho * s_M * s_H; return m, np.linalg.inv(C)
OLD = (mb, np.linalg.inv(Cb)); NEW = lya(39.32, .33, 8.600, .066, .225); NEW_ = {"FS": NEW}
gx, gw = np.polynomial.legendre.leggauss(40); xq = np.linspace(1e-4, 30, 600); qn = np.trapezoid(xq ** 2 * np.sqrt(xq ** 2) / (np.exp(xq) + 1), xq); OG = 2.4728e-5
YT = np.linspace(0, 2500, 6000); RT = np.array([np.trapezoid(xq ** 2 * np.sqrt(xq ** 2 + y * y) / (np.exp(xq) + 1), xq) for y in YT]) / qn                    # rho_nu / massless rho_nu


def E2(z, P, mod):
    a = 1 / (1 + z); h2 = P["h"] ** 2; Tn = .71611 * 2.7255 * 8.617333e-5; o1 = 7 / 8 * .71611 ** 4 * OG                              # one massive species, CLASS temperature
    nu = lambda a: P["Nm"] * o1 * a ** -4 * np.interp(P["m"] / Tn * a, YT, RT); r = lambda a: (OG * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * P["Nur"])) * a ** -4 + (P["ob"] + P["oc"]) * a ** -3 + nu(a)
    om = P["ob"] + P["oc"] + nu(1.); de = h2 - r(1.); u0 = om / h2; u = u0 * a ** -3
    f = 1. if mod == "lcdm" else a ** (-3 * (1 + P["w0"] + P["wa"])) * np.exp(-3 * P["wa"] * (1 - a)) if mod == "w0wa" else (u / u0 * ((1 + u0) / (1 + u)) ** 2) ** (2 * P["s"])
    return (r(a) + de * f) / h2, u0


def vec(P, mod):
    out = np.empty((len(P["h"]), len(zb))); d = CL / (100 * P["h"]) / P["rd"]; cache = {}
    for z in np.unique(zb):
        x = .5 * z * (gx + 1); I = sum(.5 * z * w / np.sqrt(E2(x_, P, mod)[0]) for x_, w in zip(x, gw)); cache[z] = (d * I, d / np.sqrt(E2(z, P, mod)[0]))
    for i, z in enumerate(zb): dm, dh = cache[z]; out[:, i] = dm if "DM" in kind[i] else dh if "DH" in kind[i] else (z * dm ** 2 * dh) ** (1 / 3)
    return out


chi = lambda v, d: np.einsum("ni,ij,nj->n", v - d[0], d[1], v - d[0])
if __name__ == "__main__":
    out = []; W = {}; LN = {"w0wa": .36, "ratppf": 5.542, "ratbraid": 7.336}
    gO, gR = np.meshgrid(np.linspace(.24, .38, 281), np.linspace(96, 106, 201)); g = {"h": np.ones(gO.size), "ob": .0 * gO.ravel(), "rd": gR.ravel(), "Nm": 0, "m": 0., "Nur": 0.}; g["oc"] = gO.ravel()
    v = vec(g, "lcdm")
    for t, d in (("DR2 BAO as published", OLD), ("Lya BAO replaced by full shape", NEW)):
        c2_ = chi(v, d); p = np.exp(-.5 * (c2_ - c2_.min())); p /= p.sum(); a, b = p @ gO.ravel(), p @ gR.ravel(); out.append(f"LCDM, {t}: Omega_m {a:.4f} +- {np.sqrt(p @ (gO.ravel() - a) ** 2):.4f}, h r_d {b:.2f} +- {np.sqrt(p @ (gR.ravel() - b) ** 2):.2f}, chi2min {c2_.min():.2f}")
    out.append("   published: 0.2975 +- 0.0086, 101.54 +- 0.73 (DR2 BAO); 0.3012 +- 0.0079, 101.19 +- 0.68 (with full shape)\n")
    for m in ("lcdm", "w0wa", "ratppf", "ratbraid", "lcdm_mnu", "ratppf_mnu"):
        f = M + m + "_final_samples.txt"; nm = open(f).readline().lstrip("# ").split(); S = np.loadtxt(f); c = {n: i for i, n in enumerate(nm)}; q = lambda n: S[:, c[n]]; w = q("weight") / q("weight").sum()
        P = {"h": q("H0") / 100, "ob": q("omega_b"), "oc": q("omega_cdm"), "rd": q("rs_drag"), "Nm": 1, "m": .06, "Nur": 2.0308}
        if "mnu" in m: P.update(Nm=3, m=q("mnu") / 3, Nur=.00641)
        if "w0wa" in m: P.update(w0=q("w0_fld"), wa=q("wa_fld"))
        if "rat" in m: P.update(s=q("vtx_s"))
        mod = "lcdm" if "lcdm" in m else "w0wa" if "w0wa" in m else "rat"; v = vec(P, mod); c0, c1 = chi(v, OLD), chi(v, NEW); st = q("chi2__bao.desi_dr2.desi_bao_all"); dl = -(c1 - c0) / 2; r = w * np.exp(dl - dl.max()); L = np.log(r.sum()) + dl.max(); r /= r.sum()
        k = np.random.default_rng(1); bs = [np.log(np.mean(np.exp(dl[k.choice(len(w), 2000, p=w)]))) for _ in range(200)]; pk = k.choice(len(w), 4000, p=w); W[m] = L, np.std(bs), r, S, c, E2(0., P, mod)[1]; Om = W[m][5]; ms = lambda x, w_: f"{w_ @ x:.4f} +- {np.sqrt(w_ @ (x - w_ @ x) ** 2):.4f}"
        ex = {n: ms(q(n_), w) + " -> " + ms(q(n_), r) for n, n_ in (("H0", "H0"), ("a*^2", "vtx_s"), ("w0", "w0_fld"), ("wa", "wa_fld")) if n_ in c}
        out.append(f"{m:10s} BAO chi2 mine - stored: mean {w @ (c0 - st):+.4f}, max |.| {abs(c0 - st).max():.3f}; mean chi2 {w @ c0:.2f} -> {r @ c1:.2f}; ln Z shift {L:+.3f} +- {np.std(bs):.3f}; ESS {1 / (r ** 2).sum() * (w ** 2).sum():.2f} of original; k-hat {khat(dl[pk]):+.2f}\n     Omega_m {ms(Om, w)} -> {ms(Om, r)}; " + "; ".join(f"{a} {b}" for a, b in ex.items()) + (f"; mnu 95% {np.interp(.95, np.cumsum(w[np.argsort(q('mnu'))]), np.sort(q('mnu'))):.3f} -> {np.interp(.95, np.cumsum(r[np.argsort(q('mnu'))]), np.sort(q('mnu'))):.3f}" if "mnu" in m else ""))
    out.append("\nln B vs LCDM (fixed 0.06 eV): " + "; ".join(f"{m} {LN[m]:.2f} -> {LN[m] + W[m][0] - W['lcdm'][0]:.2f} (shift {W[m][0] - W['lcdm'][0]:+.2f} +- {np.hypot(W[m][1], W['lcdm'][1]):.2f})" for m in LN) + f"\nfree neutrino mass, law vs LCDM: shift {W['ratppf_mnu'][0] - W['lcdm_mnu'][0]:+.2f} +- {np.hypot(W['ratppf_mnu'][1], W['lcdm_mnu'][1]):.2f}")
    print("\n".join(out)); open(M + "lya_fs_report.txt", "w").write("\n".join(out) + "\n")
