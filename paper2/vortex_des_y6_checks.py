import contextlib, io, os
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): exec(open("vortex_des_y6_score.py").read())
out = []; d = DES["3x2pt"]
def load(m):
    f = M + m + "_final_samples.txt"; nm = open(f).readline().lstrip("# ").split(); S = np.loadtxt(f); k = {n: i for i, n in enumerate(nm)}; q = lambda n: S[:, k[n]]; w = q("weight") / q("weight").sum(); P = {"h": q("H0") / 100, "ob": q("omega_b"), "oc": q("omega_cdm"), "rd": q("rs_drag"), "Nm": 1, "m": .06, "Nur": 2.0328}
    if m == "w0wa": P.update(w0=q("w0_fld"), wa=q("wa_fld"))
    if "rat" in m: P["s"] = q("vtx_s")
    bg = "rat" if "rat" in m else m; om = E2(0., P, bg)[1]; return S, q, w, om, q("sigma8") * np.sqrt(om / .3), -.5 * (chi(vec(P, bg), NEW) - chi(vec(P, bg), OLD))
def ratio(tag, q, om):
    D = np.concatenate([np.load(x)["R"] for x in sorted(glob.glob(M + f"desy6_{tag}_[0-3].npz"))]); i = D[:, 0].astype(int); a = q("vtx_s") if "rat" in tag else None
    X = np.c_[np.ones(len(om)), om, *([q("w0_fld"), q("wa_fld")] if tag == "w0wa" else [a, a * a])]; return [np.exp(X @ np.linalg.lstsq(X[i], np.log(D[:, 3] / D[:, 2] * v), rcond=None)[0]) for v in (D[:, 6:10] @ WS, D[:, 10:15].mean(1))]
def cr(S8, om, d, r): x = (S8 - d[0]) / np.where(S8 > d[0], d[1], d[2]); y = (om - d[3]) / np.where(om > d[3], d[4], d[5]); return (x * x + y * y - 2 * r * x * y) / (1 - r * r)
Q = {m: load(m) for m in ("lcdm", "w0wa", "ratppf", "ratbraid")}; Fm = {m: np.ones(1) if m == "lcdm" else np.mean(ratio(m, Q[m][1], Q[m][3]), 0) for m in Q}
for r in (0., -.41, -.59):
    z = {m: np.log(Q[m][2] @ np.exp(-.5 * cr(Q[m][4] * Fm[m], Q[m][3], d, r))) for m in Q}; out.append(f"assumed correlation {r:+.2f}: d ln B  " + ", ".join(f"{m} {z[m] - z['lcdm']:+.2f}" for m in LN))
z = {m: np.log(Q[m][2] @ np.exp(-.5 * ((Q[m][4] * Fm[m] - .789) / .012) ** 2)) for m in Q}; out.append("S8 alone, no Omega_m information: d ln B  " + ", ".join(f"{m} {z[m] - z['lcdm']:+.2f}" for m in LN))
S, q, w, om, s8, ly = Q["w0wa"]; p = w * np.exp(-.5 * c2d(s8 * Fm["w0wa"], om, d)); p /= p.sum(); g = lambda x, v: f"{v @ x:.3f} +- {np.sqrt(v @ (x - v @ x) ** 2):.3f}"
out.append("w0wa with DES Y6 added: " + "; ".join(f"{n} {g(x, w)} -> {g(x, p)}" for n, x in (("w0", q("w0_fld")), ("wa", q("wa_fld")), ("S8", s8), ("Omega_m", om))) + "\n   DES paper (own full analysis, CMB + SN + BAO -> + 3x2pt): w0 -0.80 -> -0.82, wa -0.72 -> -0.63, S8 0.833 -> 0.823, Omega_m 0.313 -> 0.311")


def binned(m, F, lnB, ex):                                                 # Z ratio = int p(a2) <L | a2>; p(a2) from the chain, anchored at a2 = 0 by p(0) = prior density x exp(-ln B)
    S, q, w, om, s8, ly = Q[m]; a = q("vtx_s"); l = -.5 * c2d(s8 * F, om, d) + ex * ly; e = np.linspace(0, .25, 26); c_ = .5 * (e[1:] + e[:-1]); H = np.histogram(a, e, weights=w)[0] / .01; n = np.histogram(a, e)[0]; ok = n > 8
    lp = np.polyfit(np.r_[0, c_[ok]], np.r_[np.log(4) - lnB, np.log(H[ok])], 5, w=np.r_[8, np.sqrt(np.minimum(n[ok], 400))]); lL = [np.log(w[t] @ np.exp(l[t]) / w[t].sum()) if t.sum() > 8 else np.nan for t in (np.abs(a - x) < .01 for x in c_)]; lL = np.array(lL); g_ = np.isfinite(lL)
    LQ = np.polyfit(c_[g_], lL[g_], 3); x = np.linspace(0, .25, 1001); pr = np.exp(np.polyval(lp, x)); pr /= np.trapezoid(pr, x); y = pr * np.exp(np.polyval(LQ, x)); return np.log(np.trapezoid(y, x)), np.trapezoid(y * x, x) / np.trapezoid(y, x), a.min(), np.polyval(LQ, 0)
for ex, t in ((0, "DES"), (1, "DES + Lya")):
    z0 = np.log(Q["lcdm"][2] @ np.exp(-.5 * c2d(Q["lcdm"][4], Q["lcdm"][3], d) + ex * Q["lcdm"][5]))
    for m, lb in (("ratppf", 5.542), ("ratbraid", 7.336)): b = binned(m, Fm[m], lb, ex); dr = np.log(Q[m][2] @ np.exp(-.5 * c2d(Q[m][4] * Fm[m], Q[m][3], d) + ex * Q[m][5])); out.append(f"{t}, {m}: d ln B smoothed in a*^2 with anchor at 0: {b[0] - z0:+.2f} (direct {dr - z0:+.2f}); <a*^2> {b[1]:.3f}; smallest a*^2 in chain {b[2]:.4f}; ln L at a*^2 = 0: {b[3]:.2f} (LCDM {z0:.2f})")
S, q, w, om, s8, ly = Q["ratbraid"]; z0 = np.log(Q["lcdm"][2] @ np.exp(-.5 * c2d(Q["lcdm"][4], Q["lcdm"][3], d)))
for b in ("ratbraid_b1", "ratbraid", "ratbraid_b3"):
    if glob.glob(M + f"desy6_{b}_0.npz"):
        sh, wy = ratio(b, q, om)
        for t, F in (("mean", (sh + wy) / 2), ("shear", sh)): out.append(f"{b} {t}: S8_eff {w @ (s8 * F):.4f}, {(w @ (s8 * F) - .789) / np.hypot(np.sqrt(w @ (s8 * F - w @ (s8 * F)) ** 2), .012):+.2f} sigma; d ln B smoothed {binned('ratbraid', F, 7.336, 0)[0] - z0:+.2f}, direct {np.log(w @ np.exp(-.5 * c2d(s8 * F, om, d))) - z0:+.2f}")
for f_ in (1, .75, .5, .25, 0): F = Fm["ratppf"].mean() + f_ * (Fm["ratbraid"] - Fm["ratppf"].mean()); out.append(f"braided lensing boost scaled by {f_:.2f} (screening on small scales): S8_eff {w @ (s8 * F):.3f}, d ln B {binned('ratbraid', F, 7.336, 0)[0] - z0:+.2f}")
print("\n".join(out)); open(M + "desy6_checks.txt", "w").write("\n".join(out) + "\n")
