"""
Score of DES Y6 3x2pt (arXiv:2601.14559, LCDM posterior compressed to S8, Omega_m) for the v3 chains, using the LCDM-equivalent S8 from
vortex_des_y6_run.py.  Correlation of S8 and Omega_m derived from the published sigma8 error (not given in the paper; the optimal exponent
0.617 implies the same value for 3x2pt).  Not a DES likelihood: no nuisance parameters, no scale cuts, linear theory for the model / LCDM ratio.
Output: planck_runs/mcmc/desy6_report.txt
"""
import glob
import numpy as np
from vortex_lya_fs import E2, vec, chi, OLD, NEW, khat, M
DES = {"3x2pt": (.789, .012, .012, .333, .023, .028, .751, .035), "shear": (.783, .019, .015, .321, .036, .047, .763, .0575), "2x2pt": (.743, .023, .023, .314, .020, .029, .729, .043)}      # S8 + -, Omega_m + -, sigma8 sd
WS = np.array([.1, .2, .35, .35]); LN = {"w0wa": .36, "ratppf": 5.542, "ratbraid": 7.336}; out = []; R = {}


def rho(d): s, o, e = (d[1] + d[2]) / 2 / d[0], (d[4] + d[5]) / 2 / d[3], d[7] / d[6]; return (s * s + .25 * o * o - e * e) / (s * o)
def c2d(S8, om, d):
    r = rho(d); x = (S8 - d[0]) / np.where(S8 > d[0], d[1], d[2]); y = (om - d[3]) / np.where(om > d[3], d[4], d[5]); return (x * x + y * y - 2 * r * x * y) / (1 - r * r)


out.append("implied corr(S8, Omega_m): " + ", ".join(f"{k} {rho(d):+.2f}" for k, d in DES.items()) + f"; from the exponent 0.617: {-.117 * (.0255 / .333) / (.012 / .789):+.2f}")
for m in ("lcdm", "w0wa", "ratppf", "ratbraid"):
    f = M + m + "_final_samples.txt"; nm = open(f).readline().lstrip("# ").split(); S = np.loadtxt(f); k = {n: i for i, n in enumerate(nm)}; q = lambda n: S[:, k[n]]; w = q("weight") / q("weight").sum()
    P = {"h": q("H0") / 100, "ob": q("omega_b"), "oc": q("omega_cdm"), "rd": q("rs_drag"), "Nm": 1, "m": .06, "Nur": 2.0328}
    if m == "w0wa": P.update(w0=q("w0_fld"), wa=q("wa_fld"))
    if "rat" in m: P["s"] = q("vtx_s")
    bg = "rat" if "rat" in m else m; om = E2(0., P, bg)[1]; s8 = q("sigma8") * np.sqrt(om / .3); fac = {"shear": np.ones(len(w)), "2x2pt": np.ones(len(w))}; note = ""
    if m != "lcdm":
        D = np.concatenate([np.load(x)["R"] for x in sorted(glob.glob(M + f"desy6_{m}_[0-3].npz"))]); i = D[:, 0].astype(int); X = np.c_[np.ones(len(w)), om, *([q("w0_fld"), q("wa_fld")] if m == "w0wa" else [q("vtx_s"), q("vtx_s") ** 2])]
        for t, v in (("shear", D[:, 6:10] @ WS), ("2x2pt", D[:, 10:15].mean(1))): y = np.log(D[:, 3] / D[:, 2] * v); co = np.linalg.lstsq(X[i], y, rcond=None)[0]; fac[t] = np.exp(X @ co); note += f"{t} S8_eff/S8 = {w @ fac[t]:.4f} (fit scatter {np.std(y - X[i] @ co):.4f}); "
        note += f"by source bin {np.round((D[:, 3] / D[:, 2]) @ D[:, 6:10] / len(D), 3)}, by lens bin {np.round((D[:, 3] / D[:, 2]) @ D[:, 10:15] / len(D), 3)}"
    fac["3x2pt"] = (fac["shear"] + fac["2x2pt"]) / 2; ly = -.5 * (chi(vec(P, bg), NEW) - chi(vec(P, bg), OLD)); ms = lambda x: f"{w @ x:.4f} +- {np.sqrt(w @ (x - w @ x) ** 2):.4f}"; out.append(f"\n{m}: S8 {ms(s8)}, Omega_m {ms(om)}  {note}"); r = {"lya": np.log(w @ np.exp(ly))}
    for t, d in DES.items():
        for lab, F in (("eff", fac[t]), ("plain S8", 1.)) + ((("shear eff", fac["shear"]), ("Weyl eff", fac["2x2pt"])) if t == "3x2pt" else ()):
            x = s8 * F; l = -.5 * c2d(x, om, d); a, b = w @ x, np.sqrt(w @ (x - w @ x) ** 2); p = w * np.exp(l); p /= p.sum(); r[t, lab] = np.log(w @ np.exp(l)); r[t, lab, "+lya"] = np.log(w @ np.exp(l + ly))
            out.append(f"   {t} {lab:9s}: S8 {a:.4f} +- {b:.4f}, {(a - d[0]) / np.hypot(b, d[1]):+.2f} sigma from DES in S8; mean chi2 {w @ (-2 * l):.2f}; ln<L> {r[t, lab]:+.3f}; ESS {1 / (p ** 2).sum() * (w ** 2).sum():.2f}; k-hat {khat(l[np.random.default_rng(1).choice(len(w), 3000, p=w)]):+.2f}" + (f"; a*^2 {w @ q('vtx_s'):.3f} -> {p @ q('vtx_s'):.3f}" if "rat" in m else ""))
    R[m] = r
out.append("\nChange of ln B vs LCDM      " + "".join(f"{m:>12s}" for m in LN))
for key in R["lcdm"]: out.append(f"{str(key):36s}" + "".join(f"{R[m][key] - R['lcdm'][key]:+10.2f}  " for m in LN))
for t, key in (("+ Lya full shape", "lya"), ("+ DES Y6 3x2pt", ("3x2pt", "eff")), ("+ both", ("3x2pt", "eff", "+lya"))): out.append(f"ln B {t:18s}" + "; ".join(f"{m} {LN[m]:.2f} -> {LN[m] + R[m][key] - R['lcdm'][key]:.2f}" for m in LN))
print("\n".join(out)); open(M + "desy6_report.txt", "w").write("\n".join(out) + "\n")
