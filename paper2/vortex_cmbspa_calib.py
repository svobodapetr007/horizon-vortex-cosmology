"""
Which CMBComp mean is right for comparing models?  Calibration on the published FULL CMB-SPA + DESI DR2 BAO results (arXiv:2606.18455, Table 3; no SN):
LCDM Omega_m 0.3033 +- 0.0034, H0 68.19; w0wa w0 -0.416, wa -1.743, Omega_m 0.3526.  Mean = CMB-3w + f (CMB-3 - CMB-3w), covariance likewise.   (29 Dec 2026)
"""
from vortex_cmbspa_preview import *
CH = {k: chain(m) for k, m in (("lcdm", "lcdm"), ("rat", "ratppf"), ("w0wa", "w0wa"))}
for k in CH: CH[k]["rdf"] = rdfun(CH[k])
out.clear(); A, B = SPA["SPA, CMB-3 (from LCDM)"], SPA["SPA, CMB-3w (from w0wa)"]; mix = lambda f: (B[0] + f * (A[0] - B[0]), B[1] + f * (A[1] - B[1]), "m"); T = []; F = np.array([0, .25, .5, .75, 1.])
W0 = dict(CH["w0wa"]); W0["w0"] = W0["w0"] + .37; W0["wa"] = W0["wa"] * 2.3; W0["h"] = W0["h"] - .035; W0["oc"] = W0["oc"]
out.append("DESI DR2 BAO + CMB only:  f    LCDM Omega_m, H0       w0, wa, Omega_m (w0wa)")
for f in F:
    a = evid("lcdm", mix(f), OLD, CH["lcdm"], useSN=False, n=15000); b = evid("w0wa", mix(f), OLD, W0, useSN=False, n=40000); z = {(m, k): evid(m, mix(f), bb, CH[m], n=20000)["Z"] for m in MOD for k, bb in (("old", OLD), ("lya", NEW))}
    T.append([a["om"], 100 * a["h"], b["w"][0], b["w"][2], b["om"], *[z[m, k] - z["lcdm", k] for k in ("old", "lya") for m in ("rat", "w0wa")]]); out.append(f"   f = {f:.2f}   {a['om']:.4f} {100 * a['h']:.2f}    {b['w'][0]:.3f} +- {b['w'][1]:.3f}, {b['w'][2]:.3f} +- {b['w'][3]:.3f}, {b['om']:.4f} (ESS {b['ess']:.0f})   ln B law/w0wa: DR2 {T[-1][5]:+.2f}/{T[-1][6]:+.2f}, + Lya {T[-1][7]:+.2f}/{T[-1][8]:+.2f}")
T = np.array(T); out.append("published compressed: f = 1 LCDM 0.3054, 68.05; f = 0 w0wa -0.456, -1.605, 0.3491.   published full: 0.3033, 68.19; -0.416, -1.743, 0.3526")
for n, j, v, e in (("LCDM Omega_m", 0, .3033, .0002), ("LCDM H0", 1, 68.19, .015), ("w0", 2, -.4161, .01), ("wa", 3, -1.7426, .03)):
    k = np.polyfit(T[:, j], F, 1); f = np.polyval(k, v); L = [np.polyval(np.polyfit(F, T[:, i], 2), f) for i in range(5, 9)]; out.append(f"f matching full {n:13s}: {f:+.2f}  -> ln B law/w0wa: DR2 {L[0]:+.2f}/{L[1]:+.2f}, + Lya {L[2]:+.2f}/{L[3]:+.2f}")
print("\n".join(out)); open(M + "cmbspa_calib.txt", "w").write("\n".join(out) + "\n")
