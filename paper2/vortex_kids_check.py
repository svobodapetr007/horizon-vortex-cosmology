"""KiDS-Legacy (arXiv:2503.19441) and HSC Y3 (2304.00701, 2304.00702) cosmic-shear S8 against the chains, with the LCDM-equivalent shear S8 of vortex_des_y6_*.  S8 only (no Omega_m information).  29 Dec 2026"""
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()): exec(open("vortex_des_y6_checks.py").read())
out = []; SV = {"KiDS-Legacy": (.815, .016, .021), "HSC Y3 C_l": (.776, .032, .033), "HSC Y3 2PCF": (.769, .031, .034), "DES Y6 shear": (.783, .019, .015)}; Z = {}
for m in ("lcdm", "w0wa", "ratppf", "ratbraid"):
    S, q, w, om, s8, ly = Q[m]; F = np.ones(1) if m == "lcdm" else ratio(m, q, om)[0]; x = s8 * F; a, b = w @ x, np.sqrt(w @ (x - w @ x) ** 2); t = f"{m:9s} shear S8 {a:.4f} +- {b:.4f}: "
    for n, (c0, u, d_) in SV.items(): L = np.exp(-.5 * ((x - c0) / np.where(x > c0, u, d_)) ** 2); Z[m, n] = np.log(w @ L); t += f"{n} {(a - c0) / np.hypot(b, u if a > c0 else d_):+.2f} sigma (d ln B {Z[m, n] - Z['lcdm', n]:+.2f}); "
    out.append(t)
S, q, w, om, s8, ly = Q["ratbraid"]; F = ratio("ratbraid", q, om)[0]
def sm(c0, u, d_):                                                          # smoothed in a*^2, as binned()
    global c2d; keep = c2d; c2d = lambda x, o, d: ((x - c0) / np.where(x > c0, u, d_)) ** 2; r = binned("ratbraid", F, 7.336, 0)[0]; c2d = keep; return r
out.append("braided, smoothed evidence: " + ", ".join(f"{n} {sm(*v) - Z['lcdm', n]:+.2f}" for n, v in SV.items()))
print("\n".join(out)); open(M + "kids_report.txt", "w").write("\n".join(out) + "\n")
