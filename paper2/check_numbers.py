"""Checks the numbers quoted in paper2.tex against the analysis reports and the chains.  Run from this folder, after unpack_samples.py: python check_numbers.py"""
import contextlib, io, os, re, sys
import numpy as np
sys.path.insert(0, os.getcwd()); tex = re.sub(r"\s+", " ", open("paper2.tex").read()); res = []; M_ = "planck_runs/mcmc/"
def has(lab, *ss): [res.append((x in tex, lab, x)) for x in ss]
def src(f, *pats):
    t = re.sub(r"\s+", " ", open(f).read()); [res.append((re.search(p, t) is not None, "SOURCE " + f, p)) for p in pats]
s_ = open("vortex_stack_sn_lya_des.py").read()
with contextlib.redirect_stdout(io.StringIO()): exec(s_[:s_.index('print("\\n".join(out)); open(M + "stack')])
f = lambda m, sn, cb, k="mean": float(LN[m] + lnz(m, LL(m, sn, cb, k)) - lnz("lcdm", LL("lcdm", sn, cb, k))); q2 = lambda x: "$%.2f$" % x
rng = lambda sn, cb: "(%s to %s)" % tuple("$%.1f$" % f("ratppf", sn, cb, k) for k in ("lens", "shear"))
def row(name, sn, cb, d=2, r=False): return "%s & %s & %s & $%.1f$ & $%.*f" % (name, (r"$\mathbf{2.69}$" if (sn, cb) == ("Pantheon+", "+both") else q2(f("ratppf", sn, cb))) + (" " + rng(sn, cb) if r else ""), q2(f("w0wa", sn, cb)), f("ratppf", sn, cb) - f("w0wa", sn, cb), d, f("ratbraid", sn, cb))
has("Table 1", row("v3.0 baseline", "DES-Dovekie", "base"), row(r"+ $\Lya$ full shape", "DES-Dovekie", "+Lya"), row("+ DES Y6$^{a}$", "DES-Dovekie", "+DES", 1, True), row("+ both$^{a}$", "DES-Dovekie", "+both", 1, True),
    row("baseline", "Pantheon+", "base"), row(r"+ $\Lya$ full shape", "Pantheon+", "+Lya"), row("+ DES Y6$^{a}$", "Pantheon+", "+DES", 1, True), row("+ both$^{a}$", "Pantheon+", "+both", 1, True), row("baseline", "DES-Y5", "base"), row(r"+ $\Lya$ full shape", "DES-Y5", "+Lya"), row("+ DES Y6$^{a}$", "DES-Y5", "+DES", 1, True), row("+ both$^{a}$", "DES-Y5", "+both", 1, True))
res.append(("%.2f" % f("ratppf", "Pantheon+", "+both") == "2.69", "Pantheon+ both", "%.3f" % f("ratppf", "Pantheon+", "+both")))
L = [f("ratppf", a, b) - f("w0wa", a, b) for a in SNC for b in COMB]; res.append(("%.1f %.1f" % (min(L), max(L)) == "5.2 5.9", "lead over w0wa, all rows", "%.2f to %.2f" % (min(L), max(L)))); has("lead", "between $5.2$ and $5.9$", "$5.2$ to $5.9$")
# lensing
for m, a, b in (("lcdm", "0.814", "0.814"), ("ratppf", "0.820", "0.811"), ("w0wa", "0.824", "0.816"), ("ratbraid", "0.852", "0.848")):
    S, q, w, om, s8, ly = Q[m]; fa = [1., 1.] if m == "lcdm" else ratio(m, q, om); x, y = w @ (s8 * np.mean(fa, 0)), w @ (s8 * fa[0]); res.append((("%.3f" % x, "%.3f" % y) == (a, b), "S8 " + m, f"{x:.4f} {y:.4f}")); has("S8 " + m, a, b)
src(M_ + "kids_report.txt", r"ratppf shear S8 0\.8109 \+- 0\.0075: KiDS-Legacy -0\.18", r"ratbraid shear S8 0\.8482 .{0,30}KiDS-Legacy \+1\.74", r"HSC Y3 C_l \+2\.15", r"HSC Y3 2PCF \+2\.42"); has("KiDS", r"slightly \emph{below} KiDS-Legacy ($0.815$), by $0.2\sigma$", r"$1.7\sigma$ above KiDS-Legacy and $2.2$ to $2.4\sigma$ above HSC")
src(M_ + "desy6_report.txt", r"\+1\.81 sigma", r"\+2\.20 sigma", r"\+2\.40 sigma", r"\+3\.86 sigma", r"\('3x2pt', 'eff'\) -1\.17 -0\.68 -5\.55", r"'shear eff'\) \+0\.08 \+0\.53", r"'Weyl eff'\) -2\.57 -2\.12"); has("DES", r"$1.8\sigma$, $2.2\sigma$ and $2.4\sigma$", r"$3.9\sigma$ above DES Y6", r"is $-0.7$ for the law and $-1.2$ for $\wowa$", "alone the law gains $0.5$", "alone it loses $2.1$", "S_8 = 0.783^{+0.019}_{-0.015}$", "the law gains $0.2$", "it loses $2.4$", r"$3.0\sigma$ too high", "but $0.830$ for lens"); src(M_ + "desy6_report.txt", r"\('shear', 'eff'\) -0\.14 \+0\.21", r"\('2x2pt', 'eff'\) -2\.78 -2\.42", r"\+2\.96 sigma", r"3x2pt Weyl eff : S8 0\.8297"); src(M_ + "isw_unwise_meas_summary.txt", r"PRIMARY Blue \+ Green.{0,160}dlnB -0\.67", r"Gaussian Red.{0,160}dlnB -1\.09"); has("Red", "a further $0.4$")
src(M_ + "desy6_checks.txt", r"smoothed -5\.43", r"smoothed -7\.82", r"smoothed in a\*\^2 with anchor at 0: -5\.56", r"w0 -0\.807 .{0,12} -> -0\.824", r"-> -0\.601"); has("braided DES", r"$5.4$ at $\beta = 1$ and $7.8$ at $\beta = 3$", "$(-0.82, -0.60)$", "the cost would be $3.3$ instead of $5.6$", "all of it, $0.8$")
# Lya
src(M_ + "lya_fs_report.txt", r"0\.3019 \+- 0\.0077", r"-> -0\.8219", r"-> -0\.6657", r"w0wa 0\.36 -> -0\.54", r"shift -0\.88", r"0\.075 -> 0\.079", r"0\.098 -> 0\.103", r"shift -0\.85", r"-> 0\.1416 \+- 0\.0426"); has("Lya", r"D_M/r_d = 39.32 \pm 0.33$", r"D_H/r_d = 8.600 \pm 0.066$", "correlation $0.225$", r"D_M/D_H = 4.578 \pm 0.052$", r"\Omega_m = 0.3019 \pm 0.0077$", r"$0.3012 \pm 0.0079$", "$w_0 = -0.822$ and $w_a = -0.67$", "costs the law $0.88$", r"$0.142 \pm 0.043$", "to $0.103$ and $0.079$", "by $0.85$")
src(M_ + "paper2_figures.txt", r"lcdm DM/DH 4\.518", r"w0wa DM/DH 4\.484", r"ratppf DM/DH 4\.4857 \+- 0\.0123", r"mnu lcdm 0\.0753", r"mnu ratppf 0\.0978"); has("Lya pred", r"$4.486 \pm 0.012$", "$4.518 ")
# tension
R = {(a, m): v for a, m, v in re.findall(r"^(\S.*?)\s{2,}(LCDM|rational|w0wa)\s+.*?([\d.]+) \+- [\d.]+\s+[\d.]+$", open("planck_runs/susp/report.txt").read(), re.M)}
for a, t in (("BAO vs SN", "BAO vs supernovae"), ("CMB vs SN", "CMB vs supernovae"), ("CMB vs BAO", "CMB vs BAO"), ("CMB vs (BAO+SN)", "CMB vs BAO + supernovae"), ("three-way", "All three")): has("Table 2", t + "".join(r" & $%.1f\sigma$" % float(R[a, m]) for m in ("LCDM", "w0wa", "rational")))
# neutrino mass
for m, a, b in (("lcdm", "0.075", r"$11\%$ in"), ("ratppf", "0.098", r"$22\%$ of")):
    p = M_ + m + "_mnu_final_samples.txt"; h = open(p).readline().lstrip("# ").split(); S = np.loadtxt(p); w = S[:, h.index("weight")]; x = S[:, h.index("mnu")]; o = np.argsort(x); l = np.interp(.95, np.cumsum(w[o]) / w.sum(), x[o]); g = w[x > .059].sum() / w.sum(); res.append(("%.3f" % l == a and "%d" % round(100 * g) in b, "mnu " + m, f"{l:.4f} {g:.3f}")); has("mnu", "$< " + a if m == "lcdm" else "< " + a, b)
src(M_ + "mnu_split_summary.txt", r"NO shift of ln B \(law vs LCDM\) = \+0\.175", r"IO shift of ln B \(law vs LCDM\) = \+0\.150"); src("log_excerpt_mnu.md", r"\+0\.69 ± 0\.09 \(NO\) and \+1\.27 ± 0\.28 \(IO\)", r"-0\.42 \+- 0\.10", r"Ratio of the 95% limits 1\.30 ± 0\.05"); has("mnu evidence", r"$5.9 \pm 0.3$ for normal and $6.4 \pm 0.4$", r"$\lnB = 5.0 \pm 0.3$")
# CMB-SPA
src(M_ + "cmbspa_preview.txt", r"CMB-3 \(from LCDM\) \+6\.16 \+1\.61", r"CMB-3w \(from w0wa\) \+4\.63 -0\.87", r"Planck, from LCDM chain \+4\.82 -0\.50", r"Planck, from w0wa chain \+4\.95 -0\.26", r"0\.064/0\.078", r"0\.055/0\.071", r"R 1\.7498", r"R 1\.7507"); src(M_ + "cmbspa_calib.txt", r"DR2 \+5\.28/\+0\.10, \+ Lya \+4\.42/-0\.83", r"H0 : \+0\.54", r"wa : \+0\.40")
has("CMB-SPA", r"by $-0.3$ and the version derived from $\LCDM$ by $+1.3$", "$40$ to $54", "$0.055$ and $0.064$", "$0.071$ and $0.078$", "$+0.4$ ($-0.3$ to $+1.3$)", "$+0.5$ ($-0.6$ to $+2.1$)", "$5.2$ ($4.5$ to $5.5$)")
# braided
src(M_ + "beta_stratified_report.txt", r"\[0\.15, 1\] ln B 7\.18", r"ln B 7\.02", r"ln B 6\.76", r"ln B 6\.34", r"ln B 6\.01", r"ln B 5\.55", r"1\.50 -0\.67"); has("braided", r"$7.2$ for a prior flat in $1/\beta$, $7.0$ for a prior flat in $\ln\beta$ and $6.8$", "is $6.34$, $6.01$ and $5.55$", "without braiding has $5.43$", "$0.1$ to $0.9$", r"costs $0.7$ in $\lnB$")
# rivals
B = open("planck_runs/one_param_benchmark.txt").read().split("Summary dchi2")[1]
for a, t in (("RATIONAL (v3)", r"\textbf{This law}"), ("Kessler M3 a sin(1/a)", "Kessler model 3"), ("Kessler M1 sin(1-a)", "Kessler model 1"), ("CPL, crossing at u=1", "$w_0w_a$, crossing at $u=1$"), ("BA, crossing at u=1", "Barboza--Alcaniz, $u=1$"), ("w0waCDM (2 params, ref.)", r"$\wowa$")):
    has("Table 3", t + "".join(" & $%s$" % v for v in re.findall(r"\+(\d+\.\d\d)", [l for l in B.splitlines() if a in l][0])))
has("Table 3", "This law, free crossing" + "".join(" & $%s$" % v for v in re.findall(r"free crossing \(ratk\)\s+dchi2\s+\+(\d+\.\d\d)", open("planck_runs/crossing_rivals.txt").read())))
# other quoted values
SNC["Union3"] = 3
def ess(m, sn, cb): l = LL(m, sn, cb); p = X[m]["w"] * np.exp(l - l.max()); return 1 / ((p / p.sum()) ** 2).sum()
res.append(("%.2f %.1f" % (f("ratppf", "Union3", "base"), f("ratppf", "Union3", "+both")) == "7.15 4.6" and round(ess("w0wa", "Union3", "base")) == 37, "Union3", "7.15 4.6 ESS 37")); has("Union3", r"$\lnB$ is $7.15$, or $4.6$", "only $37$")
res.append((round(ess("lcdm", "Pantheon+", "+both"), -1) == 3690, "ESS LCDM", "3690")); has("ESS LCDM", r"$3\,690$ for $\LCDM$ ($62\%$)"); z = np.load("planck_runs/susp_a1/rational_BC_1.npz"); o = np.argsort(z["x"][:, 3]); v = np.interp([.16, .5, .84], np.cumsum(z["w"][o]) / z["w"].sum(), z["x"][o, 3]); res.append((" ".join("%.2f" % t for t in v) == "0.16 0.27 0.40", "a2 BAO+CMB", str(v))); has("a2 BAO+CMB", "$0.27$ ($0.16$ to $0.40$)")
e = [ess(m, "Pantheon+", "+both") for m in ("ratppf", "w0wa")]; res.append((all(1365 < v < 1375 for v in e), "ESS Pantheon+", str(e)))
for m, a, h in (("lcdm", "0.814", "68.1"), ("ratppf", "0.825", "67.0")): S, q, w, om, s8, ly = Q[m]; res.append((("%.3f" % (w @ s8), "%.1f" % (w @ q("H0"))) == (a, h), "S8, H0 " + m, f"{w @ s8:.4f} {w @ q('H0'):.2f}")); has("S8, H0", a, h)
src(M_ + "paper2_figures.txt", r"a2 BAO \[0\.249 0\.477 0\.698\]", r"a2 supernovae \[0\.068 0\.144 0\.22", r"a2 all three \[0\.091 0\.137 0\.183\]"); has("ceiling", r"$a_*^2 = 0.48$ ($0.25$ to $0.70$", "$0.14$ ($0.07$ to $0.22$)", "$0.137$ ($0.091$ to $0.183$)")
PR = "../preregistration/DR3_PREREGISTRATION.md"; src(PR, r"p < 0\.005", r"< −6 \|", r"\| < 4 \|", r"> 6\.25", r"> 9 \|", r"1–7% \| 27–44%", r"1–3% \| 9–14%"); has("rules", "$p < 0.005$", "more than $6$ in the predictive", "falls below $4$", "more than $6.25$", r"more than $9$ in $\chi^2$", r"$1$ to $7\%$", r"$1$ to $3\%$")
bad = [r for r in res if not r[0]]; [print("FAIL", *r[1:]) for r in bad]; print(f"{len(res) - len(bad)} of {len(res)} checks passed")
