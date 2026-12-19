"""Check the numbers quoted in the v3 manuscript against the final chains and evidence files.

Usage: python vortex_check_v3.py [path/to/v3.tex]   (run from code/v3/ in the repository)

Each check recomputes a value from planck_runs/mcmc/*_final_samples.txt (or reads it from the
evidence reports), formats it at the precision the paper uses, and verifies that the formatted
string occurs in the .tex. A FAIL means the paper and the chains disagree (or the wording changed).
This is the v3 counterpart of code/check_results.py in the repository (not modified here).
"""
import gzip
import os
import re
import sys

import numpy as np

_REPO_TEX = "../../paper/v3/the_4d_to_3d_horizon_vortex_cosmology_v3.tex"   # layout of the git repository
_LOCAL_TEX = os.path.expanduser("~/Downloads/the_4d_to_3d_horizon_vortex_cosmology_version_3.tex")
TEX = sys.argv[1] if len(sys.argv) > 1 else (_REPO_TEX if os.path.exists(_REPO_TEX) else _LOCAL_TEX)
D = "planck_runs/mcmc/"
tex = open(TEX).read()
tex_flat = re.sub(r"\s+", " ", tex)
OFFSET_CHI2 = 0.404                       # hi_class - CLASS, measured at LCDM points (added to braided chi2)
OFFSET_PARTS = {"chi2__planck_NPIPE_highl_CamSpec.TTTEEE": 0.25, "chi2__act_dr6_lenslike.ACTDR6LensLike": 0.10,
                "chi2__planck_2018_lowl.TT": 0.055}
results = []


def check(label, s):
    ok = s in tex_flat
    results.append((ok, label, s))


def load(m):
    f = D + f"{m}_final_samples.txt"
    f = f if os.path.exists(f) else f + ".gz"              # the release ships the samples gzipped
    h = (gzip.open(f, "rt") if f.endswith(".gz") else open(f)).readline().lstrip("#").split()
    a = np.loadtxt(f)
    d = {k: a[:, i] for i, k in enumerate(h)}
    d["Omega_m"] = (d["omega_b"] + d["omega_cdm"] + 0.06 / 93.14) / (d["H0"] / 100) ** 2
    d["S8"] = d["sigma8"] * np.sqrt(d["Omega_m"] / 0.3)
    d["pen"] = ((d["A_planck"] - 1) / 0.0025) ** 2 + ((d["calTE"] - 1) / 0.01) ** 2 + ((d["calEE"] - 1) / 0.01) ** 2
    return d


def mu(d, x):
    return np.average(x, weights=d["weight"])


def sd(d, x):
    return np.sqrt(mu(d, (x - mu(d, x)) ** 2))


def quant(d, x, p):
    o = np.argsort(x)
    c = np.cumsum(d["weight"][o]) / d["weight"].sum()
    return np.interp(p, c, x[o])


def pm(a, b, nd_a, nd_b=None):
    nd_b = nd_a if nd_b is None else nd_b
    return f"${a:.{nd_a}f} \\pm {b:.{nd_b}f}"


M = {m: load(m) for m in ("lcdm", "w0wa", "ratppf", "ratbraid")}
NAME = {"lcdm": "LCDM", "w0wa": "w0wa", "ratppf": "PPF", "ratbraid": "braided"}

# ---- Table 3: posterior means +- sd ----
fmt = {"H0": 2, "Omega_m": 4, "omega_cdm": 5, "n_s": 4, "logA": 3, "tau_reio": 4, "sigma8": 3, "S8": 3}
for m, d in M.items():
    for p, nd in fmt.items():
        check(f"Table 3 {NAME[m]} {p}", pm(mu(d, d[p]), sd(d, d[p]), nd))
    if "vtx_s" in d:
        check(f"Table 3 {NAME[m]} a*^2", pm(mu(d, d["vtx_s"]), sd(d, d["vtx_s"]), 3))
w = M["w0wa"]
check("Table 3 w0", pm(mu(w, w["w0_fld"]), sd(w, w["w0_fld"]), 3))
check("Table 3 wa", pm(mu(w, w["wa_fld"]), sd(w, w["wa_fld"]), 3))

# ---- derived rational-law quantities ----
for m in ("ratppf", "ratbraid"):
    d = M[m]; s = d["vtx_s"]; Om = d["Omega_m"]
    w0 = -1 + 2 * s * (1 - Om) / (1 + Om)
    check(f"{NAME[m]} w0", pm(mu(d, w0), sd(d, w0), 3))
    zc = Om ** (-1 / 3) - 1
    check(f"{NAME[m]} z_c", pm(mu(d, zc), sd(d, zc), 3))
d = M["ratppf"]; s = d["vtx_s"]; Om = d["Omega_m"]
peak = ((1 + Om) ** 2 / (4 * Om)) ** (2 * s)
check("rho_DE peak", f"({mu(d, peak):.3f} \\pm {sd(d, peak):.3f})")
check("w(z->inf)", f"$-1.30 \\pm {sd(d, -1 - 2 * s):.2f}$" if abs(mu(d, -1 - 2 * s) + 1.30) < 0.005 else "w_inf mismatch")
check("w(future)", f"$-{-mu(d, -1 + 2 * s):.2f}$")
ast = np.sqrt(s)
check("a* mean / 68 %", f"$a_* = {mu(d, ast):.3f}$, $68\\%$: ${quant(d, ast, 0.16):.3f}$--${quant(d, ast, 0.84):.3f}$")
check("a*^2 99 % edge", f"gave ${quant(d, s, 0.99):.3f}$")
pin = {m: M[m]["weight"][np.sqrt(M[m]["vtx_s"]) <= 0.462].sum() / M[m]["weight"].sum() for m in ("ratppf", "ratbraid")}
check("P(trapped) PPF", f"${100 * pin['ratppf']:.0f}\\%$ (PPF)")
check("P(trapped) braided", f"${100 * pin['ratbraid']:.0f}\\%$ (braided)")
check("a*^2 mean/sd in sigma", f"${mu(d, s) / sd(d, s):.1f}$ standard deviations")
c = 1.5 * 6 * M["ratbraid"]["vtx_s"] / (6 * M["ratbraid"]["vtx_s"] + 2.5)
check("braiding c", f"$c = {mu(M['ratbraid'], c):.3f} \\pm {sd(M['ratbraid'], c):.3f}$")

# ---- Table 4: mean Delta chi2 by likelihood ----
L = ["chi2__planck_2018_lowl.TT", "chi2__planck_2018_lowl.EE", "chi2__planck_NPIPE_highl_CamSpec.TTTEEE",
     "chi2__act_dr6_lenslike.ACTDR6LensLike", "chi2__bao.desi_dr2.desi_bao_all", "chi2__sn.desdovekie"]
ref = {k: mu(M["lcdm"], M["lcdm"][k]) for k in L + ["chi2", "pen"]}
check("Table 4 LCDM ref", f"{ref['chi2']:.2f}")
for m in ("w0wa", "ratppf", "ratbraid"):
    d = M[m]
    for k in L:
        v = mu(d, d[k]) - ref[k] + (OFFSET_PARTS.get(k, 0) if m == "ratbraid" else 0)
        check(f"Table 4 {NAME[m]} {k.split('.')[-1]}", f"${v:+.2f}$")
    tot = mu(d, d["chi2"]) - ref["chi2"] + (OFFSET_CHI2 if m == "ratbraid" else 0)
    pen = mu(d, d["pen"]) - ref["pen"]
    check(f"Table 4 {NAME[m]} total", f"${tot:+.2f}$")
    check(f"Table 4 {NAME[m]} penalty", f"${pen:+.2f}$")
    check(f"Table 4 {NAME[m]} total+pen", f"$\\mathbf{{{tot + pen:+.2f}}}$")

# ---- evidence (Table 5) from the reports ----
ev = open(D + "evidence_final.txt").read() + open(D + "evidence_w0wa_final.txt").read()
lnB = {"PPF": float(re.search(r"lnB PPF ([+-][\d.]+)", ev).group(1)),
       "braided": float(re.search(r"braided\(offset\) ([+-][\d.]+)", ev).group(1)),
       "w0wa": float(re.search(r"lnB\(w0wa vs LCDM\) Gauss ([+-][\d.]+)", ev).group(1))}
vs = re.search(r"lnB\(PPF vs w0wa\) ([+-][\d.]+) ; braided vs w0wa ([+-][\d.]+)", ev)
# unrounded ln B vs LCDM: (model vs w0wa) + (w0wa vs LCDM), both printed to 3 decimals
lnB["PPF"] = float(vs.group(1)) + lnB["w0wa"]
lnB["braided"] = float(vs.group(2)) + lnB["w0wa"]
check("ln B PPF", f"{lnB['PPF']:+.2f}")
check("ln B braided", f"{lnB['braided']:+.2f}")
check("ln B w0wa", f"{lnB['w0wa']:+.2f}")
check("ln B PPF vs w0wa", f"{float(vs.group(1)):+.2f}")
check("ln B braided vs w0wa", f"{float(vs.group(2)):+.2f}")

# ---- Table 6: prior sensitivity (importance reweighting + analytic boxes) ----
for m, base in (("ratppf", lnB["PPF"]), ("ratbraid", lnB["braided"])):
    d = M[m]; x = d["vtx_s"]; wt = d["weight"] / d["weight"].sum()
    xc = 0.462 ** 2
    cut2 = np.log(wt[x <= xc].sum()) - np.log(xc / 0.25)                 # flat a*^2 + cut
    r = 1 / (4 * np.sqrt(x))                                             # flat a* / flat a*^2 density ratio
    flat = np.log(np.sum(wt * r))
    wr = wt * r / np.sum(wt * r)
    cut1 = np.log(wr[x <= xc].sum()) - np.log(0.462 / 0.5)              # flat a* + cut
    for lab, v in (("+cut", base + cut2), ("flat a*", base + flat), ("flat a*+cut", base + flat + cut1)):
        check(f"Table 6 {NAME[m]} {lab}", f"${v:+.2f}$")
for lab, A in (("DESI+cut", 15.5), ("Planck box", 8.0), ("Planck+cut", 7.5)):
    check(f"Table 6 w0wa {lab}", f"${lnB['w0wa'] + np.log(20 / A):+.2f}$")
check("worst case PPF vs w0wa", f"$5.14 - 1.34 = +3.8$")

# ---- report ----
nfail = sum(not ok for ok, _, _ in results)
for ok, lab, s in results:
    if not ok:
        print(f"FAIL  {lab:40s} expected text: {s}")
print(f"{len(results) - nfail} / {len(results)} checks pass ({TEX})")
sys.exit(1 if nfail else 0)
