"""Figures of Paper 2.  Run from this folder, after unpack_samples.py:  python make_figures.py     (reads planck_runs/, writes figures/)"""
import contextlib, io, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.getcwd()); _p = plt.subplots
s_ = open("vortex_stack_sn_lya_des.py").read()
with contextlib.redirect_stdout(io.StringIO()): exec(s_[:s_.index('print("\\n".join(out)); open(M + "stack')])
OUT = "figures/"; INK, INK2, GR = "#191919", "#666666", "#e6e6e6"; COL = {"lcdm": "#666666", "w0wa": "#00b894", "ratppf": "#257de0", "ratbraid": "#f47230"}
NAME = {"lcdm": r"$\Lambda$CDM", "w0wa": r"$w_0w_a$CDM", "ratppf": "rational law", "ratbraid": r"braided, $\beta=1.5$"}; MK = {"lcdm": "D", "w0wa": "s", "ratppf": "o", "ratbraid": "^"}
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK, "text.color": INK, "axes.linewidth": .6, "legend.frameon": False, "font.family": "serif", "mathtext.fontset": "cm", "savefig.dpi": 200})
def done(f, n): f.savefig(OUT + n + ".pdf", bbox_inches="tight"); f.savefig(OUT + n + ".png", bbox_inches="tight"); plt.close(f)
def clean(a): [a.spines[k].set_visible(False) for k in ("top", "right", "left")]; a.tick_params(axis="y", length=0)
def lb(m, sn, cb, k="mean"): return LN[m] + lnz(m, LL(m, sn, cb, k)) - lnz("lcdm", LL("lcdm", sn, cb, k))

# 1 evidence
f, a = plt.subplots(figsize=(6.3, 4.6)); y = 0; yt, yl = [], []; TX = {"base": "CMB + DR2 BAO + SNe", "+Lya": r"+ Ly$\alpha$ full shape", "+DES": "+ DES Y6", "+both": "+ both"}
for x0, x1, t in ((-5, 0, ""), (0, 1, "inconclusive"), (1, 2.5, "weak"), (2.5, 5, "moderate"), (5, 11, "strong")):
    if x0 >= 0: a.axvspan(x0, x1, color=INK, alpha={0: 0, 1: .025, 2.5: .055, 5: .09}[x0], lw=0)
    if t and x0 > 0: a.text((x0 + min(x1, 10.4)) / 2, .95, t, ha="center", fontsize=7.5, color=INK2)
for sn in SNC:
    a.text(-7.7, y + .1, sn, fontweight="bold", fontsize=9, va="center", ha="left"); y -= 1
    for cb in COMB:
        for m, dy in (("ratppf", .13), ("w0wa", -.13)):
            if "DES" in cb or cb == "+both": a.plot([lb(m, sn, cb, "lens"), lb(m, sn, cb, "shear")], [y + dy] * 2, color=COL[m], lw=1.6, alpha=.55, solid_capstyle="round")
            a.plot(lb(m, sn, cb), y + dy, MK[m], color=COL[m], ms=6.5, mec="white", mew=.8, label=NAME[m] if (sn, cb) == ("DES-Dovekie", "base") else None)
        a.text(-7.5, y, TX[cb], fontsize=8.5, va="center", ha="left"); y -= 1
    y -= .25
a.axvline(0, color=INK2, lw=.8); a.set_xlim(-7.8, 10.5); a.set_ylim(y + .5, 1.4); a.set_yticks([]); a.set_xticks(range(-4, 11, 2)); a.set_xlabel(r"$\ln B$ against $\Lambda$CDM"); clean(a); a.legend(loc="lower center", bbox_to_anchor=(.42, 1.0), ncol=2, fontsize=8.5, handletextpad=.3); done(f, "fig_evidence")

# 2 Lya
from vortex_lya_fs import iM, iH, mb, Cb
f, a = plt.subplots(figsize=(6.0, 2.7)); R = mb[iM] / mb[iH]; sR = R * np.sqrt(Cb[iM, iM] / mb[iM] ** 2 + Cb[iH, iH] / mb[iH] ** 2 - 2 * Cb[iM, iH] / mb[iM] / mb[iH]); rows_ = [("DESI DR2 BAO point", R, sR, INK, "o"), (r"Ly$\alpha$ broadband AP", 4.578, .052, INK, "o"), (r"Ly$\alpha$ full shape, combined", 4.572, .046, INK, "o")]
for m in ("lcdm", "w0wa", "ratppf"):
    S, q, w, om, s8, ly = Q[m]; P = {"h": q("H0") / 100, "ob": q("omega_b"), "oc": q("omega_cdm"), "rd": q("rs_drag"), "Nm": 1, "m": .06, "Nur": 2.0328}
    if m == "w0wa": P.update(w0=q("w0_fld"), wa=q("wa_fld"))
    if m == "ratppf": P["s"] = q("vtx_s")
    v = vec(P, "rat" if m == "ratppf" else m); r = v[:, iM] / v[:, iH]; rows_.append((NAME[m], w @ r, np.sqrt(w @ (r - w @ r) ** 2), COL[m], MK[m])); print(m, "DM/DH %.4f +- %.5f" % rows_[-1][1:3])
print("BAO point DM/DH %.3f +- %.3f" % (R, sR)); a.axvspan(4.578 - .052, 4.578 + .052, color=INK, alpha=.06, lw=0)
for i, (t, x, e, cc, mk) in enumerate(rows_): a.errorbar(x, -i - (i > 2) * .4, xerr=e, fmt=mk, color=cc, ms=6, lw=1.6, mec="white", mew=.7)
a.set_yticks([-i - (i > 2) * .4 for i in range(6)]); a.set_yticklabels([r_[0] for r_ in rows_]); a.set_xlabel(r"$D_M/D_H$ at $z=2.33$"); clean(a); done(f, "fig_lya")

# 3 S8
f, ax = plt.subplots(1, 2, figsize=(6.6, 2.9), sharex=True, gridspec_kw=dict(wspace=.75)); 
for a, t, sv, k in ((ax[0], r"$3\times2$pt", [("DES Y6", .789, .012, .012)], "mean"), (ax[1], "cosmic shear only", [("DES Y6 shear", .783, .019, .015), ("KiDS-Legacy", .815, .016, .021), (r"HSC Y3 $C_\ell$", .776, .032, .033), (r"HSC Y3 $\xi_\pm$", .769, .031, .034)], "shear")):
    lab = []; i = 0
    for n_, c0, u, d_ in sv: a.errorbar(c0, -i, xerr=[[d_], [u]], fmt="o", color=INK, ms=5.5, lw=1.5, mec="white", mew=.7); lab.append((-i, n_)); i += 1
    i += .4
    for m in MO:
        S, q, w, om, s8, ly = Q[m]; fa = [1., 1.] if m == "lcdm" else ratio(m, q, om); x = s8 * (np.mean(fa, 0) if k == "mean" else fa[0]); mu_, e = w @ x, np.sqrt(w @ (x - w @ x) ** 2); print(t, m, "%.4f +- %.4f" % (mu_, e)); a.errorbar(mu_, -i, xerr=e, fmt=MK[m], color=COL[m], ms=6, lw=1.6, mec="white", mew=.7); lab.append((-i, NAME[m])); i += 1
    if k == "mean": a.axvspan(.777, .801, color=INK, alpha=.06, lw=0)
    a.set_yticks([l[0] for l in lab]); a.set_yticklabels([l[1] for l in lab]); a.set_title(t, fontsize=9.5); a.set_xlabel(r"$S_8$ inferred assuming $\Lambda$CDM"); clean(a)
done(f, "fig_s8")

# 4 neutrino mass
f, a = plt.subplots(figsize=(5.0, 2.9))
for m, st in (("lcdm", "--"), ("ratppf", "-")):
    p = M + m + "_mnu_final_samples.txt"; h = open(p).readline().lstrip("# ").split(); S = np.loadtxt(p); w = S[:, h.index("weight")]; x = S[:, h.index("mnu")]; g_ = np.linspace(0, .2, 201); bw = .011; k = np.zeros_like(g_)
    for i in range(0, len(x), 2000): xx, ww = x[i:i + 2000], w[i:i + 2000]; k += (ww * (np.exp(-.5 * ((g_[:, None] - xx) / bw) ** 2) + np.exp(-.5 * ((g_[:, None] + xx) / bw) ** 2))).sum(1)      # reflection at 0
    k /= np.trapezoid(k, g_); o = np.argsort(x); l95 = np.interp(.95, np.cumsum(w[o]) / w.sum(), x[o]); print("mnu", m, "%.4f" % l95); a.plot(g_, k, st, color=COL[m], lw=2, label=NAME[m]); a.plot([l95] * 2, [0, np.interp(l95, g_, k)], color=COL[m], lw=1, ls=st)
    a.annotate(f"95%: {l95:.3f} eV", (l95, np.interp(l95, g_, k)), xytext=(l95 + (.012 if m == "ratppf" else .016), np.interp(l95, g_, k) + (2.0 if m == "ratppf" else 5.0)), fontsize=8, color=INK, arrowprops=dict(arrowstyle="-", lw=.5, color=INK2))
for v, t in ((.059, "NO"), (.10, "IO")): a.axvline(v, color=INK2, lw=.6, ls=":"); a.text(v + .001, a.get_ylim()[1] * .98, t + " minimum", fontsize=7, color=INK2, va="top")
a.set_xlim(0, .2); a.set_ylim(0); a.set_xlabel(r"$\Sigma m_\nu$ [eV]"); a.set_ylabel("posterior density"); [a.spines[k].set_visible(False) for k in ("top", "right")]; a.legend(fontsize=8.5, loc="center right"); done(f, "fig_mnu")

# 5 braided
S, q, w, om, s8, ly = Q["ratbraid"]; F0 = np.mean(ratio("ratppf", Q["ratppf"][1], Q["ratppf"][3]), 0); F0 = Q["ratppf"][2] @ F0; z0 = np.log(Q["lcdm"][2] @ np.exp(-.5 * c2d(Q["lcdm"][4], Q["lcdm"][3], d))); f, a = plt.subplots(figsize=(5.4, 3.1)); bb = (1, 1.5, 3); print("braided penalties, rows full/half/none:")
for fr, al, ls, t in ((1, 1, "-", "full lensing boost"), (.5, .75, "--", "half the boost"), (0, .5, ":", "no boost (fully screened)")):
    v = [binned("ratbraid", F0 + fr * (np.mean(ratio(tg, q, om), 0) - F0), 7.336, 0)[0] - z0 for tg in ("ratbraid_b1", "ratbraid", "ratbraid_b3")]; print(fr, np.round(v, 2)); a.plot(bb, v, ls, marker="^", color=COL["ratbraid"], alpha=al, lw=2, ms=6.5, mec="white", mew=.7); a.text(3.06, v[-1], t, fontsize=8.5, va="center")
bc = [1, 1.25, 1.5, 2, 3]; a.plot(bc, [-.32, -.08, 0, .13, -.06], "-", color=INK2, lw=1.6, marker="o", ms=4.5, mec="white", mew=.6); a.text(3.06, .22, "CMB alone", fontsize=8.5, va="center", color=INK2)
a.axhline(0, color=INK2, lw=.5); a.set_xlim(.9, 4.1); a.set_xticks([1, 1.5, 2, 2.5, 3]); a.set_xlabel(r"braiding strength $\beta$"); a.set_ylabel(r"change of $\ln B$"); [a.spines[k].set_visible(False) for k in ("top", "right")]; done(f, "fig_braided")

# 6 amplitude by data set
f, a = plt.subplots(figsize=(5.4, 3.0)); g_ = np.linspace(0, 1, 401)
for u, t, cc, ls in (("B", "BAO", "#8a5cd6", "-"), ("S", "supernovae", "#c98500", "-."), ("C", "CMB", INK2, ":"), ("SBC", "all three", COL["ratppf"], "-")):
    z_ = np.load(f"planck_runs/susp_a1/rational_{u}_1.npz"); x = z_["x"][:, 3]; w_ = z_["w"] / z_["w"].sum(); bw = max(.012, .9 * np.sqrt(w_ @ (x - w_ @ x) ** 2) * float(z_["n"]) ** -.2); k = np.zeros_like(g_)
    for r_ in (x, -x, 2 - x): k += np.array([w_ @ np.exp(-.5 * ((v - r_) / bw) ** 2) for v in g_])
    k /= np.trapezoid(k, g_); a.plot(g_, k / k.max(), ls, color=cc, lw=2, label=t); o = np.argsort(x); print("a2", t, np.round(np.interp([.16, .5, .84], np.cumsum(w_[o]), x[o]), 3))
a.axvline(.25, color=INK, lw=1); a.text(.258, 1.07, r"ceiling $a_*^2=1/4$", fontsize=8.5, va="center"); a.set_xlim(0, 1); a.set_ylim(0, 1.13); a.set_xlabel(r"$a_*^2$ (ceiling lifted to 1 for this test)"); a.set_ylabel("posterior / peak"); [a.spines[k].set_visible(False) for k in ("top", "right")]; a.legend(loc="lower center", bbox_to_anchor=(.5, 1.0), ncol=4, fontsize=8.5, columnspacing=1.4, handlelength=2.2); done(f, "fig_astar_data")
