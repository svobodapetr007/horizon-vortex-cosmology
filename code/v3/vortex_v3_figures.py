"""
Publication figures for v3 (research, 18 Dec 2026). Reads only finished, replay-validated chain products.

  fig_contours   overlaid posteriors (H0, Omega_m, S8, tau) for LCDM, w0waCDM, rational PPF, rational braided (beta = 1.5)
  fig_astar      1D a*^2 posteriors (PPF, braided) with the horizon wall a*^2 = 0.25 and the trapping bound a* <= 0.462
  fig_wz         w(z) 68/95 % bands: rational depth law (Chain 1) vs w0waCDM (Chain 4); also prints the crossing redshifts
  fig_beta_isw   (a) Delta chi2 vs PPF along the beta scan: ACT+PR4 lensing (in the likelihood), unWISE ISW (approximate,
                 external), and their sum; (b) unWISE galaxy-ISW amplitude / LCDM per sample vs the Krolewski & Ferraro
                 measurements (arXiv:2110.13959 Table 2)

Inputs: planck_runs/mcmc/{lcdm,w0wa,ratppf,ratbraid}_final_samples.txt, beta_scan_summary.txt numbers (copied below).
Output: figures_v3/*.pdf and *.png
Colours (fixed per model in every figure; dataviz default slots 1-3 validated, LCDM as a neutral dashed reference):
  PPF #257de0, braided #f47230, w0wa #00b894, LCDM #666666.
"""
import gzip
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from getdist import MCSamples, plots

D = "planck_runs/mcmc/"; OUT = "figures_v3"; os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
COL = {"lcdm": "#666666", "w0wa": "#00b894", "ratppf": "#257de0", "ratbraid": "#f47230"}
LAB = {"lcdm": r"$\Lambda$CDM", "w0wa": r"$w_0w_a$CDM", "ratppf": "rational law (PPF)",
       "ratbraid": r"rational law, braided ($\beta=1.5$)"}
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.linewidth": 0.6, "legend.frameon": False,
                     "savefig.dpi": 200, "font.family": "serif", "mathtext.fontset": "cm"})


def load(m):
    f = f"{D}{m}_final_samples.txt"
    f = f if os.path.exists(f) else f + ".gz"          # the release ships the samples gzipped
    n = (gzip.open(f, "rt") if f.endswith(".gz") else open(f)).readline().lstrip("# ").split(); S = np.loadtxt(f)
    c = {k: i for i, k in enumerate(n)}
    om = (S[:, c["omega_b"]] + S[:, c["omega_cdm"]] + 0.06 / 93.14) / (S[:, c["H0"]] / 100) ** 2
    d = {"w": S[:, 0], "H0": S[:, c["H0"]], "Omega_m": om, "S8": S[:, c["sigma8"]] * np.sqrt(om / 0.3),
         "tau": S[:, c["tau_reio"]]}
    for k in ("vtx_s", "w0_fld", "wa_fld"):
        if k in c:
            d[k] = S[:, c[k]]
    return d


M = {m: load(m) for m in ("lcdm", "w0wa", "ratppf", "ratbraid")}
ORDER = ("lcdm", "w0wa", "ratppf", "ratbraid")


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{name}.{ext}", bbox_inches="tight")
    plt.close(fig)


# ---------------- fig_contours ----------------
P = ["H0", "Omega_m", "S8", "tau"]
PL = [r"H_0\ [{\rm km\,s^{-1}\,Mpc^{-1}}]", r"\Omega_{\rm m}", r"S_8", r"\tau"]
samples = [MCSamples(samples=np.column_stack([M[m][p] for p in P]), weights=M[m]["w"], names=P, labels=PL,
                     label=LAB[m], settings={"smooth_scale_2D": 0.4, "smooth_scale_1D": 0.4}) for m in ORDER]
g = plots.get_subplot_plotter(width_inch=6.5)
g.settings.legend_fontsize = 9; g.settings.axes_fontsize = 8; g.settings.lab_fontsize = 10
g.settings.alpha_filled_add = 0.55; g.settings.linewidth_contour = 1.0
g.triangle_plot(samples, P, filled=[False, True, True, True], contour_colors=[COL[m] for m in ORDER],
                contour_ls=["--", "-", "-", "-"], contour_lws=[1.2, 1.0, 1.0, 1.0], legend_loc="upper right",
                param_limits={"tau": (0.025, 0.085)})
g.export(f"{OUT}/fig_contours.pdf"); g.export(f"{OUT}/fig_contours.png")
plt.close("all")

# ---------------- fig_astar ----------------
fig, ax = plt.subplots(figsize=(3.4, 2.5))
xs = np.linspace(0, 0.25, 400)
for m, ls in (("ratppf", "-"), ("ratbraid", "-")):
    s = MCSamples(samples=M[m]["vtx_s"][:, None], weights=M[m]["w"], names=["x"], ranges={"x": [0, 0.25]},
                  settings={"smooth_scale_1D": 0.3})
    den = s.get1DDensity("x"); y = den.Prob(xs); y = y / y.max()
    ax.plot(xs, y, color=COL[m], lw=1.6, ls=ls, label={"ratppf": "PPF", "ratbraid": r"braided ($\beta=1.5$)"}[m])
ax.axvspan(0.25, 0.275, color="#d9d9d9", lw=0)
ax.axvline(0.25, color=INK, lw=1.0)
ax.axvline(0.462 ** 2, color=INK2, lw=1.0, ls=":")
ax.text(0.2625, 0.5, r"no horizon ($a_*>0.5$)", fontsize=7, color=INK2, ha="center", va="center", rotation=90)
ax.text(0.462 ** 2 - 0.004, 0.95, r"trapping $a_*\leq0.462$", fontsize=7, color=INK2, ha="right", va="center", rotation=90)
ax.set_xlim(0, 0.275); ax.set_ylim(0, 1.25); ax.set_xlabel(r"$a_*^2$"); ax.set_ylabel(r"$P/P_{\max}$")
ax.legend(fontsize=7, loc="upper left"); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
save(fig, "fig_astar")


# ---------------- fig_wz ----------------
def wq(w, Wz, qs):
    out = []
    for j in range(Wz.shape[1]):
        i = np.argsort(Wz[:, j]); cw = np.cumsum(w[i]) / w.sum()
        out.append([Wz[i, j][np.searchsorted(cw, q)] for q in qs])
    return np.array(out).T


z = np.linspace(0, 2.5, 251); a = 1 / (1 + z); QS = (0.025, 0.16, 0.5, 0.84, 0.975)
rng = np.random.default_rng(18)
bands, cross = {}, {}
for m in ("ratppf", "w0wa"):
    d = M[m]; i = rng.choice(len(d["w"]), 6000, p=d["w"] / d["w"].sum()); w = np.ones(len(i))
    if m == "ratppf":
        u = d["Omega_m"][i, None] * (1 + z[None, :]) ** 3; Wz = -1 + 2 * d["vtx_s"][i, None] * (1 - u) / (1 + u)
        zc = d["Omega_m"][i] ** (-1 / 3) - 1
    else:
        Wz = d["w0_fld"][i, None] + d["wa_fld"][i, None] * (1 - a[None, :])
        x = (-1 - d["w0_fld"][i]) / d["wa_fld"][i]; zc = 1 / (1 - x) - 1   # 1 - a_c = x
    bands[m] = wq(w, Wz, QS); cross[m] = zc
fig, ax = plt.subplots(figsize=(4.6, 3.0))
ax.axhline(-1, color=COL["lcdm"], lw=1.0, ls="--", label=LAB["lcdm"])
for m in ("w0wa", "ratppf"):
    b = bands[m]
    ax.fill_between(z, b[0], b[4], color=COL[m], alpha=0.18, lw=0)
    ax.fill_between(z, b[1], b[3], color=COL[m], alpha=0.40, lw=0)
    ax.plot(z, b[2], color=COL[m], lw=1.6, label=LAB[m] + (r" (1 param.)" if m == "ratppf" else r" (2 param.)"))
for m, y in (("ratppf", -1.34), ("w0wa", -1.40)):
    q = np.quantile(cross[m], (0.16, 0.5, 0.84))
    ax.errorbar(q[1], y, xerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt="o", ms=4, color=COL[m], lw=1.2, capsize=2)
ax.text(0.62, -1.37, r"$w=-1$ crossing redshift (68 %)", fontsize=7, color=INK2, va="center")
ax.set_xlim(0, 2.5); ax.set_ylim(-1.45, -0.55); ax.set_xlabel(r"$z$"); ax.set_ylabel(r"$w(z)$")
ax.legend(fontsize=7, loc="upper right"); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
save(fig, "fig_wz")
for m in ("ratppf", "w0wa"):
    q = np.quantile(cross[m], (0.16, 0.5, 0.84)); print(f"crossing z {m}: {q[1]:.3f} (+{q[2]-q[1]:.3f} -{q[1]-q[0]:.3f})")
    print(f"  w(z=0) {bands[m][2][0]:.3f} [{bands[m][1][0]:.3f}, {bands[m][3][0]:.3f}];  "
          f"w(z=1) {bands[m][2][100]:.3f} [{bands[m][1][100]:.3f}, {bands[m][3][100]:.3f}]")

# ---------------- fig_beta_isw ----------------
beta = np.array([1.0, 1.05, 1.15, 1.25, 1.5])
lens = np.array([-1.87, -2.66, -2.73, -2.74, -2.72])          # mean Delta chi2 vs PPF, 25 Chain 2 draws (beta_scan_summary)
isw = np.array([1.48, 1.74, 2.05, 2.30, 2.97]) - 0.89          # unWISE chi2 minus PPF's 0.89 (approximate, external)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw={"wspace": 0.32})
a1.axhline(0, color=INK2, lw=0.8)
a1.plot(beta, lens, "-o", color="#6a4ce2", lw=1.6, ms=4, label="ACT+PR4 lensing (in likelihood)")
a1.plot(beta, isw, "-s", color="#008a17", lw=1.6, ms=4, label="unWISE ISW (approx., external)")
a1.plot(beta, lens + isw, "-^", color=INK, lw=1.6, ms=4, label="sum")
a1.set_xlabel(r"braiding strength $\beta = c/c_{\min}$"); a1.set_ylabel(r"$\Delta\chi^2$ vs unbraided (PPF)")
a1.legend(fontsize=7, loc="upper left"); a1.grid(color=GRID, lw=0.5); a1.set_axisbelow(True); a1.set_ylim(-3.4, 3.0)
zb = np.array([0.6, 1.1, 1.5])
a2.axhline(1, color=COL["lcdm"], lw=1.0, ls="--", label=LAB["lcdm"])
a2.plot(zb, [1.029, 1.0, 0.96], "-o", color=COL["ratppf"], lw=1.6, ms=4, label="rational law (PPF)")
for b, mean, sd, ls in ((1.05, [0.972, 0.8, 0.629], [0.014, 0.059, 0.099], ":"),
                        (1.5, [0.802, 0.58, 0.448], [0.05, 0.1, 0.12], "-")):
    a2.fill_between(zb, np.array(mean) - sd, np.array(mean) + sd, color=COL["ratbraid"], alpha=0.25 if b == 1.5 else 0.12, lw=0)
    a2.plot(zb, mean, ls=ls, marker="o", color=COL["ratbraid"], lw=1.6, ms=4, label=rf"braided, $\beta={b}$")
a2.errorbar(zb + 0.03, [0.73, 1.00, 1.14], yerr=[0.34, 0.39, 0.52], fmt="D", ms=4, color=INK, mfc="white", lw=1.0,
            capsize=2, label="unWISE data")
for zz, t in zip(zb, ("Blue", "Green", "Red")):
    a2.text(zz, 0.08, t, fontsize=7, color=INK2, ha="center")
a2.set_xlabel(r"$z$ of unWISE sample (Gaussian $dN/dz$)"); a2.set_ylabel(r"$A_{\rm ISW}/A_{\rm ISW}^{\Lambda\rm CDM}$")
a2.set_xlim(0.45, 1.7); a2.set_ylim(0, 2.45); a2.legend(fontsize=6.5, loc="upper left", ncol=2, columnspacing=0.8)
a2.grid(color=GRID, lw=0.5); a2.set_axisbelow(True)
a1.set_title("(a)", fontsize=9, loc="left"); a2.set_title("(b)", fontsize=9, loc="left")
save(fig, "fig_beta_isw")
print("wrote", sorted(os.listdir(OUT)))
