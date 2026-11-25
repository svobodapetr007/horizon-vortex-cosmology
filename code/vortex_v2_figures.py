#!/usr/bin/env python3
"""
Figures for v2 of the paper (outputs in ../paper/figures/, PDF + PNG; set FIGDIR to change):
  fig_wz       w(z): depth law (MCMC 68% band), v1 linear law, DESI DR2 Results IV w0wa + DES-Dovekie 68% band
  fig_kprofile full-Planck profile chi2(k) of 1 + w = s(k - Om(1+z)^3), per SN sample (whatever profiles exist)
  fig_astar    depth-law MCMC posterior of a*, with the trapping bounds of the three depth readings and the a* = 0.5 wall
Inputs: planck_runs/mcmc_vtx/*.1.txt[.gz] (30% burn-in), planck_runs/class_v2/<sn>_vtxk_k*.minimum.txt,
        planck_runs/class/<sn>_vtxk.minimum.txt, planck_runs/desi_w0wa_corr.txt (rho for the DESI band).
"""
import glob, gzip, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIGDIR = os.environ.get("FIGDIR", "../paper/figures")
os.makedirs(FIGDIR, exist_ok=True)
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"     # validated categorical slots 1-3 (dataviz reference palette)
INK, INK2, GRID = "#1f1f1e", "#5f5e58", "#e4e3de"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Noto Sans", "Helvetica", "Arial", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "legend.frameon": False, "lines.linewidth": 2, "savefig.dpi": 300,
})


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIGDIR}/{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {FIGDIR}/{name}" + ".{pdf,png}")


def load_chains():
    cols, W = None, []
    for f in sorted(glob.glob("planck_runs/mcmc_vtx/desdovekie_vtx_c*.1.txt") or glob.glob("planck_runs/mcmc_vtx/desdovekie_vtx_c*.1.txt.gz")):
        h = (gzip.open(f, "rt") if f.endswith(".gz") else open(f)).readline().lstrip("#").split()
        x = np.loadtxt(f)
        x = x[int(0.3 * len(x)):]
        W.append(x)
        cols = h
    x = np.concatenate(W)
    g = lambda n: x[:, cols.index(n)]
    return g("weight"), g("vtx_s"), g("Omega_m")


def wquant(v, w, q):
    i = np.argsort(v); cw = np.cumsum(w[i]); cw /= cw[-1]
    return np.interp(q, cw, v[i])


wt, s, om = load_chains()

# ---------------------------------------------------------------- fig_wz
z = np.linspace(0, 2.5, 251)
rng = np.random.default_rng(7)
idx = rng.choice(len(s), 4000, p=wt / wt.sum())
wd = -1 + s[idx, None] * (1 - om[idx, None] * (1 + z) ** 3)
d_lo, d_md, d_hi = np.percentile(wd, [16, 50, 84], axis=0)

a_lin, om_lin, sa_lin = 0.41, 0.3067, 0.07                    # v1 linear-law MCMC (CAMB)
al = np.clip(rng.normal(a_lin, sa_lin, 4000), 0, 0.5)
wl = -1 + (1 - om_lin) * al[:, None] ** 2 - 3 * al[:, None] ** 2 * z / (1 + z)
l_lo, l_md, l_hi = np.percentile(wl, [16, 50, 84], axis=0)

rho = -0.90
try:
    rho = float(re.search(r"rho\(w0,wa\) = (-?[\d.]+)", open("planck_runs/desi_w0wa_corr.txt").read()).group(1))
except Exception:
    pass
m, sd = np.array([-0.821, -0.65]), np.array([0.054, 0.20])
C = np.array([[sd[0]**2, rho*sd[0]*sd[1]], [rho*sd[0]*sd[1], sd[1]**2]])
p = rng.multivariate_normal(m, C, 4000)
wc = p[:, :1] + p[:, 1:] * z / (1 + z)
c_lo, c_md, c_hi = np.percentile(wc, [16, 50, 84], axis=0)

fig, ax = plt.subplots(figsize=(6.2, 3.8))
ax.axhline(-1, color=INK2, lw=0.8, ls=(0, (4, 3)), zorder=1)
ax.fill_between(z, c_lo, c_hi, color=INK2, alpha=0.14, lw=0, zorder=2)
ax.plot(z, c_md, color=INK2, lw=1.2, ls=(0, (6, 2, 1, 2)), zorder=3)
ax.fill_between(z, l_lo, l_hi, color=ORANGE, alpha=0.16, lw=0, zorder=3)
ax.plot(z, l_md, color=ORANGE, lw=2, ls=(0, (5, 2)), zorder=4)
ax.fill_between(z, d_lo, d_hi, color=BLUE, alpha=0.20, lw=0, zorder=4)
ax.plot(z, d_md, color=BLUE, lw=2, zorder=5)
zc_d = np.median(om) ** (-1 / 3) - 1
zc_l = (1 - om_lin) / (2 + om_lin)
for zc, col in [(zc_d, BLUE), (zc_l, ORANGE)]:
    ax.plot([zc], [-1], "o", ms=7, mfc=col, mec="white", mew=1.6, zorder=6)
ax.annotate(f"depth-law crossing z = {zc_d:.2f}", (zc_d, -1), (0.62, -0.80), color=INK, fontsize=8,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
ax.annotate(f"linear-law crossing z = {zc_l:.2f}", (zc_l, -1), (0.02, -1.36), color=INK, fontsize=8,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
ax.text(1.42, -1.62, "depth law (v2)", color=INK, ha="right", va="top", fontsize=8.5)
ax.text(1.75, np.interp(1.75, z, l_hi) + 0.03, "linear law (v1)", color=INK, ha="center", va="bottom", fontsize=8.5)
ax.text(1.75, np.interp(1.75, z, c_lo) - 0.03, r"DESI DR2 IV $w_0w_a$", color=INK, ha="center", va="top", fontsize=8.5)
ax.set_xlim(0, 2.5); ax.set_ylim(-2.75, -0.6)
ax.set_xlabel("redshift z"); ax.set_ylabel("dark-energy equation of state w(z)")
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
ax.legend(handles=[
    (Patch(color=BLUE, alpha=0.2, lw=0), Line2D([], [], color=BLUE, lw=2)),
    (Patch(color=ORANGE, alpha=0.16, lw=0), Line2D([], [], color=ORANGE, lw=2, ls=(0, (5, 2)))),
    (Patch(color=INK2, alpha=0.14, lw=0), Line2D([], [], color=INK2, lw=1.2, ls=(0, (6, 2, 1, 2))))],
    labels=["depth law, full-Planck MCMC (68%)", r"v1 linear law, $a_* = 0.41 \pm 0.07$ (68%)",
            rf"DESI DR2 IV + DES-Dovekie $w_0w_a$ (68%, $\rho = {rho:.2f}$ est.)"],
    loc="lower left", fontsize=7.8, handlelength=2.6)
save(fig, "fig_wz")

# ---------------------------------------------------------------- fig_kprofile
def mini(pfx):
    L = open(pfx + ".minimum.txt").read().splitlines()
    return dict(zip(L[0].lstrip("#").split(), map(float, L[1].split())))

samples = [("desdovekie", "DES-Dovekie", BLUE, "o"), ("pantheonplus", "Pantheon+", ORANGE, "s"), ("union3", "Union3", AQUA, "D")]
fig, ax = plt.subplots(figsize=(6.2, 3.9))
for lev, lab in [(1, r"$\Delta\chi^2 = 1$"), (4, r"$\Delta\chi^2 = 4$")]:
    ax.axhline(lev, color=INK2, lw=0.8, ls=(0, (4, 3)))
    ax.text(0.835, lev - 0.07, lab, color=INK2, fontsize=7.5, ha="left", va="top")
ax.axvline(1.0, color=INK, lw=0.9)
ax.text(1.005, 5.75, "lock k = 1", color=INK, fontsize=8, va="top")
shown = []
for sn, lab, col, mk in samples:
    pts = []
    for f in glob.glob(f"planck_runs/class_v2/{sn}_vtxk_k*.minimum.txt"):
        k = float(re.search(r"_k([\d.]+)\.minimum", f).group(1))
        pts.append((k, mini(f[:-len(".minimum.txt")])["chi2"]))
    lock = f"planck_runs/class/{sn}_vtx.minimum.txt"   # the locked depth-law fit is the k = 1 point too
    if os.path.exists(lock):
        c1 = mini(lock[:-len(".minimum.txt")])["chi2"]
        pts = [(kk, min(cc, c1) if abs(kk - 1) < 1e-6 else cc) for kk, cc in pts]
    if len(pts) < 4:
        continue
    pts.sort(); k, c = map(np.array, zip(*pts))
    try:
        fr = mini(f"planck_runs/class/{sn}_vtxk"); cmin = min(c.min(), fr["chi2"])
        ax.plot([fr["vtx_k"]], [fr["chi2"] - cmin], marker=mk, ms=6.5, mfc="white", mec=col, mew=1.6, ls="none", zorder=5)
    except Exception:
        cmin = c.min()
    d = c - cmin
    ax.plot(k, d, color=col, lw=2, marker=mk, ms=6.5, mfc=col, mec="white", mew=1.4, label=lab, zorder=4)
    shown.append(lab)
ax.plot([], [], marker="o", ms=6.5, mfc="white", mec=INK2, mew=1.6, ls="none", label="single free-k minimizer run")
ax.set_xlim(0.82, 1.64); ax.set_ylim(-0.15, 5.9)
ax.set_xlabel(r"crossing threshold k in $1 + w = s\,[k - \Omega_m(1+z)^3]$")
ax.set_ylabel(r"profile $\Delta\chi^2$ (full Planck + DESI DR2 + SNe)")
ax.legend(loc="upper right", fontsize=8)
save(fig, "fig_kprofile")

# ---------------------------------------------------------------- fig_astar
a = np.sqrt(s)
bins = np.linspace(0, 0.62, 63)
h, e = np.histogram(a, bins=bins, weights=wt, density=True)
cen = 0.5 * (e[1:] + e[:-1])
fig, ax = plt.subplots(figsize=(6.2, 3.4))
ax.axvspan(0.5, 0.62, color=INK2, alpha=0.10, lw=0)
ax.text(0.56, h.max() * 1.02, "no horizon\n($a_* > 0.5$)", color=INK2, ha="center", va="top", fontsize=7.5)
TOP = h.max() * 1.25
ax.bar(cen, h, width=(e[1] - e[0]) * 0.86, color=BLUE, alpha=0.85, lw=0, zorder=3)
lo68, hi68 = wquant(a, wt, 0.16), wquant(a, wt, 0.84)
mean = np.sum(wt * a) / wt.sum()
ax.axvline(mean, color=INK, lw=1.2, zorder=4)
ax.annotate(f"mean {mean:.3f}\n68% [{lo68:.3f}, {hi68:.3f}]", (mean, h.max() * 0.85), (0.015, h.max() * 0.85),
            color=INK, fontsize=8, va="center", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
# trapping bounds of the three depth readings (paper Sec. 6.1), drawn at the posterior-mean Omega_m;
# P(in bound) uses each sample's own Omega_m
omb = np.sum(wt * om) / wt.sum()
b_lin, b_rp, b_q = omb * np.sqrt(1 - omb**2), np.sqrt(omb) / (1 + omb), np.sqrt(omb * (1 - omb))
bounds = [(b_lin, f"linear reading {b_lin:.3f}"), (b_rp, r"$R_+$ reading " + f"{b_rp:.3f}"),
          (b_q, f"quadratic (adopted) {b_q:.3f}"), (0.5, "horizon wall 0.5")]
for i, (b, lab) in enumerate(bounds):
    ax.axvline(b, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=2)
    ax.text(b - 0.003, TOP * 0.98, lab.replace("\n", " "), color=INK2, fontsize=7, rotation=90, ha="right", va="top")
pin = np.sum(wt[a <= np.sqrt(om * (1 - om))]) / wt.sum(); pwall = np.sum(wt[a > 0.5]) / wt.sum()
ax.set_xlim(0, 0.62); ax.set_ylim(0, TOP)
ax.set_xlabel(r"vortex spin $a_*$ (prior flat in $a_*^2 \in [0, 0.5]$)"); ax.set_ylabel("posterior density")
ax.text(0.015, TOP * 0.97, f"P(inside quadratic bound) = {pin:.2f}\nP($a_*$ > 0.5) = {pwall:.3f}", color=INK, fontsize=8, va="top")
save(fig, "fig_astar")
print(f"rho used for DESI band: {rho:.3f}; bounds at Om = {omb:.4f}: {b_lin:.3f}, {b_rp:.3f}, {b_q:.3f}; "
      f"P(inside quadratic bound) = {pin:.3f}; P(a*>0.5) = {pwall:.4f}")
