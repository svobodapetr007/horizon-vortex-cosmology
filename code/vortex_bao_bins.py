"""
Where does the depth law gain over the linear law?  Per-bin DESI DR2 and chronometer chi^2 at the FULL-Planck
(CLASS) best fits of LCDM, the linear vortex law and the depth law, plus the per-likelihood split from Cobaya.
Then the future (a > 1) of the depth law.
Usage: python vortex_bao_bins.py [sn]      (default desdovekie; best fits from planck_runs/class/<sn>_<model>.minimum.txt)
"""
import sys
import numpy as np
from cobaya.model import get_model
import vortex_planck_class as vpc
import vortex_full_tests as ft

C = 299792.458
sn = sys.argv[1] if len(sys.argv) > 1 else "desdovekie"
MODELS = {"lcdm": "LCDM", "vortex": "linear law", "vtx": "depth law"}


def best(model):
    lines = open(f"planck_runs/class/{sn}_{model}.minimum.txt").read().splitlines()
    return dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))


DESI_DIR = f"{vpc.PACKAGES}/data/bao_data/desi_bao_dr2"
DESI_MEAN = [(float(z), float(v), q) for z, v, q in
             (l.split() for l in open(f"{DESI_DIR}/desi_gaussian_bao_ALL_GCcomb_mean.txt") if not l.startswith("#"))]
DESI_COV = np.loadtxt(f"{DESI_DIR}/desi_gaussian_bao_ALL_GCcomb_cov.txt")

zc, Hc, Pc = ft.load_cc()
rows, cc_rows, like_rows = {}, {}, {}
for key, label in MODELS.items():
    b = best(key)
    m = get_model(vpc.info_for(sn, key))
    pt = {p: b[p] for p in m.parameterization.sampled_params()}
    ll = np.atleast_1d(m.loglikes(pt, return_derived=False))
    like_rows[key] = dict(zip(m.likelihood.keys(), -2 * np.asarray(ll)))
    cl = m.theory["classy"].classy
    rd = cl.rs_drag()
    DM = lambda z: (1 + z) * cl.angular_distance(z)
    DH = lambda z: 1 / cl.Hubble(z)
    # Per-bin chi^2 with DESI's released mean vector and covariance (the same files Cobaya's bao.desi_dr2 uses),
    # so the seven bins add up to the Cobaya DESI chi^2. The bins are uncorrelated with each other.
    theory = {"DV_over_rs": lambda z: (z * DM(z)**2 * DH(z))**(1 / 3) / rd,
              "DM_over_rs": lambda z: DM(z) / rd, "DH_over_rs": lambda z: DH(z) / rd}
    resid = np.array([v - theory[q](z) for z, v, q in DESI_MEAN])
    out = []
    for z in sorted({z for z, _, _ in DESI_MEAN}):
        idx = [i for i, (zz, _, _) in enumerate(DESI_MEAN) if zz == z]
        d, B = resid[idx], DESI_COV[np.ix_(idx, idx)]
        pull = {DESI_MEAN[i][2]: resid[i] / np.sqrt(DESI_COV[i, i]) for i in idx}
        if len(idx) == 1:
            out.append((z, "DV", float(d @ np.linalg.solve(B, d)), pull["DV_over_rs"], np.nan))
        else:
            out.append((z, "DM,DH", float(d @ np.linalg.solve(B, d)), pull["DM_over_rs"], pull["DH_over_rs"]))
    rows[key] = out
    d = Hc - cl.Hubble(zc) * C if np.ndim(zc) == 0 else Hc - np.array([cl.Hubble(z) * C for z in zc])
    cc_rows[key] = (d * (Pc @ d), d @ Pc @ d)

print(f"Per-likelihood chi^2 at the full-Planck best fits ({sn})")
names = list(like_rows["lcdm"].keys())
print(f"  {'likelihood':>45} | " + " | ".join(f"{MODELS[k]:>10}" for k in MODELS) + " | linear-LCDM | depth-LCDM | depth-linear")
for n in names + ["TOTAL"]:
    v = {k: (sum(like_rows[k].values()) if n == "TOTAL" else like_rows[k][n]) for k in MODELS}
    print(f"  {n:>45} | " + " | ".join(f"{v[k]:10.2f}" for k in MODELS) +
          f" | {v['vortex']-v['lcdm']:+11.2f} | {v['vtx']-v['lcdm']:+10.2f} | {v['vtx']-v['vortex']:+12.2f}")

print("\nDESI DR2 per bin: chi^2 (pulls: data - model in sigma, DM then DH)")
print(f"  {'z':>5} {'obs':>6} | " + " | ".join(f"{MODELS[k]:>22}" for k in MODELS) + " | depth-linear")
for i in range(len(rows["lcdm"])):
    z, kind = rows["lcdm"][i][:2]
    cells = []
    for k in MODELS:
        _, _, c, a, bb = rows[k][i]
        cells.append(f"{c:6.2f} ({a:+.2f},{bb:+.2f})" if np.isfinite(bb) else f"{c:6.2f} ({a:+.2f})      ")
    print(f"  {z:5.3f} {kind:>6} | " + " | ".join(f"{c:>22}" for c in cells) + f" | {rows['vtx'][i][2]-rows['vortex'][i][2]:+.2f}")
tot = {k: sum(r[2] for r in rows[k]) for k in MODELS}
print(f"  {'total':>12} | " + " | ".join(f"{tot[k]:>22.2f}" for k in MODELS) + f" | {tot['vtx']-tot['vortex']:+.2f}")

print("\nCosmic chronometers (not in the full-Planck likelihood; evaluated at those best fits), chi^2 contribution by point")
print(f"  {'z':>6} | " + " | ".join(f"{MODELS[k]:>10}" for k in MODELS))
for j, z in enumerate(np.atleast_1d(zc)):
    print(f"  {z:6.3f} | " + " | ".join(f"{cc_rows[k][0][j]:10.2f}" for k in MODELS))
print(f"  {'total':>6} | " + " | ".join(f"{cc_rows[k][1]:10.2f}" for k in MODELS))

# ------------------------------------------------------------------ future of the depth law
print("\nFuture of the depth law (a > 1), s = a*^2 = 0.125, Om = 0.309 (MCMC means)")
s, om = 0.125, 0.309
print(f"  {'a':>6} | {'w':>7} | {'rho_DE/rho_DE0':>14} | {'Omega_DE':>8} | {'q':>7}")
for a in [1, 1.5, 2, 3, 5, 10, 100]:
    w = -1 + s * (1 - om / a**3)
    lr = -3 * s * (np.log(a) + om * (a**-3 - 1) / 3)
    rde = (1 - om) * np.exp(lr); rm = om / a**3
    ode = rde / (rde + rm)
    q = 0.5 * (1 + 3 * w * ode)
    print(f"  {a:6.1f} | {w:+7.3f} | {np.exp(lr):14.4f} | {ode:8.4f} | {q:+7.3f}")
print(f"  w -> -1 + s = {-1+s:.3f} (> -1, < -1/3): acceleration continues forever, rho_DE decays as a^(-3s) = a^{-3*s:.3f};")
print("  no turnaround, no big rip; the inner-horizon braking of the picture is NOT in the law as written.")
