#!/usr/bin/env python3
"""
check_results.py: recompute every headline number of paper v2 from the logged outputs in this repository.

No data download, no CLASS build and no likelihood evaluation is needed: the script reads the logged
minimizer outputs (planck_runs/), the six MCMC chains (planck_runs/mcmc_vtx/*.gz) and the nested-sampling
results (evidence_runs/), recomputes the derived numbers, and compares each with the value printed in the
paper (rounded as printed). It takes about a minute (most of it the CPL projection of 1,500 MCMC samples).

    python check_results.py            all checks
    python check_results.py --quick    skip the MCMC section (a few seconds)

Exit status 0 if every check passes. To regenerate the logged outputs themselves, see README.md.
"""
import glob
import gzip
import re
import sys

import numpy as np

QUICK = "--quick" in sys.argv
OMNU_H2 = 0.06 / 93.14          # one massive neutrino of 0.06 eV, as in the Cobaya runs
results = []                     # (section, label, paper string, computed value, passed)


def check(section, label, paper, value, fmt="{:.4f}"):
    """Pass if `value` rounds to the number printed in the paper (half a unit in its last digit)."""
    paper_num = float(paper.replace("−", "-").replace("%", ""))
    decimals = len(paper.split(".")[1].rstrip("%")) if "." in paper else 0
    ok = abs(value - paper_num) <= 0.5 * 10 ** (-decimals) + 1e-9
    results.append((section, label, paper, fmt.format(value), ok))


def minimum(path):
    """Best-fit parameters and chi2 from a Cobaya *.minimum.txt file."""
    lines = open(path).read().splitlines()
    d = dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))
    if "Omega_m" not in d and "omega_cdm" in d:
        d["Omega_m"] = (d["omega_b"] + d["omega_cdm"] + OMNU_H2) / (d["H0"] / 100) ** 2
    return d


def chi2(path):
    return minimum(path)["chi2"]


# ---------------------------------------------------------------- A. depth-law algebra (paper Section 4.3)
A = "A. Depth-law algebra (Sec. 4.3)"
lnrho = lambda z, s, om: 3 * s * np.log1p(z) - s * om * ((1 + z) ** 3 - 1)     # closed form of rho_DE / rho_DE,0
w_depth = lambda z, s, om: -1 + s * (1 - om * (1 + z) ** 3)

# closed form agrees with direct integration of d ln rho / d ln(1+z) = 3 (1 + w)
from scipy.integrate import solve_ivp
sol = solve_ivp(lambda x, y: [3 * (1 + w_depth(np.expm1(x), 0.127, 0.3088))], [0, np.log(6)], [0.0],
                rtol=1e-11, atol=1e-13, dense_output=True)
zz = np.linspace(0, 5, 200)
err = np.max(np.abs(sol.sol(np.log1p(zz))[0] - lnrho(zz, 0.127, 0.3088)))
check(A, "closed-form ln rho_DE(z) vs numerical integration, max |difference|", "0.000000", err, "{:.1e}")

check(A, "z_cross = Om^(-1/3) - 1 at Om = 0.3106 (lower end of the quoted range)", "0.477", 0.3106 ** (-1 / 3) - 1)
check(A, "z_cross at Om = 0.31", "0.478", 0.31 ** (-1 / 3) - 1)
zc = 0.31 ** (-1 / 3) - 1
check(A, "rho_DE peak / rho_DE,0 at z_cross (a*^2 = 0.114, Om = 0.31)", "1.056", np.exp(lnrho(zc, 0.114, 0.31)))
for z, p in [(1, "0.216"), (2, "0.046"), (3, "0.006")]:
    r = (1 - 0.31) * np.exp(lnrho(z, 0.114, 0.31))
    check(A, f"Omega_DE at z = {z} (a*^2 = 0.114, Om = 0.31)", p, r / (0.31 * (1 + z) ** 3 + r))
check(A, "w(2.5), best fit a*^2 = 0.114, Om = 0.31", "-2.40", w_depth(2.5, 0.114, 0.31))
check(A, "w(2.5), MCMC mean a*^2 = 0.127, Om = 0.31", "-2.56", w_depth(2.5, 0.127, 0.31))
check(A, "w(2.5) with the CLASS tanh safeguard (a*^2 = 0.114)", "-2.31",
      -1 + 3 * np.tanh((w_depth(2.5, 0.114, 0.31) + 1) / 3))
check(A, "future w -> -1 + a*^2 (best fit 0.114)", "-0.886", -1 + 0.114)
check(A, "future deceleration q -> (1 + 3w)/2 (best fit 0.114)", "-0.83", (1 + 3 * (-1 + 0.114)) / 2)
um = (1 - np.sqrt(1 - 4 * 0.114)) / 2           # (R_-/R_H)^2
check(A, "quadratic reading: T reaches R_- at a = (Om / (R_-/R_H)^2)^(1/3)", "1.33", (0.31 / um) ** (1 / 3))

# trapping bounds of the three depth readings at the MCMC posterior (a* = 0.349, Om = 0.3088; Sec. 6.1)
T = "A. Trapping bounds (Sec. 6.1)"
om_p, a_p = 0.3088, 0.349
dsc = np.sqrt(1 - 4 * a_p ** 2); up_p, um_p = (1 + dsc) / 2, (1 - dsc) / 2      # (R_+/R_H)^2, (R_-/R_H)^2
check(T, "R_-/R_H at a* = 0.349", "0.377", np.sqrt(um_p))
check(T, "R_+/R_H at a* = 0.349", "0.926", np.sqrt(up_p))
check(T, "linear reading: bound a* <= Om sqrt(1 - Om^2)", "0.294", om_p * np.sqrt(1 - om_p ** 2))
check(T, "R_+-normalised reading: bound a* <= sqrt(Om)/(1 + Om)", "0.425", np.sqrt(om_p) / (1 + om_p))
check(T, "quadratic reading: bound a* <= sqrt(Om (1 - Om))", "0.462", np.sqrt(om_p * (1 - om_p)))
check(T, "linear reading: T0/R_H = Om", "0.309", om_p)
check(T, "quadratic reading: T0/R_H = sqrt(Om)", "0.556", np.sqrt(om_p))
check(T, "R_+-normalised reading: T0/R_H = sqrt(Om) R_+/R_H", "0.515", np.sqrt(om_p * up_p))
check(T, "linear reading: z(R_+) = (R_+/(R_H Om))^(1/3) - 1", "0.442", (np.sqrt(up_p) / om_p) ** (1 / 3) - 1)
check(T, "quadratic reading: z(R_+) = (R_+^2/(R_H^2 Om))^(1/3) - 1", "0.406", (up_p / om_p) ** (1 / 3) - 1)
check(T, "linear and quadratic readings: z(R_H) = Om^(-1/3) - 1", "0.479", om_p ** (-1 / 3) - 1)
check(T, "R_+-normalised reading: z(R_H) = (1/(R_+^2 Om))^(1/3) - 1", "0.557", (1 / (up_p * om_p)) ** (1 / 3) - 1)
check(T, "v1 lock -3/(1 - Om) at the MCMC mean Om = 0.3088", "-4.34", -3 / (1 - 0.3088))

# ---------------------------------------------------------------- B. full-Planck minima (Sec. 5.3)
B = "B. Full-Planck fits, CLASS (Sec. 5.3)"
C1, C2 = "planck_runs/class", "planck_runs/class_v2"
lcdm = {sn: chi2(f"{C1}/{sn}_lcdm.minimum.txt") for sn in ("desdovekie", "pantheonplus", "union3")}
lcdm["none"] = chi2(f"{C2}/none_lcdm.minimum.txt")
path = lambda sn, m: f"{C2}/none_{m}.minimum.txt" if sn == "none" else f"{C1}/{sn}_{m}.minimum.txt"
table = {"desdovekie": ("2663.02", "+11.62", "+12.47", "0.114"), "pantheonplus": ("2433.97", "+9.51", "+10.83", "0.115"),
         "union3": ("1056.33", "+10.30", "+11.75", "0.115"), "none": ("1027.25", "+5.81", "+7.18", "0.119")}
for sn, (pl, plin, pdep, ps) in table.items():
    check(B, f"{sn:12s} LCDM chi2", pl, lcdm[sn], "{:.2f}")
    check(B, f"{sn:12s} v1 linear law, Delta chi2 vs LCDM", plin, lcdm[sn] - chi2(path(sn, "vortex")), "{:+.2f}")
    check(B, f"{sn:12s} v2 depth law, Delta chi2 vs LCDM", pdep, lcdm[sn] - chi2(path(sn, "vtx")), "{:+.2f}")
    check(B, f"{sn:12s} depth-law best-fit a*^2", ps, minimum(path(sn, "vtx"))["vtx_s"], "{:.4f}")
# as a reader computes them from the rounded table entries
gains = [round(lcdm[sn] - chi2(path(sn, "vtx")), 2) - round(lcdm[sn] - chi2(path(sn, "vortex")), 2) for sn in table]
check(B, "smallest gain of the depth law over the linear law", "0.85", min(gains), "{:+.3f}")
check(B, "largest gain of the depth law over the linear law", "1.45", max(gains), "{:+.3f}")
check(B, "gain of the depth law over the linear law without SNe", "1.37", gains[3], "{:+.3f}")
omk = minimum(f"{C2}/desdovekie_vtx_omk.minimum.txt")
check(B, "depth law + free Omega_k (Dovekie): Omega_k", "0.00007", omk["Omega_k"], "{:+.5f}")
check(B, "depth law + free Omega_k: change in chi2", "0.3", chi2(path("desdovekie", "vtx")) - omk["chi2"], "{:.2f}")
V1 = "B. v1 CAMB cross-check (Sec. 5.3)"
for sn, p in [("desdovekie", "11.52"), ("pantheonplus", "9.71"), ("union3", "10.38"), ("none", "6.01")]:
    d = chi2(f"planck_runs/{sn}_lcdm.minimum.txt") - chi2(f"planck_runs/{sn}_vortex.minimum.txt")
    check(V1, f"{sn:12s} v1 linear law with CAMB, Delta chi2", p, d, "{:+.2f}")

# ---------------------------------------------------------------- C. free-k profiles (Sec. 5.5)
C = "C. Free-k profiles (Sec. 5.5)"
K = [0.85, 0.95, 1.00, 1.08, 1.16, 1.30, 1.45, 1.60]
expect = {"desdovekie": ("1.30", "+13.59", "1.11", "1.1", "1.1"),
          "pantheonplus": ("1.30", "+11.95", "1.07", "1.0", "1.1"),
          "union3": ("1.45", "+15.11", "3.36", "1.8", "3.4")}
for sn, (pk, pd, p1, psig, pgain) in expect.items():
    c = np.array([chi2(f"{C2}/{sn}_vtxk_k{k:.2f}.minimum.txt") for k in K])
    c[K.index(1.00)] = min(c[K.index(1.00)], chi2(f"{C1}/{sn}_vtx.minimum.txt"))   # the locked fit is also k = 1
    i = int(np.argmin(c)); d1 = c[K.index(1.00)] - c.min()
    check(C, f"{sn:12s} profile minimum at k", pk, K[i], "{:.2f}")
    check(C, f"{sn:12s} free-k Delta chi2 vs LCDM at the profile minimum", pd, lcdm[sn] - c.min(), "{:+.2f}")
    check(C, f"{sn:12s} Delta chi2(k = 1) above the minimum", p1, d1, "{:.3f}")
    check(C, f"{sn:12s} k = 1 tension, sqrt(Delta chi2) in sigma", psig, np.sqrt(d1), "{:.2f}")
    check(C, f"{sn:12s} chi2 gained by freeing k", pgain, chi2(f"{C1}/{sn}_vtx.minimum.txt") - c.min(), "{:.2f}")
    if sn == "desdovekie":
        for k, p in zip(K, ["3.09", "1.88", "1.11", "0.49", "0.38", "0.00", "1.01", "1.04"]):
            check(C, f"desdovekie   profile Delta chi2 at k = {k:.2f}", p, c[K.index(k)] - c.min(), "{:.3f}")
nk = minimum(f"{C2}/none_vtxk.minimum.txt")
check(C, "no SNe: single free-k run, Delta chi2 vs LCDM", "+7.35", lcdm["none"] - nk["chi2"], "{:+.2f}")
check(C, "no SNe: single free-k run, k", "1.16", nk["vtx_k"], "{:.3f}")
for sn, pd, pk in [("desdovekie", "+12.78", "1.16"), ("pantheonplus", "+11.38", "1.17"), ("union3", "+13.04", "1.16")]:
    f = minimum(f"{C1}/{sn}_vtxk.minimum.txt")
    check(C, f"{sn:12s} single BOBYQA free-k run (stops early): Delta chi2", pd, lcdm[sn] - f["chi2"], "{:+.2f}")
    check(C, f"{sn:12s} single BOBYQA free-k run: k", pk, f["vtx_k"], "{:.3f}")

# ---------------------------------------------------------------- D. evidence (Sec. 5.6)
E = "D. Bayesian evidence (Sec. 5.6)"
lnZ = {}
for f in glob.glob("evidence_runs/*.txt"):
    for line in open(f):
        m = re.match(r"EVIDENCE (\S+) (\S+) lnZ = (\S+)", line)
        if m:
            lnZ[(m[1], m[2])] = float(m[3])
paper_lnB = {"desdovekie": ("+2.38", "+2.26", "-0.13", "+5.01"), "pantheonplus": ("+1.84", "+2.11", "+0.27", "+5.73"),
             "union3": ("+2.13", "+2.79", "+0.66", "+3.41"), "none": ("+0.74", "+1.28", "+0.54", "+3.34")}
for sn, (a, b, c, d) in paper_lnB.items():
    Z = lambda m: lnZ[(sn, m)]
    check(E, f"{sn:12s} ln B linear vs LCDM", a, Z("vortex") - Z("lcdm"), "{:+.3f}")
    check(E, f"{sn:12s} ln B depth vs LCDM", b, Z("depth") - Z("lcdm"), "{:+.3f}")
    check(E, f"{sn:12s} ln B depth vs linear", c, Z("depth") - Z("vortex"), "{:+.3f}")
    check(E, f"{sn:12s} ln B depth vs w0waCDM", d, Z("depth") - Z("w0wa"), "{:+.3f}")

# ---------------------------------------------------------------- E. MCMC posterior (Sec. 5.4)
if not QUICK:
    M = "E. Depth-law MCMC (Sec. 5.4)"
    import vortex_ratio_derivation as deriv     # distance-matched CPL projection (no data needed)
    files = sorted(glob.glob("planck_runs/mcmc_vtx/desdovekie_vtx_c*.1.txt*"))
    names = gzip.open(files[0], "rt").readline().lstrip("#").split() if files[0].endswith(".gz") \
        else open(files[0]).readline().lstrip("#").split()
    raw = [np.loadtxt(f) for f in files]
    check(M, "number of chains", "6", len(raw), "{:d}")
    check(M, "accepted samples in total", "156800", sum(len(x) for x in raw), "{:d}")
    stops = [float(open(f).read().split("\n")[-2].split()[3]) for f in sorted(glob.glob("planck_runs/mcmc_vtx/*.progress"))]
    check(M, "largest per-chain R-1 at stop (rule: < 0.02)", "0.020", max(stops), "{:.4f}")
    check(M, "smallest per-chain R-1 at stop", "0.015", min(stops), "{:.4f}")
    ch = [x[int(0.3 * len(x)):] for x in raw]                   # 30% burn-in
    ix = {n: i for i, n in enumerate(names)}
    rm1 = []
    for p in ("vtx_s", "astar", "Omega_m", "H0", "sigma8", "S8", "omega_b", "omega_cdm", "n_s", "logA", "tau_reio"):
        mu = np.array([np.average(c[:, ix[p]], weights=c[:, 0]) for c in ch])
        var = np.array([np.average((c[:, ix[p]] - m) ** 2, weights=c[:, 0]) for c, m in zip(ch, mu)])
        rm1.append(mu.var(ddof=1) / var.mean())
    check(M, "largest between-chain R-1 over all parameters (paper: <= 0.004)", "0.004", max(rm1), "{:.4f}")
    X = np.vstack(ch); w = X[:, 0]

    def q(v, qs):
        o = np.argsort(v); c = np.cumsum(w[o]); c /= c[-1]
        return np.interp(qs, c, v[o])

    def mean_pm(v):
        lo, hi = q(v, [0.16, 0.84]); return np.average(v, weights=w), (hi - lo) / 2

    s, om = X[:, ix["vtx_s"]], X[:, ix["Omega_m"]]; a = np.sqrt(s)
    check(M, "a* mean", "0.349", np.average(a, weights=w))
    for qq, p in zip([0.16, 0.84, 0.025, 0.975], ["0.280", "0.418", "0.21", "0.48"]):
        check(M, f"a* quantile {qq}", p, q(a, qq))
    check(M, "a*^2 mean", "0.127", np.average(s, weights=w))
    check(M, "a*^2 quantile 0.16", "0.079", q(s, 0.16))
    check(M, "a*^2 quantile 0.84", "0.175", q(s, 0.84))
    for p, pm, pe in [("Omega_m", "0.3088", "0.0042"), ("H0", "68.05", "0.31"), ("sigma8", "0.820", "0.006"), ("S8", "0.832", "0.009")]:
        m_, e_ = mean_pm(X[:, ix[p]])
        check(M, f"{p} mean", pm, m_); check(M, f"{p} 68% half-width", pe, e_)
    check(M, "P(LCDM-like: a*^2 < 0.01)", "0.0004", np.average(s < 0.01, weights=w), "{:.5f}")
    check(M, "P(a* > 0.5), percent", "1.2", 100 * np.average(a > 0.5, weights=w), "{:.2f}")
    for lab, bound, p in [("linear", om * np.sqrt(1 - om ** 2), "0.20"), ("R_+-normalised", np.sqrt(om) / (1 + om), "0.86"),
                          ("quadratic", np.sqrt(om * (1 - om)), "0.95")]:
        check(M, f"P(a* inside the {lab} bound), each sample with its own Om", p, np.average(a <= bound, weights=w))
    zc = om ** (-1 / 3) - 1
    check(M, "z_cross mean", "0.480", np.average(zc, weights=w))
    check(M, "z_cross quantile 0.16", "0.473", q(zc, 0.16)); check(M, "z_cross quantile 0.84", "0.486", q(zc, 0.84))
    m_, e_ = mean_pm(w_depth(0, s, om)); check(M, "w(0) mean", "-0.912", m_); check(M, "w(0) 68% half-width", "0.033", e_)
    w15 = w_depth(1.5, s, om)
    check(M, "w(1.5) mean", "-1.49", np.average(w15, weights=w))
    check(M, "w(1.5) quantile 0.16", "-1.68", q(w15, 0.16)); check(M, "w(1.5) quantile 0.84", "-1.30", q(w15, 0.84))
    sel = np.random.default_rng(1).choice(len(X), size=1500, p=w / w.sum())
    proj = np.array([deriv.distance_matched_cpl("matter", om[k], s[k]) for k in sel])
    r = proj[:, 1] / (1 + proj[:, 0])
    for v, label, pm, pe in [(proj[:, 0], "projected CPL w0", "-0.83", "0.06"), (proj[:, 1], "projected CPL wa", "-0.71", "0.23"),
                             (r, "projected ratio r = wa/(1+w0)", "-4.19", "0.04")]:
        lo, hi = np.quantile(v, [0.16, 0.84])
        check(M, f"{label} mean", pm, v.mean()); check(M, f"{label} 68% half-width", pe, (hi - lo) / 2)

    # full parameter table and prior check (Sec. 5.4, v2.1)
    P = "I. Full parameter table and prior check (Sec. 5.4)"
    lc = minimum("planck_runs/class/desdovekie_lcdm.minimum.txt")
    lc["S8"] = lc["sigma8"] * np.sqrt(lc["Omega_m"] / 0.3)
    for p, pm, ps, plc, psh in [("omega_b", "0.02235", "0.00013", "0.02244", "-0.7"), ("omega_cdm", "0.1200", "0.0008", "0.1186", "+1.8"),
                                ("n_s", "0.9647", "0.0034", "0.9679", "-0.9"), ("logA", "3.038", "0.014", "3.044", "-0.4"),
                                ("tau_reio", "0.0515", "0.0069", "0.0553", "-0.5"), ("H0", "68.05", "0.31", "67.98", "+0.2"),
                                ("Omega_m", "0.3088", "0.0042", "0.3066", "+0.5"), ("sigma8", "0.820", "0.006", "0.807", "+2.2"),
                                ("S8", "0.832", "0.009", "0.816", "+1.7"), ("rs_drag", "147.11", "0.20", "147.39", "-1.3")]:
        m_, sd = mean_pm(X[:, ix[p]])                          # mean and 68% half-width, as in the main MCMC table
        check(P, f"{p}: posterior mean", pm, m_); check(P, f"{p}: 68% half-width", ps, sd)
        check(P, f"{p}: LCDM best fit", plc, lc[p]); check(P, f"{p}: shift in half-widths", psh, (m_ - lc[p]) / sd, "{:+.2f}")
    corr = lambda u, v: np.average((u - np.average(u, weights=w)) * (v - np.average(v, weights=w)), weights=w) / \
        np.sqrt(np.average((u - np.average(u, weights=w)) ** 2, weights=w) * np.average((v - np.average(v, weights=w)) ** 2, weights=w))
    for p, pc in [("omega_cdm", "+0.58"), ("Omega_m", "+0.57"), ("H0", "-0.53"), ("S8", "+0.50")]:
        check(P, f"corr(a*, {p})", pc, corr(a, X[:, ix[p]]), "{:+.3f}")
    wa_ = np.where(a <= 0.5, w / np.maximum(a, 1e-6), 0.0)
    oa = np.argsort(a); ca = np.cumsum(wa_[oa]) / wa_.sum()
    check(P, "flat-a* prior: a* mean", "0.332", np.average(a, weights=wa_))
    for qq, p in zip([0.16, 0.84, 0.025, 0.975], ["0.262", "0.404", "0.18", "0.46"]):
        check(P, f"flat-a* prior: a* quantile {qq}", p, np.interp(qq, ca, a[oa]))
    check(P, "flat-a* prior: P(a*^2 < 0.01), percent", "0.18", 100 * np.average(s < 0.01, weights=wa_), "{:.3f}")
    check(P, "flat-a* prior: P(a* <= 0.462), percent", "97", 100 * np.average(a <= 0.462, weights=wa_), "{:.2f}")
    for p in ("Omega_m", "H0", "S8"):
        v = X[:, ix[p]]; m0 = np.average(v, weights=w); sd = np.sqrt(np.average((v - m0) ** 2, weights=w))
        shift = abs(np.average(v, weights=wa_) - m0) / sd
        results.append((P, f"flat-a* prior: |shift of {p}| < 0.2 sd", "< 0.2", f"{shift:.3f}", shift < 0.2))

    # DESI DR2 Results IV comparison (Sec. 5.4)
    D = "F. DESI DR2 Results IV comparison (Sec. 5.4)"
    rho = float(re.search(r"rho\(w0,wa\) = (\S+)", open("planck_runs/desi_w0wa_corr.txt").read())[1])
    check(D, "w0-wa correlation of the matched w0waCDM fit", "-0.90", rho, "{:.3f}")
    dx, dy = (proj[:, 0].mean() + 0.821) / 0.054, (proj[:, 1].mean() + 0.65) / 0.20
    check(D, "w0 offset from DESI, in DESI sigma", "-0.19", dx, "{:+.3f}")
    check(D, "wa offset from DESI, in DESI sigma", "-0.28", dy, "{:+.3f}")
    d2 = lambda rr: (dx * dx + dy * dy - 2 * rr * dx * dy) / (1 - rr * rr)
    check(D, "2D Delta chi2 from the DESI best fit (68% contour: 2.30)", "1.1", d2(rho), "{:.3f}")
    rr = np.linspace(-0.90, -0.99, 9001); thr = rr[np.argmax(d2(rr) > 2.30)]
    check(D, "correlation at which the point would leave the 68% contour", "-0.95", thr, "{:.3f}")

# ---------------------------------------------------------------- G. compressed fits (Sec. 5.2)
G = "G. Compressed fits: Pantheon+ + DESI DR2 + R_CMB (Sec. 5.2)"
rows = {}
for line in open("planck_runs/variant2_bounded.txt"):
    cols = [c.strip() for c in line.split("|")]
    if len(cols) == 11 and cols[1].isdigit():
        rows[cols[0]] = cols
for key, label, pchi, pzc, pw0 in [("Flat LCDM", "LCDM chi2", "1401.35", None, "-1.000"),
                                   ("w0waCDM (CPL, 2 free)", "w0waCDM", "+5.80", None, "-0.865"),
                                   ("v1 Linear Law (CPL lock)", "v1 linear law", "+5.32", "0.297", "-0.882"),
                                   ("v2 Depth Law (unbounded)", "v2 depth law", "+6.33", "0.473", "-0.930"),
                                   ("Variant 2 (Om_crit = 0.50)", "Variant 2, Om_crit = 0.50", "+5.58", "0.319", "-0.898"),
                                   ("Variant 2 (Om_crit = 0.60)", "Variant 2, Om_crit = 0.60", "+5.20", "0.516", "-0.886"),
                                   ("Variant 2 (free Om_c = 0.538)", "Variant 2, free Om_crit", "+6.15", "0.391", "-0.879")]:
    c = rows[key]
    if key == "Flat LCDM":
        check(G, label, pchi, float(c[2]), "{:.2f}")
    else:
        check(G, f"{label}: Delta chi2 vs LCDM", pchi, float(c[3]), "{:+.2f}")
    if pzc:
        check(G, f"{label}: z_cross", pzc, float(c[7]), "{:.3f}")
    check(G, f"{label}: w(0)", pw0, float(c[8]), "{:.3f}")

# ---------------------------------------------------------------- H. DESI per-bin breakdown (Sec. 5.3)
H = "H. DESI DR2 per-bin breakdown, DES-Dovekie (Sec. 5.3)"
txt = open("planck_runs/bao_bins_desdovekie.txt").read().splitlines()
bao = [l for l in txt if l.strip().startswith("bao.desi_dr2")][0].split("|")
check(H, "DESI chi2, depth - linear (Cobaya likelihood)", "-1.03", float(bao[6]), "{:+.2f}")
start = next(i for i, l in enumerate(txt) if l.startswith("DESI DR2 per bin"))
bins = [l.split("|") for l in txt[start + 2:start + 9]]
for b, paper in zip(bins, ["-0.08", "-0.11", "-1.96", "+0.10", "-0.33", "+0.16", "+1.20"]):
    check(H, f"z = {b[0].split()[0]}: depth - linear", paper, float(b[4]), "{:+.2f}")
per_bin = np.array([[float(c.split("(")[0]) for c in b[1:4]] for b in bins]).sum(axis=0)
cobaya = np.array([float(c) for c in bao[1:4]])
check(H, "sum of bins minus Cobaya DESI chi2, max |difference| over 3 models", "0.0", np.max(np.abs(per_bin - cobaya)), "{:.3f}")

# ---------------------------------------------------------------- J. one-parameter models (Sec. 5.3, Table oneparam)
J = "J. Constant w and thawing vs the depth law (Sec. 5.3)"
fp = lambda sn, m: f"{C1}/{sn}_{m}.minimum.txt"
for sn, pw, pt in [("desdovekie", "+1.46", "+4.35"), ("pantheonplus", "+1.19", "+3.20"), ("union3", "+0.63", "+4.01")]:
    check(J, f"{sn:12s} full Planck: constant w, Delta chi2 vs LCDM", pw, lcdm[sn] - chi2(fp(sn, "wcdm")), "{:+.2f}")
    check(J, f"{sn:12s} full Planck: thawing, Delta chi2 vs LCDM", pt, lcdm[sn] - chi2(fp(sn, "thaw")), "{:+.2f}")
nw, nt = minimum(fp("none", "wcdm")), minimum(fp("none", "thaw"))
check(J, "no SNe: constant-w fit stops above the LCDM minimum by", "0.67", nw["chi2"] - lcdm["none"], "{:.3f}")
check(J, "no SNe: thawing fit stops above the LCDM minimum by", "0.34", nt["chi2"] - lcdm["none"], "{:.3f}")
check(J, "no SNe: constant-w best fit w", "-0.996", nw["w0_fld"], "{:.4f}")
check(J, "no SNe: thawing best fit w0", "-0.976", nt["w0_fld"], "{:.4f}")
gw = [lcdm[sn] - chi2(fp(sn, "wcdm")) for sn in ("desdovekie", "pantheonplus", "union3")]
gt = [lcdm[sn] - chi2(fp(sn, "thaw")) for sn in ("desdovekie", "pantheonplus", "union3")]
check(J, "constant w with SNe: smallest gain (text +0.6 to +1.5)", "0.6", min(gw), "{:.2f}")
check(J, "constant w with SNe: largest gain", "1.5", max(gw), "{:.2f}")
check(J, "thawing with SNe: smallest gain (text +3.2 to +4.3)", "3.2", min(gt), "{:.2f}")
check(J, "thawing with SNe: largest gain", "4.3", max(gt), "{:.2f}")
cmb = lambda sn, m: minimum(fp(sn, m))["chi2__CMB"] - minimum(fp(sn, "lcdm"))["chi2__CMB"]
for m, lo, hi in [("wcdm", "1.2", "2.1"), ("thaw", "2.4", "4.2")]:
    d = [cmb(sn, m) for sn in ("desdovekie", "pantheonplus", "union3")]
    check(J, f"{m}: Planck chi2 worse than LCDM, smallest", lo, min(d), "{:+.2f}")
    check(J, f"{m}: Planck chi2 worse than LCDM, largest", hi, max(d), "{:+.2f}")
for sn in ("desdovekie", "pantheonplus", "union3"):
    v, l = minimum(fp(sn, "vtx")), minimum(fp(sn, "lcdm"))
    worst = max(v[k] - l[k] for k in ("chi2__BAO", "chi2__SN", "chi2__CMB"))
    check(J, f"{sn:12s} depth law improves DESI, SNe and Planck (1 = all three improve)", "1", float(worst < 0), "{:.0f}")
dd = [lcdm[sn] - chi2(path(sn, "vtx")) - lcdm[sn] + chi2(fp(sn, m))
      for sn in ("desdovekie", "pantheonplus", "union3") for m in ("wcdm", "thaw")] + [lcdm["none"] - chi2(path("none", "vtx"))]
check(J, "depth-law gain beyond constant w / thawing, smallest (text 7--11)", "7", min(dd), "{:.2f}")
check(J, "depth-law gain beyond constant w / thawing, largest", "11", max(dd), "{:.2f}")
nest = open("planck_runs/class/nested_check.txt").read()
for sn in ("none", "desdovekie"):
    blk = nest.split(f"{sn}:")[1].split("\n\n")[0]
    v = {l.split()[0]: float(l.split("chi2 =")[1]) for l in blk.splitlines()[1:4]}
    for m in ("wcdm", "thaw"):
        check(J, f"{sn:12s} {m} at the LCDM best fit with w = -1 minus LCDM (nested check)", "0.000", v[m] - v["lcdm"], "{:+.4f}")
Jc = "J. Compressed one-parameter fits (Sec. 5.3)"
blocks = open("planck_runs/one_param_compressed.txt").read().split("\n\n")
comp = {}
for b in blocks:
    lines = b.strip().splitlines()
    if lines and lines[0] in ("DES-Dovekie", "Pantheon+", "Union3", "No SNe"):
        comp[lines[0]] = {l.split("|")[0].strip(): float(l.split("|")[2]) for l in lines[2:]}
for ds, vals in [("DES-Dovekie", ("+6.82", "+0.58", "+2.24")), ("Pantheon+", ("+5.95", "+0.31", "+1.53")),
                 ("Union3", ("+7.19", "+0.39", "+2.72")), ("No SNe", ("+3.83", "+0.64", "0.00"))]:
    for name, p in zip(("v2 depth law", "wCDM (constant w)", "thawing, wa = -1.58(1+w0)"), vals):
        check(Jc, f"{ds:12s} {name}", p, comp[ds][name], "{:+.2f}")
for ds, p in [("DES-Dovekie", "+7.82"), ("Pantheon+", "+5.50"), ("Union3", "+10.92"), ("No SNe", "+5.73")]:
    check(Jc, f"{ds:12s} w0waCDM (quoted in Sec. 5.6)", p, comp[ds]["w0waCDM (2 params)"], "{:+.2f}")
check(Jc, "combinations where compressed w0waCDM beats the depth law", "3",
      sum(comp[d]["w0waCDM (2 params)"] > comp[d]["v2 depth law"] for d in comp), "{:d}")
Je = "J. Evidence vs constant w, thawing, w0waCDM in two boxes (Sec. 5.6)"
for sn, (pw, pt, ptight) in {"desdovekie": ("+6.47", "+3.20", "+3.04"), "pantheonplus": ("+6.27", "+2.87", "+3.66"),
                             "union3": ("+7.10", "+3.06", "+1.08"), "none": ("+4.71", "+3.05", "+1.89")}.items():
    Z = lambda m: lnZ[(sn, m)]
    check(Je, f"{sn:12s} ln B depth vs constant w", pw, Z("depth") - Z("wcdm"), "{:+.3f}")
    check(Je, f"{sn:12s} ln B depth vs thawing", pt, Z("depth") - Z("thaw"), "{:+.3f}")
    check(Je, f"{sn:12s} ln B depth vs w0waCDM, tight box", ptight, Z("depth") - Z("w0wa_tight"), "{:+.3f}")
sns = ("desdovekie", "pantheonplus", "union3", "none")
lin_t = [lnZ[(sn, "vortex")] - lnZ[(sn, "w0wa_tight")] for sn in sns]
lin_w = [lnZ[(sn, "vortex")] - lnZ[(sn, "w0wa")] for sn in sns]
check(Je, "linear law vs w0waCDM, tight box: smallest", "0.42", min(lin_t), "{:+.3f}")
check(Je, "linear law vs w0waCDM, tight box: largest", "3.40", max(lin_t), "{:+.3f}")
check(Je, "linear law vs w0waCDM, DESI box: smallest", "2.75", min(lin_w), "{:+.3f}")
check(Je, "linear law vs w0waCDM, DESI box: largest", "5.46", max(lin_w), "{:+.3f}")
EV = {}
for f in glob.glob("evidence_runs/*.txt"):
    for line in open(f):
        m = re.match(r"EVIDENCE (\S+) (\S+) lnZ = \S+ .*chi2_min = (\S+)\)", line)
        if m:
            EV[(m[1], m[2])] = float(m[3])
lower = sum(EV[(sn, "w0wa")] < EV[(sn, "depth")] for sn in sns)
check(Je, "combinations where w0waCDM reaches a lower chi2 than the depth law", "3", lower, "{:d}")

# ---------------------------------------------------------------- report
width = max(len(r[1]) for r in results)
section = None
for sec, label, paper, value, ok in results:
    if sec != section:
        print(f"\n{sec}"); section = sec
    print(f"  [{'PASS' if ok else 'FAIL'}] {label:<{width}}  paper {paper:>8}   computed {value}")
n_ok = sum(r[4] for r in results)
print(f"\n{n_ok} of {len(results)} checks pass" + ("" if not QUICK else "  (MCMC section skipped: --quick)"))
sys.exit(0 if n_ok == len(results) else 1)
