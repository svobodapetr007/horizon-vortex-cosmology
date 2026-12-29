"""
Galaxy-ISW of the braided law for the unWISE samples with the MEASURED redshift distributions (research, 28 Dec 2026).

Same Limber calculation as vortex_isw_tg_posterior.py (transfer functions from hi_class braided / CLASS PPF / CLASS LCDM), but
 - windows: b(z) dN/dz from clustering redshifts (xcorr) as primary, spec-z cross-match dN/dz (xmatch) as a check, from the ACT x unWISE
   likelihood archive (Farren et al. 2023; Krolewski et al. 2020); Gaussian stand-ins kept for comparison; Red only as Gaussian;
 - magnification bias added: (5 s - 2) kappa with s = 0.455 / 0.648 / 0.842 (Blue / Green / Red, arXiv:2110.13959).
Conventions: T_dm < 0 for R > 0, so an overdensity has phi + psi < 0 and kappa_l = -(1/2) int dchi k^2 chi^2 (chi_s - chi)/(chi_s chi) (phi+psi).
Usage: python vortex_isw_unwise_measured.py run <part> <nparts> [N=100]    -> planck_runs/mcmc/isw_unwise_meas_<part>.npz
       python vortex_isw_unwise_measured.py report                       -> planck_runs/mcmc/isw_unwise_meas_summary.txt
"""
import os
import sys
import numpy as np

OUTD = "planck_runs/mcmc/"; BETA = float(os.environ.get("BETA", "1.5")); BT = "" if BETA == 1.5 else f"beta{BETA}_"; DN = "unwise_data/dndz/"; ZG = np.linspace(0.01, 3.0, 150); DZ = ZG[1] - ZG[0]; LMAX = 100; ell = np.arange(2, LMAX + 1)
S_MAG = {"Blue": .455, "Green": .648, "Red": .842}; GA = {"Blue": (.6, .25), "Green": (1.1, .35), "Red": (1.5, .45)}


def windows():
    """{name: (sample, clustering window (unnormalised, incl. relative b(z)), number window normalised to 1)}"""
    rd = lambda f: np.interp(ZG, *np.loadtxt(DN + f)[:, :2].T, left=0, right=0); nrm = lambda w: w / (w.sum() * DZ); W = {}
    for s in ("Blue", "Green"):
        bx, dn = rd(f"unWISE_{s.lower()}_xcorr_bdndz.txt"), nrm(rd(f"unWISE_{s.lower()}_xmatch_dndz.txt"))
        W[s + "_xcorr"] = (s, nrm(bx), dn); W[s + "_xmatch"] = (s, dn, dn)
        d = np.loadtxt(DN + f"unWISE_{s.lower()}_delta_bdndz_pcs.dat"); W[s + "_xcorr_mean"] = (s, nrm(nrm(bx) + np.interp(ZG, d[:, 0], d[:, 1], left=0, right=0)), dn)      # + mean Delta(b dN/dz)
    for s, (a, b) in GA.items(): g = nrm(np.exp(-.5 * ((ZG - a) / b) ** 2)); W[s + "_gauss"] = (s, g, g)
    return W


def spectra(cls, ea, p, W, want_tt=False):
    c = cls(); c.set({**ea, "output": "mTk tCl" if want_tt else "mTk", "z_max_pk": 3.05, "P_k_max_1/Mpc": 6.0, **({"l_max_scalars": LMAX} if want_tt else {}), **p}); c.compute()
    h = c.h(); A_s, n_s = c.get_current_derived_parameters(["A_s", "n_s"]).values()
    H = np.array([c.Hubble(z) for z in ZG]); chi = np.array([c.comoving_distance(z) for z in ZG]); tr = [c.get_transfer(z) for z in ZG]
    lnk = np.log(tr[0]["k (h/Mpc)"] * h); Td = np.array([t["d_m"] for t in tr]); Tw = np.array([t["phi"] + t["psi"] for t in tr]); dTw = np.gradient(Tw, ZG, axis=0)
    tt = c.raw_cl(LMAX)["tt"][2:] if want_tt else None; c.struct_cleanup()
    A = lambda n: np.zeros((n, len(ell))); tg, gg, tm = A(len(W)), A(len(W)), A(len(W))
    q = [np.array([np.sum(n[i:] * (1 - chi[i] / chi[i:])) * DZ for i in range(len(ZG))]) for _, _, n in W.values()]        # int_z^inf n (chi_s - chi)/chi_s
    for i in range(len(ZG)):
        k = (ell + .5) / chi[i]; lk = np.log(k); ok = (lk > lnk[0]) & (lk < lnk[-1]); P = np.where(ok, 2 * np.pi ** 2 / k ** 3 * A_s * (k / .05) ** (n_s - 1), 0)
        td, tw, dt = (np.interp(lk, lnk, x[i]) for x in (Td, Tw, dTw)); isw = -H[i] * dt
        for j, (_, wc, _) in enumerate(W.values()):
            tg[j] += wc[i] / chi[i] ** 2 * P * td * isw * DZ; gg[j] += wc[i] ** 2 * H[i] / chi[i] ** 2 * P * td ** 2 * DZ
            tm[j] += -.5 * k ** 2 * chi[i] * q[j][i] / chi[i] ** 2 / H[i] * P * tw * isw * DZ                              # kappa x ISW: dchi = dz/H
    return tg, gg, tm, tt


if sys.argv[1] == "run":
    import classy
    import vortex_hiclass_cobaya as hc
    from vortex_pr4act import build
    part, n = int(sys.argv[2]), int(sys.argv[3]); N = int(sys.argv[4]) if len(sys.argv) > 4 else 100; W = windows()
    ea = {m: dict(build(m)[0]["theory"]["classy"]["extra_args"]) for m in ("ratbraid", "ratppf", "lcdm")}; ea["ratbraid"]["braid_c"] = "dynamic"; ea["ratppf"]["vtx_form"] = 1
    for e in ea.values(): e.pop("non_linear", None); e.pop("P_k_max_1/Mpc", None)
    b = {l.split()[0]: float(l.split()[1]) for l in open("planck_runs/pr4act/polish_lcdm.txt") if l[0] != "#"}
    ref = spectra(classy.Class, ea["lcdm"], {"A_s": 1e-10 * np.exp(b["logA"]), **{k: b[k] for k in ("n_s", "omega_b", "omega_cdm", "tau_reio", "H0")}}, W, True)
    out = {"names": np.array(list(W)), "ref_tg": ref[0], "ref_gg": ref[1], "ref_tm": ref[2], "tt": ref[3]}; R = {k: [] for k in ("a2", "row", "br_tg", "br_gg", "br_tm", "pp_tg", "pp_gg", "pp_tm")}
    f = OUTD + "ratbraid_final_samples.txt"; nm = open(f).readline().lstrip("# ").split(); S = np.loadtxt(f); c = {x: i for i, x in enumerate(nm)}
    idx = np.random.default_rng(77).choice(len(S), N, p=S[:, 0] / S[:, 0].sum())
    if os.environ.get("ROWS"): idx = np.loadtxt(os.environ["ROWS"], dtype=int); BT += "low_"
    for r in idx[part::n]:
        s = S[r, c["vtx_s"]]; p = {"A_s": 1e-10 * np.exp(S[r, c["logA"]]), **{k: S[r, c[k]] for k in ("n_s", "omega_b", "omega_cdm", "tau_reio")}, "100*theta_s": S[r, c["theta_s_100"]], "vtx_s": s}
        x = spectra(hc.shim.Class, ea["ratbraid"], dict(p, braid_c=BETA * 6 * s / (6 * s + 2.5)), W); y = spectra(classy.Class, ea["ratppf"], p, W) if BETA == 1.5 else (np.zeros(1),) * 3      # PPF only once
        for k, v in zip(R, (s, r, *x[:3], *y[:3])): R[k].append(v)
        np.savez(OUTD + f"isw_unwise_meas_{BT}{part}.npz", **out, **{k: np.array(v) for k, v in R.items()})
    print("done", part)
else:
    P = [np.load(OUTD + f"isw_unwise_meas_{i}.npz") for i in range(4)]; r0 = P[0]; nm = list(r0["names"]); D = {k: np.concatenate([p[k] for p in P]) for k in ("a2", "br_tg", "br_gg", "br_tm", "pp_tg", "pp_gg", "pp_tm")}
    LR = {"Blue": 7, "Green": 20, "Red": 20}; BIAS = {"Blue": 1.50, "Green": 2.23, "Red": 3.19}    # multipole cuts and b_eff of arXiv:2110.13959
    DATA = {"Blue": (.73, .34), "Green": (1.00, .39), "Red": (1.14, .52)}; RHO = .40    # rho reproduces the published combined +-0.30
    out = []; pr = lambda *a: out.append(" ".join(map(str, a)))

    def A(m, w, mag, lmin=None):
        """ISW amplitude relative to LCDM, bias refitted to the sample's own auto-spectrum, one value per draw."""
        j = nm.index(w); s = w.split("_")[0]; L = ell >= (lmin or LR[s]); W = ((2 * ell + 1) / (r0["tt"] * r0["ref_gg"][j]))[L]; b, g = BIAS[s], mag * (5 * S_MAG[s] - 2)
        G0 = r0["ref_gg"][j][L]; G = D[m + "_gg"][:, j][:, L]; bn = np.sqrt((W * G0 * G0).sum() / (W * G * G0).sum(1))[:, None]
        T0 = b * r0["ref_tg"][j][L] + g * r0["ref_tm"][j][L]; T = b * bn * D[m + "_tg"][:, j][:, L] + g * D[m + "_tm"][:, j][:, L]
        return (W * T * T0).sum(1) / (W * T0 ** 2).sum()

    f = lambda x: f"{x.mean():.3f} ({np.percentile(x, 16):.3f}-{np.percentile(x, 84):.3f})"
    pr(f"{len(D['a2'])} draws of the braided chain, beta = 1.5, a*^2 mean {D['a2'].mean():.3f}")
    pr("check, Gaussian windows without magnification (Dec 7: 0.800 / 0.578 / 0.446):", " / ".join(f"{A('br', s + '_gauss', 0, 2).mean():.3f}" for s in BIAS))
    for w in nm:
        j = nm.index(w); s = w.split("_")[0]; W = (2 * ell + 1) / (r0["tt"] * r0["ref_gg"][j]); W = W * (ell >= LR[s]); fr = (5 * S_MAG[s] - 2) * (W * r0["ref_tm"][j] * r0["ref_tg"][j]).sum() / (BIAS[s] * (W * r0["ref_tg"][j] ** 2).sum())
        pr(f"  {w:17s} magnification / clustering term in LCDM {fr:+.3f} | A braided/LCDM {f(A('br', w, 1))}   without magnification {A('br', w, 0).mean():.3f}   l=2-100 {A('br', w, 1, 2).mean():.3f} | A PPF/LCDM {f(A('pp', w, 1))}")
    pr("\nchi2 against arXiv:2110.13959 Table 2 (Blue 0.73+-0.34, Green 1.00+-0.39, Red 1.14+-0.52), common correlation rho")

    def score(tag, wins, rho=RHO, mag=1, lmin=None):
        d = np.array([DATA[w.split("_")[0]] for w in wins]); C = np.outer(d[:, 1], d[:, 1]) * ((1 - rho) * np.eye(len(d)) + rho); I = np.linalg.inv(C); c = lambda a: np.einsum("...i,ij,...j", a - d[:, 0], I, a - d[:, 0])
        l = c(np.ones(len(d))); r = [f"{tag:46s} rho {rho:.1f}  LCDM {l:.2f}"]
        for m, t in (("pp", "PPF"), ("br", "braided")):
            a = np.array([A(m, w, mag, lmin) for w in wins]).T; x = c(a) - l; w_ = np.exp(-x / 2); r.append(f"{t}: dchi2(mean A) {c(a.mean(0)) - l:+.2f}, dlnB {np.log(w_.mean()):+.2f}, a*^2 {np.average(D['a2'], weights=w_):.3f}")
        pr("  " + "   ".join(r))
    B = ["Blue_xcorr", "Green_xcorr"]
    score("PRIMARY Blue + Green, measured b dN/dz", B); score("  same, no magnification", B, mag=0); score("  same, l = 2-100 for both", B, lmin=2)
    for rho in (0, .6): score("  same, other correlation", B, rho)
    score("  measured + mean correction", ["Blue_xcorr_mean", "Green_xcorr_mean"]); score("  cross-match dN/dz, no bias evolution", ["Blue_xmatch", "Green_xmatch"]); score("  Gaussian Blue + Green", ["Blue_gauss", "Green_gauss"])
    score("SENSITIVITY Blue + Green + Gaussian Red", B + ["Red_gauss"]); score("  same", B + ["Red_gauss"], 0); score("  all Gaussian, no magnification, diagonal (old)", ["Blue_gauss", "Green_gauss", "Red_gauss"], 0, 0, 2)
    print("\n".join(out)); open(OUTD + "isw_unwise_meas_summary.txt", "w").write("\n".join(out) + "\n")
