"""
Galaxy-ISW (temperature x galaxy number counts) over the Chain 2 posterior (research, 7 Dec 2026).

CLASS/hi_class switch off C_l^{Td} internally (source/harmonic.c: has_td forced FALSE), so it is computed here in the
Limber approximation from the codes' own linear transfer functions (synchronous-gauge delta_m, gauge-invariant
Bardeen phi, psi; full hi_class perturbations, no quasi-static assumption):

    C_l^{Tg} = int dz  W(z) b / chi^2  P_R(k)  T_dm(k,z)  [ -H(z) d/dz (T_phi + T_psi)(k,z) ],   k = (l+1/2)/chi(z)
    C_l^{gg} = int dz  W(z)^2 b^2 H(z) / chi^2  P_R(k) T_dm(k,z)^2
    P_R(k) = 2 pi^2 / k^3  A_s (k/0.05)^(n_s-1)

(ISW dT/T = int (phi'+psi') deta, d/deta = -H d/dz; CLASS sign convention T_dm < 0 for R > 0, so decaying potentials
give C^Tg > 0.) Limber is crude at l < 10; amplitude ratios between models are what is reported.

Galaxy windows (Gaussian dN/dz, b = 1; bias cancels in ratios): z = 0.1 (2MASS-like), 0.3 (WISE-like),
0.5 (SDSS-LRG-like), 0.7 (DESI-LRG-like), 1.0 broad (NVSS/quasar-like).

Per draw (same seed-77 draws as vortex_isw_posterior.py): hi_class braided (dynamic c) vs CLASS PPF (same params,
unbraided); reference CLASS LCDM at the polish_lcdm best fit. Template amplitudes over l = 2-100 (and 10-100) with
w_l = (2l+1) / (C_l^TT C_l^gg) (reference spectra, no shot noise):
    A_raw   = C^Tg / C^Tg_ref at fixed bias
    A_bnorm = A_raw * sqrt(C^gg_ref / C^gg)  -- what a survey reports when b is fit from its own auto-spectrum under
              a LCDM fiducial (braiding's growth boost is then absorbed into a lower inferred b).
Usage: python vortex_isw_tg_posterior.py <part> <nparts> [N=100] [ratbraid|ratppf] [std|unwise]
Output: planck_runs/mcmc/isw_tg_ratbraid_<part>.txt (ratbraid std) or isw_tg_<model>_<bins>_<part>.txt.
ratppf = Chain 1 (unbraided rational law, CLASS PPF) draws: background-only effect incl. its posterior shift.
"""
import sys

import numpy as np
import classy

import vortex_hiclass_cobaya as hc
from vortex_pr4act import build

part, nparts = int(sys.argv[1]), int(sys.argv[2]); N = int(sys.argv[3]) if len(sys.argv) > 3 else 100
LMAX = 100
MODEL = sys.argv[4] if len(sys.argv) > 4 else "ratbraid"; BTAG = sys.argv[5] if len(sys.argv) > 5 else "std"
# "unwise": crude Gaussian stand-ins for unWISE Blue / Green / Red (Krolewski & Ferraro), not their measured dN/dz
import os
CFAC = float(os.environ.get("BRAID_CFAC", "1.5"))   # braid c = CFAC * c_min(a*^2), c_min = 6a*^2/(6a*^2+2.5); chain used 1.5
BINS = {"std": [(0.1, 0.05), (0.3, 0.1), (0.5, 0.1), (0.7, 0.12), (1.0, 0.3)],
        "unwise": [(0.6, 0.25), (1.1, 0.35), (1.5, 0.45)]}[BTAG]
ZG = np.linspace(0.01, 3.0, 120)
OUT = {"output": "mTk", "z_max_pk": 3.05, "P_k_max_1/Mpc": 6.0}
ea_hi = dict(build("ratbraid")[0]["theory"]["classy"]["extra_args"], braid_c="dynamic")
ea_cl = dict(build("ratppf")[0]["theory"]["classy"]["extra_args"], vtx_form=1)
ea_lc = dict(build("lcdm")[0]["theory"]["classy"]["extra_args"])
for e in (ea_hi, ea_cl, ea_lc):
    for k in ("non_linear", "P_k_max_1/Mpc"):
        e.pop(k, None)
ell = np.arange(2, LMAX + 1)


def tg_spectra(cls, ea, p, want_tt=False):
    c = cls(); c.set({**ea, **OUT, **p, **({"output": "mTk tCl", "l_max_scalars": LMAX} if want_tt else {})}); c.compute()
    h = c.h(); A_s, n_s = c.get_current_derived_parameters(["A_s", "n_s"]).values()
    Hz = np.array([c.Hubble(z) for z in ZG]); chi = np.array([c.comoving_distance(z) for z in ZG])
    tr = [c.get_transfer(z) for z in ZG]
    lnk = np.log(tr[0]["k (h/Mpc)"] * h)
    Td = np.array([t["d_m"] for t in tr]); TW = np.array([t["phi"] + t["psi"] for t in tr])
    dTW = np.gradient(TW, ZG, axis=0)
    tt = c.raw_cl(LMAX)["tt"][2:] if want_tt else None
    c.struct_cleanup()
    tg = np.zeros((len(BINS), len(ell))); gg = np.zeros_like(tg)
    for iz, z in enumerate(ZG):
        k = (ell + 0.5) / chi[iz]; ok = (np.log(k) > lnk[0]) & (np.log(k) < lnk[-1])
        PR = 2 * np.pi ** 2 / k ** 3 * A_s * (k / 0.05) ** (n_s - 1)
        td = np.interp(np.log(k), lnk, Td[iz]); dtw = np.interp(np.log(k), lnk, dTW[iz])
        for ib, (zm, sz) in enumerate(BINS):
            W = np.exp(-0.5 * ((z - zm) / sz) ** 2)
            tg[ib] += np.where(ok, W / chi[iz] ** 2 * PR * td * (-Hz[iz] * dtw), 0)
            gg[ib] += np.where(ok, W ** 2 * Hz[iz] / chi[iz] ** 2 * PR * td ** 2, 0)
    dz = ZG[1] - ZG[0]
    norm = np.array([np.sum(np.exp(-0.5 * ((ZG - zm) / sz) ** 2)) * dz for zm, sz in BINS])[:, None]
    return tg * dz / norm, gg * dz / norm ** 2, tt


b = {}
for line in open("planck_runs/pr4act/polish_lcdm.txt"):
    if not line.startswith("#"):
        k, v = line.split(); b[k] = float(v)
ref_p = {"A_s": 1e-10 * np.exp(b["logA"]), "n_s": b["n_s"], "omega_b": b["omega_b"], "omega_cdm": b["omega_cdm"],
         "tau_reio": b["tau_reio"], "H0": b["H0"]}
tg_ref, gg_ref, tt_ref = tg_spectra(classy.Class, ea_lc, ref_p, want_tt=True)
W = (2 * ell + 1) / (tt_ref[None, :] * gg_ref)
lo10 = ell >= 10


def amp(x, ref, mask=slice(None)):
    return np.sum((W * x * ref)[:, mask], axis=1) / np.sum((W * ref ** 2)[:, mask], axis=1)


SFILE = f"planck_runs/mcmc/{MODEL}_final_samples.txt"
names = open(SFILE).readline().lstrip("# ").split()
S = np.loadtxt(SFILE); col = {n: i for i, n in enumerate(names)}
idx = np.random.default_rng(77).choice(len(S), N, p=S[:, 0] / S[:, 0].sum())
bn = lambda g, gref: np.sqrt(np.sum(W * gref * gref, 1) / np.sum(W * g * gref, 1))
qs = ("Araw_br/LCDM", "Abn_br/LCDM", "Araw_br/PPF", "Abn_br/PPF", "Araw10_br/LCDM", "Abn_PPF/LCDM") \
    if MODEL == "ratbraid" else ("Araw_PPF/LCDM", "Abn_PPF/LCDM", "Araw10_PPF/LCDM")
hdr = ["row", "a2"] + [f"{q}_z{zm}" for q in qs for zm, _ in BINS] + ["sign_all_bins"]
tag = "" if (MODEL == "ratbraid" and BTAG == "std" and CFAC == 1.5) else f"{MODEL}_{BTAG}_" + ("" if CFAC == 1.5 else f"cfac{CFAC}_")
with open(f"planck_runs/mcmc/isw_tg_{tag or 'ratbraid_'}{part}.txt", "w") as fh:
    fh.write("# " + " ".join(hdr) + "\n")
    for j in range(part, N, nparts):
        r = idx[j]; s = S[r, col["vtx_s"]]
        p = {"A_s": 1e-10 * np.exp(S[r, col["logA"]]), "n_s": S[r, col["n_s"]], "omega_b": S[r, col["omega_b"]],
             "omega_cdm": S[r, col["omega_cdm"]], "tau_reio": S[r, col["tau_reio"]],
             "100*theta_s": S[r, col["theta_s_100"]], "vtx_s": s}
        tgp, ggp, _ = tg_spectra(classy.Class, ea_cl, p)
        if MODEL == "ratbraid":
            tgb, ggb, _ = tg_spectra(hc.shim.Class, ea_hi, dict(p, braid_c=CFAC * 6 * s / (6 * s + 2.5)))
            cols = [amp(tgb, tg_ref), amp(tgb, tg_ref) * bn(ggb, gg_ref), amp(tgb, tgp), amp(tgb, tgp) * bn(ggb, ggp),
                    amp(tgb, tg_ref, lo10), amp(tgp, tg_ref) * bn(ggp, gg_ref)]
        else:
            tgb = tgp
            cols = [amp(tgp, tg_ref), amp(tgp, tg_ref) * bn(ggp, gg_ref), amp(tgp, tg_ref, lo10)]
        sign = "+" if np.all(tgb > 0) else ("-" if np.all(tgb < 0) else "mixed")
        fh.write(f"{r} {s:.5f} " + " ".join(f"{v:.4f}" for c_ in cols for v in c_) + f" {sign}\n"); fh.flush()
print(f"T x g {MODEL} {BTAG} part {part} done")
