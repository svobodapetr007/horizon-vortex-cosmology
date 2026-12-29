#!/usr/bin/env python
"""SN-sample swap by importance reweighting of the four final v3 chains.

For every unique sample of each final chain, recompute the background with
CLASS (H0, omega_b, omega_cdm, dark-energy parameters taken from the sample;
no theta_s shooting, so background only) and evaluate four SN likelihoods:
DES-Dovekie (the one used in the MCMC, for validation), Pantheon+, Union3 and
DES-Y5. Swapping Dovekie -> X reweights each sample by

    r_i = exp[-(chi2_X - chi2_Dovekie)_i / 2],

so  Z_X / Z_Dovekie = <r>_posterior  and the posterior under X is w_i r_i.

The braided chain (hi_class) is evaluated with the CLASS VTX build: its
background is the same rational law. The Dovekie recomputation vs the stored
chi2__sn.desdovekie column checks that this (and the H0 round-off) is exact.

Usage:  .venv/bin/python vortex_sn_swap.py [--test N] [--models lcdm,w0wa,...]
Output: planck_runs/mcmc/sn_swap/<model>_sn.txt (per-sample chi2) and
        planck_runs/mcmc/sn_swap/sn_swap_report.txt (written by --report).
"""
import argparse, os, sys, time, gzip
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MC = os.path.join(HERE, "planck_runs", "mcmc")
OUT = os.path.join(MC, "sn_swap")
PKG = os.path.join(HERE, "cobaya_packages")
SNS = ["sn.desdovekie", "sn.pantheonplus", "sn.union3", "sn.desy5"]
BASE = {"N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06}
DE = {
    "lcdm": ({}, []),
    "w0wa": ({"Omega_Lambda": 0, "cs2_fld": 1, "use_ppf": "yes"}, ["w0_fld", "wa_fld"]),
    "ratppf": ({"Omega_Lambda": 0, "cs2_fld": 1, "use_ppf": "yes",
                "fluid_equation_of_state": "VTX", "vtx_form": 1,
                "tol_background_integration": 1e-13}, ["vtx_s"]),
}
DE["ratbraid"] = DE["ratppf"]


def load(model):
    fn = os.path.join(MC, f"{model}_final_samples.txt")
    op = gzip.open if not os.path.exists(fn) else open
    fn = fn if os.path.exists(fn) else fn + ".gz"
    with op(fn, "rt") as f:
        cols = f.readline().lstrip("#").split()
    return cols, np.loadtxt(fn)


def make_model(model):
    from cobaya.model import get_model
    extra, depars = DE[model]
    params = {p: {"prior": {"min": -10, "max": 10}} for p in
              ["H0", "omega_b", "omega_cdm"] + depars}
    info = {"theory": {"classy": {"extra_args": {**BASE, **extra}}},
            "likelihood": {s: None for s in SNS},
            "params": params, "packages_path": PKG}
    return get_model(info), ["H0", "omega_b", "omega_cdm"] + depars


def run(model, ntest=None):
    cols, d = load(model)
    m, pars = make_model(model)
    idx = [cols.index(p) for p in pars]
    rows = range(len(d)) if not ntest else np.linspace(0, len(d) - 1, ntest).astype(int)
    os.makedirs(OUT, exist_ok=True)
    fn = os.path.join(OUT, f"{model}_sn{'_test' if ntest else ''}.txt")
    t0 = time.time()
    with open(fn, "w") as f:
        f.write("# row " + " ".join(SNS) + "\n")
        for k, i in enumerate(rows):
            point = {p: d[i, j] for p, j in zip(pars, idx)}
            ll = m.loglikes(point, as_dict=True, return_derived=False)
            chi2 = [-2 * ll[s] for s in SNS]
            f.write(f"{i} " + " ".join(f"{c:.6f}" for c in chi2) + "\n")
            if k % 500 == 0:
                f.flush()
                print(model, k, len(rows), f"{time.time()-t0:.0f}s", flush=True)
    print(model, "done", len(rows), f"{time.time()-t0:.0f}s", flush=True)


def zc_of(model, cols, d):
    om = (d[:, cols.index("omega_b")] + d[:, cols.index("omega_cdm")] + 0.06 / 93.14) \
        / (d[:, cols.index("H0")] / 100) ** 2
    if model in ("ratppf", "ratbraid"):
        return om ** (-1 / 3) - 1, om
    if model == "w0wa":
        w0, wa = d[:, cols.index("w0_fld")], d[:, cols.index("wa_fld")]
        a = (1 + w0 + wa) / wa          # w(a) = w0 + wa(1-a) = -1
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where((a > 0) & (a < 1), 1 / a - 1, np.nan), om
    return np.full(len(d), np.nan), om


def wstats(x, w):
    ok = np.isfinite(x)
    x, w = x[ok], w[ok]
    mu = np.sum(w * x) / np.sum(w)
    return mu, np.sqrt(np.sum(w * (x - mu) ** 2) / np.sum(w))


def report():
    lines, lnr = [], {}
    for model in ["lcdm", "w0wa", "ratppf", "ratbraid"]:
        cols, d = load(model)
        fn = os.path.join(OUT, f"{model}_sn.txt")
        if not os.path.exists(fn):
            lines.append(f"{model}: no output yet"); continue
        s = np.loadtxt(fn)
        rows = s[:, 0].astype(int)
        w = d[rows, 0]
        stored = d[rows, cols.index("chi2__sn.desdovekie")]
        dv = s[:, 1] - stored
        lines.append(f"== {model}: {len(rows)} of {len(d)} samples; Dovekie recomputed - stored: "
                     f"mean {dv.mean():+.4f}, max |{np.abs(dv).max():.4f}|")
        zc, om = zc_of(model, cols, d[rows])
        ess0 = w.sum() ** 2 / np.sum(w ** 2)
        for k, sn in enumerate(SNS[1:], start=2):
            dchi = s[:, k] - s[:, 1]
            sh = np.min(dchi)
            r = np.exp(-(dchi - sh) / 2)
            wr = w * r
            ln = np.log(np.sum(wr) / np.sum(w)) - sh / 2
            # bootstrap error on ln<r>
            rng = np.random.default_rng(1)
            bs = []
            for _ in range(200):
                j = rng.integers(0, len(w), len(w))
                bs.append(np.log(np.sum(wr[j]) / np.sum(w[j])) - sh / 2)
            ess = wr.sum() ** 2 / np.sum(wr ** 2)
            lnr[(model, sn)] = ln
            txt = f"  {sn:16s} ln<r> {ln:+8.3f} +- {np.std(bs):.3f}  ESS {ess:7.0f}/{ess0:.0f}"
            m_om = wstats(om, wr)
            txt += f"  Om {m_om[0]:.4f}+-{m_om[1]:.4f}"
            if model in ("ratppf", "ratbraid"):
                a2 = wstats(d[rows, cols.index("vtx_s")], wr)
                txt += f"  a*^2 {a2[0]:.4f}+-{a2[1]:.4f}"
            if model != "lcdm":
                z = wstats(zc, wr)
                txt += f"  z_c {z[0]:.3f}+-{z[1]:.3f}"
            if model == "w0wa":
                for p in ("w0_fld", "wa_fld"):
                    v = wstats(d[rows, cols.index(p)], wr)
                    txt += f"  {p[:2]} {v[0]:+.3f}+-{v[1]:.3f}"
            lines.append(txt)
        # Dovekie baseline for the same stats
        m_om = wstats(om, w)
        lines.append(f"  {'(Dovekie)':16s} Om {m_om[0]:.4f}+-{m_om[1]:.4f}")
    # ln B shifts relative to the Dovekie baseline
    base = {"lcdm": 0.0, "w0wa": 0.362, "ratppf": 5.542, "ratbraid": 7.336}
    lines.append("\nln B vs LCDM after swapping Dovekie -> X  (baseline + ln<r>_model - ln<r>_LCDM)")
    for sn in SNS[1:]:
        if ("lcdm", sn) not in lnr: continue
        row = [f"{m}: {base[m] + lnr[(m, sn)] - lnr[('lcdm', sn)]:+.2f}"
               for m in base if (m, sn) in lnr and m != "lcdm"]
        lines.append(f"  {sn:16s} " + "   ".join(row))
    txt = "\n".join(lines)
    print(txt)
    with open(os.path.join(OUT, "sn_swap_report.txt"), "w") as f:
        f.write(txt + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", type=int)
    ap.add_argument("--models", default="lcdm,w0wa,ratppf,ratbraid")
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    if a.report:
        report(); sys.exit()
    for mod in a.models.split(","):
        run(mod, a.test)
