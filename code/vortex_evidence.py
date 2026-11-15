"""
Bayesian evidence (dynesty nested sampling) for LCDM, the 4D-to-3D vortex law (free and strict),
and w0waCDM, on the likelihood of vortex_full_tests.py:
    SNe (Pantheon+ / DES-Dovekie / Union3 / none) + DESI DR2 BAO + Planck 2018 distance priors
    + cosmic chronometers.

Priors (flat). The evidence depends on these widths, so they are stated explicitly:
    h        U(0.50, 0.90)      Omega_m  U(0.15, 0.45)      omega_b  U(0.018, 0.027)
    r_d      U(120, 175) Mpc
    a*       U(0, 0.5)          vortex: up to the horizon-existence limit (Section 4.1)
    a*       U(0, 0.30)         strict vortex: observer inside the trapping region (Section 5.5)
    w0       U(-3, 1),  wa U(-3, 2)   w0waCDM: the priors used by DESI DR2

ln B = ln Z_model - ln Z_LCDM.  Jeffreys scale: |ln B| < 1 inconclusive, 1-2.5 weak,
2.5-5 moderate, > 5 strong.

Usage: python vortex_evidence.py <sn> <model>   sn in {pantheonplus, desdovekie, union3, none}
"""
import sys
import numpy as np
import dynesty

import vortex_full_tests as ft

BASE_LO = np.array([0.50, 0.15, 0.018, 120.0])
BASE_HI = np.array([0.90, 0.45, 0.027, 175.0])
EXTRA = {
    "lcdm": ("LCDM", [], []),
    "vortex": ("Vortex 4D->3D", [0.0], [0.5]),
    "strict": ("Vortex 4D->3D", [0.0], [0.30]),
    "w0wa": ("w0waCDM", [-3.0, -3.0], [1.0, 2.0]),
}


def main(sn_name, key, nlive=500, seed=7):
    sn = {"pantheonplus": ft.load_pantheon, "desdovekie": ft.load_dovekie,
          "union3": ft.load_union3, "none": lambda: None}[sn_name]()
    model, elo, ehi = EXTRA[key]
    lo = np.concatenate([BASE_LO, elo])
    hi = np.concatenate([BASE_HI, ehi])
    chi2 = ft.build_chi2(model, sn, ft.load_cc())

    def loglike(th):
        if key == "w0wa" and th[4] + th[5] >= 0:  # no early dark energy domination
            return -1e100
        c = chi2(th)
        return -0.5 * c if c < 1e9 else -1e100

    def ptform(u):
        return lo + u * (hi - lo)

    s = dynesty.NestedSampler(loglike, ptform, len(lo), nlive=nlive, bound="multi", sample="rwalk",
                              rstate=np.random.default_rng(seed))
    s.run_nested(dlogz=0.05, print_progress=False)
    r = s.results
    lnz, err = r.logz[-1], r.logzerr[-1]
    print(f"EVIDENCE {sn_name} {key} lnZ = {lnz:.3f} +/- {err:.3f}  max lnL = {r.logl[-1]:.3f}  "
          f"(chi2_min = {-2 * r.logl[-1]:.2f})  ncall = {int(sum(r.ncall))}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
