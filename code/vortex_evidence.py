"""
Bayesian evidence (dynesty nested sampling) for LCDM, the v1 linear vortex law (free and strict),
the v2 depth law and w0waCDM, on the likelihood of vortex_full_tests.py:
    SNe (Pantheon+ / DES-Dovekie / Union3 / none) + DESI DR2 BAO + Planck 2018 distance priors
    + cosmic chronometers.

Priors (flat). The evidence depends on these widths, so they are stated explicitly:
    h        U(0.50, 0.90)      Omega_m  U(0.15, 0.45)      omega_b  U(0.018, 0.027)
    r_d      U(120, 175) Mpc
    a*       U(0, 0.5)          vortex (v1 linear law): up to the horizon-existence limit a* = 1/2
    a*       U(0, 0.5)          depth law w = -1 + a*^2 (1 - Om (1+z)^3), same prior on a* (sampled as a*, used as a*^2)
    a*       U(0, 0.30)         strict vortex: observer inside the linear-reading trapping region (v2 Section 6.1)
    w0       U(-3, 1),  wa U(-3, 2)   w0waCDM: the priors used by DESI DR2
    w0       U(-1.5, -0.5), wa U(-2, 1)   w0waCDM, tight box (v2.1): prior-volume sensitivity of ln B
    w        U(-3, 1)           wCDM (constant w), DESI DR2 prior                                    (v2.1)
    w0       U(-1, -1/3)        thawing quintessence, wa = -1.58 (1 + w0) (vortex_one_param.py)       (v2.1)

ln B = ln Z_model - ln Z_LCDM.  Jeffreys scale: |ln B| < 1 inconclusive, 1-2.5 weak,
2.5-5 moderate, > 5 strong.

Paper v2: Section 5.6.  Output: evidence_runs/<sn>_<model>.txt (last line: EVIDENCE <sn> <model> lnZ = ...)
Usage: python vortex_evidence.py <sn> <model>   sn in {pantheonplus, desdovekie, union3, none},
                                                model in {lcdm, vortex, depth, strict, w0wa,
                                                          w0wa_tight, wcdm, thaw}
"""
import sys
import numpy as np
import dynesty

import vortex_full_tests as ft
import vortex_ratio_derivation  # noqa: F401  (adds the form:<name> depth-law models to ft)
import vortex_one_param  # noqa: F401  (adds wCDM and thawing to ft)

BASE_LO = np.array([0.50, 0.15, 0.018, 120.0])
BASE_HI = np.array([0.90, 0.45, 0.027, 175.0])
EXTRA = {
    "lcdm": ("LCDM", [], []),
    "vortex": ("Vortex 4D->3D", [0.0], [0.5]),
    "depth": ("form:matter", [0.0], [0.5]),
    "strict": ("Vortex 4D->3D", [0.0], [0.30]),
    "w0wa": ("w0waCDM", [-3.0, -3.0], [1.0, 2.0]),
    "w0wa_tight": ("w0waCDM", [-1.5, -2.0], [-0.5, 1.0]),
    "wcdm": ("wCDM", [-3.0], [1.0]),
    "thaw": ("thaw", [-1.0], [-1.0 / 3.0]),
}


def main(sn_name, key, nlive=500, seed=7):
    sn = {"pantheonplus": ft.load_pantheon, "desdovekie": ft.load_dovekie,
          "union3": ft.load_union3, "none": lambda: None}[sn_name]()
    model, elo, ehi = EXTRA[key]
    lo = np.concatenate([BASE_LO, elo])
    hi = np.concatenate([BASE_HI, ehi])
    chi2 = ft.build_chi2(model, sn, ft.load_cc())
    if key == "depth":  # the form takes s = a*^2
        _c = chi2
        chi2 = lambda th: _c(np.concatenate([th[:4], [th[4] ** 2]]))

    def loglike(th):
        if key.startswith("w0wa") and th[4] + th[5] >= 0:  # no early dark energy domination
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
