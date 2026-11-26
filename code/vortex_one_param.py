"""
Standard one-parameter dark-energy models for comparison with the depth law (paper v2.1, Section 5.2/5.6).

  wCDM  : constant w                                            (1 extra parameter)
  thaw  : calibrated thawing quintessence, CPL with wa = -1.58 (1 + w0), w0 >= -1
          (de Putter & Linder 2008, "Calibrating dark energy"; 1 extra parameter)

Importing this module registers both models with the compressed likelihood of vortex_full_tests.py
(as vortex_ratio_derivation does for the depth law). Run directly, it fits LCDM, the v1 linear law, the depth law,
wCDM, thawing and w0waCDM on the compressed likelihood (SNe + DESI DR2 + Planck distance priors + chronometers)
for each SN choice.

Usage: python vortex_one_param.py      Output: planck_runs/one_param_compressed.txt (printed; redirect it)
"""
import numpy as np

import vortex_full_tests as ft
import vortex_ratio_derivation  # noqa: F401  (registers the form:<name> depth-law models)

THAW_R = -1.58
_base_make_E = ft.make_E


def make_E(model):
    if model not in ("wCDM", "thaw"):
        return _base_make_E(model)

    def E(z, om, h, *p):
        orr = ft.omega_r(h)
        w0 = p[0]
        wa = 0.0 if model == "wCDM" else THAW_R * (1 + w0)
        e2 = om * (1 + z) ** 3 + orr * (1 + z) ** 4 + (1 - om - orr) * ft.de_cpl(z, w0, wa)
        return np.sqrt(np.where(e2 > 0, e2, np.nan))
    return E


ft.make_E = make_E
ft.MODELS["wCDM"] = ([[-0.95], [-1.05], [-0.85]], lambda om, p: -3 < p[0] < 0)
ft.MODELS["thaw"] = ([[-0.95], [-0.85], [-0.75]], lambda om, p: -1 <= p[0] < -0.3)
ft.N_EXTRA["wCDM"] = ft.N_EXTRA["thaw"] = 1
ft.N_EXTRA["form:matter"] = 1


if __name__ == "__main__":
    cc = ft.load_cc()
    models = ["LCDM", "Vortex 4D->3D", "form:matter", "wCDM", "thaw", "w0waCDM"]
    names = {"LCDM": "LCDM", "Vortex 4D->3D": "v1 linear law", "form:matter": "v2 depth law",
             "wCDM": "wCDM (constant w)", "thaw": "thawing, wa = -1.58(1+w0)", "w0waCDM": "w0waCDM (2 params)"}
    print("Compressed likelihood: SNe + DESI DR2 BAO (Table IV) + Planck 2018 distance priors + 15 chronometers")
    print("Delta chi2 = chi2(LCDM) - chi2(model); positive favours the model.\n")
    for label, loader in [("DES-Dovekie", ft.load_dovekie), ("Pantheon+", ft.load_pantheon),
                          ("Union3", ft.load_union3), ("No SNe", lambda: None)]:
        sn = loader()
        res = {m: ft.fit(m, ft.build_chi2(m, sn, cc)) for m in models}
        c0 = res["LCDM"].fun
        print(f"{label}")
        print(f"  {'model':>28} | {'chi2':>9} | {'dchi2':>7} | {'Om':>6} | extra parameters")
        for m in models:
            r = res[m]
            om = r.x[1]
            if m == "form:matter":
                extra = f"a* = {np.sqrt(r.x[4]):.3f}, w0(z=0) = {-1 + r.x[4] * (1 - om):+.3f}"
            elif m == "Vortex 4D->3D":
                extra = f"a* = {r.x[4]:.3f}"
            elif m == "wCDM":
                extra = f"w = {r.x[4]:+.3f}"
            elif m == "thaw":
                extra = f"w0 = {r.x[4]:+.3f}, wa = {THAW_R * (1 + r.x[4]):+.3f}"
            elif m == "w0waCDM":
                extra = f"w0 = {r.x[4]:+.3f}, wa = {r.x[5]:+.3f}"
            else:
                extra = ""
            print(f"  {names[m]:>28} | {r.fun:9.2f} | {c0 - r.fun:+7.2f} | {om:6.4f} | {extra}")
        print()
