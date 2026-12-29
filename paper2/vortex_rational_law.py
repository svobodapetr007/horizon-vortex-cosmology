"""
Rational (bounded) depth law, Gemini's proposal (research, 26 Nov 2026; not in the paper).

    w_rat(z) = -1 + 2 a*^2 (1 - u) / (1 + u),   u = (T/R_H)^2 = Om (1+z)^3
             = -1 - 2 a*^2 tanh(ln(T/R_H))
Same crossing (u = 1, z ~ 0.48) and crossing slope (dw/du = -a*^2) as the v2 depth law, but bounded:
w -> -1 - 2 a*^2 at high z and -1 + 2 a*^2 in the far future. One parameter, no safeguard, analytic density
    rho_DE / rho_DE,0 = [ u / (1+u)^2  /  (Om / (1+Om)^2) ]^(2 a*^2)  ~ (1+z)^(-6 a*^2) at high z.
Compressed likelihood (SNe + DESI DR2 BAO + Planck distance priors + 15 chronometers), against LCDM, the v2 depth
law, the Delta = 0.3 capped law and w0waCDM; a* compared with the trapping bound 0.462.

Usage: python vortex_rational_law.py      Output: planck_runs/rational_law.txt (printed)
"""
import numpy as np

import vortex_full_tests as ft
import vortex_ratio_derivation  # noqa: F401
import vortex_cap_scan  # noqa: F401  (registers cap<D>)

_base = ft.make_E


def make_E(model):
    if model != "rational":
        return _base(model)

    def E(z, om, h, s2):
        u, u0 = om * (1 + z) ** 3, om
        rde = ((u / (1 + u) ** 2) / (u0 / (1 + u0) ** 2)) ** (2 * s2)
        orr = ft.omega_r(h)
        e2 = om * (1 + z) ** 3 + orr * (1 + z) ** 4 + (1 - om - orr) * rde
        return np.sqrt(np.where(e2 > 0, e2, np.nan))
    return E


ft.make_E = make_E
ft.MODELS["rational"] = ([[0.15], [0.10], [0.22]], lambda om, p: 0 <= p[0] < 1.0)
ft.N_EXTRA["rational"] = 1

if __name__ == "__main__":
    cc = ft.load_cc()
    print("Delta chi2 vs LCDM (compressed). a* = sqrt(s); trapping bound a* <= 0.462")
    for label, loader in [("DES-Dovekie", ft.load_dovekie), ("Pantheon+", ft.load_pantheon),
                          ("Union3", ft.load_union3), ("No SNe", lambda: None)]:
        sn = loader()
        res = {m: ft.fit(m, ft.build_chi2(m, sn, cc)) for m in ["LCDM", "form:matter", "cap0.3", "rational", "w0waCDM"]}
        c0 = res["LCDM"].fun
        r = res["rational"]; om = r.x[1]; s2 = r.x[4]
        print(f"  {label:12s} depth law {c0 - res['form:matter'].fun:+.2f} (a* {np.sqrt(res['form:matter'].x[4]):.3f}) | "
              f"cap 0.3 {c0 - res['cap0.3'].fun:+.2f} (a* {np.sqrt(res['cap0.3'].x[4]):.3f}) | "
              f"RATIONAL {c0 - r.fun:+.2f} (a* {np.sqrt(s2):.3f}, w0 {-1 + 2 * s2 * (1 - om) / (1 + om):+.3f}, "
              f"w(inf) {-1 - 2 * s2:+.3f}) | w0waCDM {c0 - res['w0waCDM'].fun:+.2f}", flush=True)
