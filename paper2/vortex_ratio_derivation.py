"""
Where can the locked ratio w_a/(1+w_0) = -3/(1-Om) come from?

Write 1 + w(a) = a*^2 F(a).  The first-order (CPL) projection about a = 1 gives
    1 + w0 = a*^2 F(1),   w_a = -a*^2 F'(1),   so   r = -F'(1)/F(1).
The vortex lock r = -3/(1-Om) for EVERY Om requires F(1) = 1 - Om and F'(1) = 3, i.e.
dF/dln a = 3 = dln V/dln a (comoving volume) with Om entering only as an offset.

Part A (SymPy): r for several physically motivated "horizon depth" mappings tau(a) = 1 - x(a).
Part B: exact forms that all share the lock at first order differ beyond it.  For each:
        CPL projection over 0 < z < 2.5 (what the data measure), crossing redshift, and a fit
        to the compressed likelihood (SNe + DESI DR2 + Planck distance priors + chronometers).
Usage: python vortex_ratio_derivation.py [pantheonplus|desdovekie|union3 ...]
"""
import sys
import numpy as np
import sympy as sp
import vortex_full_tests as ft

# ------------------------------------------------------------------ Part A
a, Om = sp.symbols("a Omega_m", positive=True)
tau0 = 1 - Om
LCDM_ODE = tau0 * a**3 / (tau0 * a**3 + Om)
MAPPINGS = {
    "x = rho_m(a)/rho_c0 = Om a^-3            (depth tracks matter density)": 1 - Om * a**-3,
    "x^2 = rho_m(a)/rho_c0                     (quadratic partition)": 1 - sp.sqrt(Om * a**-3),
    "x = Om(a) of LCDM                         (depth = matter fraction)": LCDM_ODE,
    "x^2 = Om(a) of LCDM": 1 - sp.sqrt(1 - LCDM_ODE),
    "x = Om - ln(a^3)                          (depth = comoving e-folds)": tau0 + sp.log(a**3),
    "F = a^3 - Om = a^3 (1 - rho_m/rho_c0)    (comoving critical headroom)": a**3 - Om,
    "x = Om + (a^-3 - 1)                       (depth = matter excess)": 2 - Om - a**-3,
}


def part_a():
    print("Part A: first-order ratio r = -F'(1)/F(1) for 1 + w = a*^2 F(a)\n")
    for name, F in MAPPINGS.items():
        r = sp.simplify(-sp.diff(F, a).subs(a, 1) / F.subs(a, 1))
        lock = sp.simplify(r + 3 / tau0) == 0
        print(f"  {name}\n      r = {sp.factor(r)}   (= {float(r.subs(Om, 0.315)):+.2f} at Om=0.315)  "
              f"{'<-- reproduces the lock for all Om' if lock else ''}")
    print("\n  Lock condition: F(1) = 1 - Om and dF/dln a|_0 = 3.  Only mappings whose slope is the bare")
    print("  volume exponent 3 (not 3 Om, not 3 Om(1-Om)) give it.  Mappings tied to the matter density")
    print("  or matter fraction always carry a factor Om in the slope and land on thawing-like r ~ -1.4.")


# ------------------------------------------------------------------ Part B
# ln(rho_DE(a)/rho_DE0) = -3 a*^2 int_1^a F(a')/a' da', closed forms; F uses the fitted Om (tau0 = 1 - Om)
def lnrho(form, A, om, s):
    t = 1 - om
    la = np.log(A)
    if form == "linear":     # the paper's law (CPL)
        return -3 * s * ((t - 3) * la + 3 * (A - 1))
    if form == "headroom":   # F = a^3 - Om
        return -s * ((A**3 - 1) - 3 * om * la)
    if form == "efold":      # F = tau0 + 3 ln a
        return -3 * s * (t * la + 1.5 * la**2)
    if form == "excess":     # F = 2 - Om - a^-3
        return -3 * s * ((2 - om) * la + (A**-3 - 1) / 3)
    if form == "matter":     # F = 1 - Om a^-3 (contrast: does not lock)
        return -3 * s * (la + om * (A**-3 - 1) / 3)
    if form == "fraction":   # F = Omega_DE(a) of LCDM (contrast: does not lock)
        return -s * np.log(t * A**3 + om)
    raise ValueError(form)


def F_of(form, A, om):
    t = 1 - om
    return {"linear": t - 3 * (1 - A), "headroom": A**3 - om, "efold": t + 3 * np.log(A),
            "excess": 2 - om - A**-3, "matter": 1 - om * A**-3,
            "fraction": t * A**3 / (t * A**3 + om)}[form]


FORMS = ["linear", "headroom", "efold", "excess", "matter", "fraction"]


def cpl_projection(form, om, s=0.17):
    z = np.linspace(0, 2.5, 600); A = 1 / (1 + z)
    w = -1 + s * F_of(form, A, om)
    X = np.vstack([np.ones_like(z), 1 - A]).T
    w0, wa = np.linalg.lstsq(X, w, rcond=None)[0]
    zc = np.nan
    sg = np.sign(F_of(form, A, om))
    idx = np.where(np.diff(sg) != 0)[0]
    if len(idx):
        zc = z[idx[0]]
    return w0, wa, wa / (1 + w0), zc


def distance_matched_cpl(form, om, s):
    """CPL (w0, wa) whose H(z) and D_M(z) best match the exact form over 0 < z < 2.5 (1% weights)."""
    from scipy.optimize import least_squares
    z = np.linspace(0, 2.5, 251); A = 1 / (1 + z)
    def obs(E):
        inv = 1 / E; dm = np.concatenate([[0], np.cumsum(0.5 * (inv[1:] + inv[:-1]) * np.diff(z))])
        return np.concatenate([E[1:], dm[1:]])
    Et = np.sqrt(om / A**3 + (1 - om) * np.exp(lnrho(form, A, om, s)))
    tgt = obs(Et)
    def res(p):
        w0, wa = p
        Ec = np.sqrt(om / A**3 + (1 - om) * A**(-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - A)))
        return (obs(Ec) / tgt - 1) / 0.01
    return least_squares(res, [-0.9, -0.5]).x


_orig_make_E = ft.make_E
def make_E(model):
    if not model.startswith("form:"):
        return _orig_make_E(model)
    form = model[5:]
    def E(z, om, h, *p):
        orr = ft.omega_r(h)
        A = 1 / (1 + np.asarray(z, float))
        with np.errstate(over="ignore", invalid="ignore"):
            de = np.exp(np.clip(lnrho(form, A, om, p[0]), -700, 700))
        e2 = om * (1 + z) ** 3 + orr * (1 + z) ** 4 + (1 - om - orr) * de
        return np.sqrt(np.where(e2 > 0, e2, np.nan))
    return E
ft.make_E = make_E
for f in FORMS:
    ft.MODELS["form:" + f] = ([[0.41], [0.25], [0.55]], lambda om, p: 0 <= p[0] < 0.99)


def part_b(sn_names):
    print("\nPart B1: CPL projection over 0 < z < 2.5 of exact forms (a*^2 = 0.17, Om = 0.315)")
    print(f"  {'form':>9} | {'w0':>7} {'wa':>7} {'r_proj':>7} | {'z where F=0':>11}")
    for f in FORMS:
        w0, wa, r, zc = cpl_projection(f, 0.315)
        print(f"  {f:>9} | {w0:+7.3f} {wa:+7.3f} {r:+7.2f} | {zc:11.3f}")
    print("  (data: r = -3.4 to -3.8 from the full-Planck free-ratio profiles)")

    cc = ft.load_cc()
    loaders = {"pantheonplus": ft.load_pantheon, "desdovekie": ft.load_dovekie, "union3": ft.load_union3}
    for name in sn_names:
        sn = loaders[name]()
        res = {}
        for model in ["LCDM"] + ["form:" + f for f in FORMS]:
            r = ft.fit(model, ft.build_chi2(model, sn, cc))
            res[model] = r
        c0 = res["LCDM"].fun
        print(f"\nPart B2: compressed fit, {name} + DESI DR2 + Planck distance priors + CC")
        print(f"  {'model':>9} | {'chi2':>9} {'dchi2 vs LCDM':>13} | {'Om':>6} {'a*^2':>6} | proj w0, wa, r | distance-matched r")
        print(f"  {'LCDM':>9} | {c0:9.2f} {0:13.2f} | {res['LCDM'].x[1]:6.3f}")
        for f in FORMS:
            x = res["form:" + f].x
            w0, wa, rr, zc = cpl_projection(f, x[1], x[4])
            dw0, dwa = distance_matched_cpl(f, x[1], x[4])
            print(f"  {f:>9} | {res['form:'+f].fun:9.2f} {c0 - res['form:'+f].fun:13.2f} | {x[1]:6.3f} {x[4]:6.3f} | "
                  f"{w0:+.3f}, {wa:+.3f}, {rr:+.2f}  z0={zc:.2f} | {dw0:+.3f}, {dwa:+.3f}, r={dwa/(1+dw0):+.2f}")


if __name__ == "__main__":
    part_a()
    part_b(sys.argv[1:] or ["desdovekie", "pantheonplus"])
