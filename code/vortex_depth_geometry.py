"""
Checks of the depth law w = -1 + s [1 - Om (1+z)^3] against the 5D equal-spin Myers-Perry geometry, plus a free-ratio test.

Part 1: horizon roots, trapping bounds and present position for the readings
        linear  T/R_H = Om(1+z)^3
        quad    (T/R_H)^2 = Om(1+z)^3          (paper section 5.10 partition; same w(z))
        Rplus   (T/R_+)^2 = Om(1+z)^3          (crossing placed on R_+)
Part 2: SymPy, MP metric  -(g^2/h^2) dt^2 + dr^2/g^2 + r^2/4 (s1^2+s2^2) + r^2 h^2/4 (s3 - W dt)^2.
        Checks the ingoing Eddington-Finkelstein form, the "rain" geodesic (E = 1, L = 0) and the
        frequency an infalling (rain) observer measures for ingoing radial light.
Part 3: the redshift that "light falling in from outside" can produce. With comoving (rain) emitters and observer,
        1 + z = nu_e/nu_o follows from Part 2.  Compared with the depth-law assignment and with observed redshifts.
Part 4: free-ratio test of the depth-law shape on the compressed likelihood:
        1 + w = B (k - Om (1+z)^3), lock k = 1 (crossing exactly at Om (1+z)^3 = 1).
Usage: python vortex_depth_geometry.py [desdovekie pantheonplus union3]
"""
import sys
import numpy as np
import sympy as sp

OM, S = 0.3105, 0.114       # full-Planck depth-law best fit (Dovekie)


def part1():
    a2 = S; a = np.sqrt(a2); d = np.sqrt(1 - 4 * a2)
    up, um = (1 + d) / 2, (1 - d) / 2           # (R_+/R_H)^2, (R_-/R_H)^2
    print(f"Part 1: a* = {a:.4f}; R_+/R_H = {np.sqrt(up):.4f}, R_-/R_H = {np.sqrt(um):.4f}; w = -1 at Om(1+z)^3 = 1, z = {OM**(-1/3)-1:.3f}")
    rows = {"linear": (OM, lambda x: (x / OM) ** (1 / 3) - 1, OM * np.sqrt(1 - OM**2)),
            "quad": (np.sqrt(OM), lambda x: (x**2 / OM) ** (1 / 3) - 1, np.sqrt(OM * (1 - OM))),
            "Rplus": (np.sqrt(OM * up), lambda x: (x**2 / up / OM) ** (1 / 3) - 1, np.sqrt(OM) / (1 + OM))}
    for k, (x0, zof, bound) in rows.items():
        inside = np.sqrt(um) < x0 < np.sqrt(up)
        print(f"  {k:>6}: today T0/R_H = {x0:.4f} ({'inside' if inside else 'OUTSIDE'} the trapped zone), "
              f"bound a* <= {bound:.4f} ({'ok' if a <= bound else 'violated'}); "
              f"z(R_+) = {zof(np.sqrt(up)):.3f}, z(R_H) = {zof(1.0):.3f}, z(R_-) = {zof(np.sqrt(um)):+.3f}")
    # check the R_+ bound by brute force
    aa = np.linspace(0.01, 0.4999, 20000); dd = np.sqrt(1 - 4 * aa**2)
    okk = OM * (1 + dd) / 2 >= (1 - dd) / 2
    print(f"  brute-force Rplus bound: a* <= {aa[okk].max():.4f}  (closed form sqrt(Om)/(1+Om) = {np.sqrt(OM)/(1+OM):.4f})")


def part2():
    print("\nPart 2: SymPy, 5D equal-spin Myers-Perry (2 mu = R_H^2, spin a* R_H)")
    r, RH, a = sp.symbols("r R_H a_s", positive=True)
    g2 = 1 - RH**2 / r**2 + a**2 * RH**4 / r**4
    h2 = 1 + a**2 * RH**4 / r**4
    W = 2 * a * RH**2 / (r**4 * h2)          # value of W does not enter below (zero fiber momentum)
    h = sp.sqrt(h2)
    print(f"  r^4 g^2 = {sp.expand(r**4*g2)}   (same Delta(R) as the paper)")
    print(f"  limits r->oo: g^2 -> {sp.limit(g2, r, sp.oo)}, h^2 -> {sp.limit(h2, r, sp.oo)}, W -> {sp.limit(W, r, sp.oo)}")
    # ingoing EF: t = v - int h/g^2 dr ; (v,r) block
    v, dr = sp.symbols("dv dr")
    dt = v - h / g2 * dr
    blk = sp.expand(sp.simplify(-(g2 / h2) * dt**2 + dr**2 / g2))
    print(f"  (v,r) block: {sp.simplify(blk.coeff(v, 2))} dv^2 + {sp.simplify(blk.coeff(v, 1).coeff(dr, 1))} dv dr + "
          f"{sp.simplify(blk.coeff(dr, 2))} dr^2   -> regular where g^2 = 0")
    # (t, r, psi) metric with theta, phi fixed: s3 = dpsi
    G = sp.Matrix([[-g2 / h2 + r**2 * h2 / 4 * W**2, 0, -r**2 * h2 / 4 * W],
                   [0, 1 / g2, 0],
                   [-r**2 * h2 / 4 * W, 0, r**2 * h2 / 4]])
    Gi = sp.simplify(G.inv())
    print(f"  g^tt = {sp.simplify(Gi[0, 0])}")
    # rain observer: u_t = -1, u_psi = 0, normalisation fixes u_r
    ur = sp.symbols("u_r")
    sol = sp.solve(sp.Eq(Gi[0, 0] * 1 + Gi[1, 1] * ur**2, -1), ur)
    rdot2 = sp.simplify((Gi[1, 1] * sol[0])**2)
    print(f"  rain geodesic (E=1, L=0): (dr/dtau)^2 = {sp.simplify(rdot2)}")
    # ingoing radial photon: k_t = -1, k_psi = 0, null fixes k_r (ingoing: dr/dlambda < 0)
    kr = sp.symbols("k_r")
    ks = sp.solve(sp.Eq(Gi[0, 0] + Gi[1, 1] * kr**2, 0), kr)
    ratios = []
    for k_r in ks:
        for u_r in sol:
            dot = sp.simplify(Gi[0, 0] * 1 + Gi[1, 1] * k_r * u_r)     # k.u with k_t = u_t = -1
            ratios.append(sp.simplify(-dot))
    # pick: ingoing photon (k^r < 0) and infalling observer (u^r < 0) -> product k_r u_r > 0
    nu = sp.simplify(h / (h + RH / r))
    num = [float(x.subs({r: 0.6, RH: 1, a: 0.338})) for x in ratios]
    print(f"  -k.u candidates at r = 0.6 R_H: {np.round(num, 4)}; expected h/(h + R_H/r) = {float(nu.subs({r: 0.6, RH: 1, a: 0.338})):.4f}")
    return sp.lambdify((r, RH, a), nu)


def part3(nu):
    print("\nPart 3: redshift of light that falls in, for rain emitters and a rain observer")
    a = np.sqrt(S)
    for name, xo in [("linear", OM), ("quad", np.sqrt(OM)), ("Rplus", np.sqrt(OM * (1 + np.sqrt(1 - 4 * S)) / 2))]:
        no = nu(xo, 1.0, a)
        zmax = 1 / no - 1                       # emitter at r -> oo (nu_e/E = 1)
        zRH = nu(1.0, 1.0, a) / no - 1          # emitter crossing R_H
        print(f"  {name:>6}: observer at T0/R_H = {xo:.3f}: z(emitter at R_H) = {zRH:.3f} (depth law says 0.477), "
              f"z(emitter at infinity) = {zmax:.3f}  <- largest redshift any infalling source can show")
    print("  Observed: SNe to z ~ 2.3, DESI Ly-alpha BAO z = 2.33, quasars z ~ 7.6, CMB z = 1090.")
    # how deep would the observer have to be for the CMB?
    xs = np.logspace(-4, 2, 20001)
    for aa in [0.05, 0.2, a, 0.45, 0.5]:
        zz = 1 / nu(xs, 1.0, aa) - 1
        print(f"  a* = {aa:.3f}: the largest z ANY rain observer (any depth) sees from infalling sources is {zz.max():.3f} "
              f"(observer at T0/R_H = {xs[zz.argmax()]:.3f})")
    print("  (spin keeps nu -> 1 as r -> 0, because h ~ a* R_H^2/r^2 outgrows R_H/r; z = 1089 is unreachable)")


def part4(sn_names):
    import vortex_full_tests as ft
    import vortex_ratio_derivation  # noqa: F401  (installs the form: models into ft.make_E)
    mk = ft.make_E

    def make_E(model):
        if not model.startswith("depth2"):
            return mk(model)
        def E(z, om, h, *p):
            B = p[0]; k = 1.0 if model == "depth2:lock" else p[1]
            orr = ft.omega_r(h); zz = np.asarray(z, float)
            lr = 3 * B * k * np.log1p(zz) - B * om * ((1 + zz)**3 - 1)
            de = np.exp(np.clip(lr, -700, 700))
            e2 = om * (1 + zz)**3 + orr * (1 + zz)**4 + (1 - om - orr) * de
            return np.sqrt(np.where(e2 > 0, e2, np.nan))
        return E
    ft.make_E = make_E
    ft.MODELS["depth2:lock"] = ([[0.11], [0.05], [0.2]], lambda om, p: 0 <= p[0] < 1)
    ft.MODELS["depth2:free"] = ([[0.11, 1.0], [0.08, 1.3], [0.15, 0.8], [0.05, 2.0]],
                                lambda om, p: 0 <= p[0] < 1 and 0 < p[1] < 6)
    cc = ft.load_cc()
    loaders = {"pantheonplus": ft.load_pantheon, "desdovekie": ft.load_dovekie, "union3": ft.load_union3}
    print("\nPart 4: free-ratio test, 1 + w = B (k - Om(1+z)^3); lock k = 1   (compressed: SNe + DESI DR2 + Planck priors + CC)")
    print(f"  {'SN':>12} | {'chi2 LCDM':>9} | {'lock dchi2':>10} B | {'free dchi2':>10} B, k | k-1 tension | crossing z (free)")
    for name in sn_names:
        sn = loaders[name]()
        c0 = ft.fit("LCDM", ft.build_chi2("LCDM", sn, cc)).fun
        rl = ft.fit("depth2:lock", ft.build_chi2("depth2:lock", sn, cc))
        rf = ft.fit("depth2:free", ft.build_chi2("depth2:free", sn, cc))
        chi_f = ft.build_chi2("depth2:free", sn, cc)
        # profile in k for an interval
        ks = np.linspace(max(0.2, rf.x[5] - 1.2), rf.x[5] + 1.2, 25); prof = []
        for kk in ks:
            ft.MODELS["depth2:fixk"] = ([[rf.x[4]]], lambda om, p: 0 <= p[0] < 1)
            ch = lambda th, kk=kk: chi_f(np.concatenate([th[:5], [kk]]))
            prof.append(ft.fit("depth2:fixk", ch).fun)
        prof = np.array(prof); inside = ks[prof - prof.min() <= 1]
        d = rl.fun - rf.fun
        zc = (rf.x[5] / rf.x[1])**(1 / 3) - 1 if rf.x[5] > 0 else np.nan
        print(f"  {name:>12} | {c0:9.2f} | {c0-rl.fun:10.2f} {rl.x[4]:.3f} | {c0-rf.fun:10.2f} {rf.x[4]:.3f}, {rf.x[5]:.2f} "
              f"[{inside.min():.2f}, {inside.max():.2f}] | {np.sqrt(max(d,0)):.2f} sigma | {zc:.2f}")


if __name__ == "__main__":
    part1()
    nu = part2()
    part3(nu)
    part4(sys.argv[1:] or ["desdovekie", "pantheonplus", "union3"])
