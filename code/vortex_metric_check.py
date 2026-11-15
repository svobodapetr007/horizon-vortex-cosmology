"""
Symbolic consistency checks of the Section 4.1-4.2 geometry (units c = 1, R_H = 1).

Metric (Section 4.2), written with generic functions so each piece can be isolated:
    ds^2 = -N(T)^2 dT^2 + T^2/4 (dth^2 + sin^2 th dph^2) + T^2 L(T)^2 (dps + cos th dph - W(T) dT)^2
with the document's choices
    N^2 = T^2 / |Delta|,  Delta = T^4 - T^2 + a^2,  L^2 = 1 + a^2/T^4,  W = a / (T^4 + a^2)

Checks:
  1. Is the frame-dragging term W(T) physical?  (coordinate transformation + Ricci scalar)
  2. Einstein tensor in the orthonormal frame: what stress-energy does the metric need?
  3. Where is the observer?  The document sets T0/R_H = Omega_m. Is T0 inside the
     trapping region R_- < T < R_+ where T is actually timelike?
  4. How anisotropic is space at T0?  (fiber stretch L^2 vs base)
"""
import numpy as np
import sympy as sp

T, th, ph, ps = sp.symbols("T theta phi psi", positive=True)
a = sp.symbols("a", positive=True)
N, L, W = sp.Function("N")(T), sp.Function("L")(T), sp.Function("W")(T)
X = [T, th, ph, ps]


def metric(Nf, Lf, Wf):
    # 1-forms: dT, base, fiber e3 = dps + cos(th) dph - W dT
    e3 = sp.Matrix([-Wf, 0, sp.cos(th), 1])
    g = sp.zeros(4, 4)
    g[0, 0] = -Nf**2
    g[1, 1] = T**2 / 4
    g[2, 2] = T**2 / 4 * sp.sin(th)**2
    g += T**2 * Lf**2 * (e3 * e3.T)
    return sp.simplify(g)


def christoffel(g):
    gi = sp.simplify(g.inv())
    G = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for l in range(4):
        for m in range(4):
            for n in range(4):
                G[l][m][n] = sp.simplify(sum(gi[l, s] * (sp.diff(g[s, m], X[n]) + sp.diff(g[s, n], X[m])
                                                         - sp.diff(g[m, n], X[s])) for s in range(4)) / 2)
    return G, gi


def ricci(g):
    Gm, gi = christoffel(g)
    R = sp.zeros(4, 4)
    for m in range(4):
        for n in range(4):
            R[m, n] = sp.simplify(sum(sp.diff(Gm[l][m][n], X[l]) for l in range(4))
                                  - sum(sp.diff(Gm[l][m][l], X[n]) for l in range(4))
                                  + sum(Gm[l][l][s] * Gm[s][m][n] for l in range(4) for s in range(4))
                                  - sum(Gm[l][n][s] * Gm[s][m][l] for l in range(4) for s in range(4)))
    Rs = sp.simplify(sum(gi[m, n] * R[m, n] for m in range(4) for n in range(4)))
    return R, Rs, gi


print("=" * 90)
print("CHECK 1: is the frame-dragging term W(T) physical?")
print("=" * 90)
# Coordinate change psi = psi' + Integral(W dT): d psi = d psi' + W dT
g_W = metric(N, L, W)
J = sp.eye(4)
J[3, 0] = W  # d psi / dT
g_new = sp.simplify(J.T * g_W * J)
print("  After psi -> psi' + Int W dT, metric components containing W:",
      [str((i, j)) for i in range(4) for j in range(4) if g_new[i, j].has(W)] or "none")
_, Rs_W, _ = ricci(g_W)
print(f"  Ricci scalar depends on W(T): {Rs_W.has(W)}")

print("\n" + "=" * 90)
print("CHECK 2: Einstein tensor in the orthonormal frame (W = 0)")
print("=" * 90)
g0 = metric(N, L, 0)
Ric, Rs, gi = ricci(g0)
Gmn = sp.simplify(Ric - Rs * g0 / 2)
# orthonormal frame vectors
E = [sp.Matrix([1 / N, 0, 0, 0]),
     sp.Matrix([0, 2 / T, 0, 0]),
     sp.Matrix([0, 0, 2 / (T * sp.sin(th)), -2 * sp.cos(th) / (T * sp.sin(th))]),
     sp.Matrix([0, 0, 0, 1 / (T * L)])]
eta = sp.Matrix(4, 4, lambda i, j: sp.simplify((E[i].T * g0 * E[j])[0]))
assert eta == sp.diag(-1, 1, 1, 1), eta
Gab = sp.Matrix(4, 4, lambda i, j: sp.simplify((E[i].T * Gmn * E[j])[0]))
off = [(i, j) for i in range(4) for j in range(i + 1, 4) if sp.simplify(Gab[i, j]) != 0]
print(f"  Off-diagonal frame components: {off or 'none'}")
rho, p1, p2, p3 = Gab[0, 0], Gab[1, 1], Gab[2, 2], Gab[3, 3]  # 8 pi G T_ab = G_ab
print(f"  p_base(1) == p_base(2): {sp.simplify(p1 - p2) == 0}")

Lsub = sp.sqrt(1 + a**2 / T**4)
_num = {}
for region, absdelta in [("in", T**2 - T**4 - a**2), ("out", T**4 - T**2 + a**2)]:
    s = {N: T / sp.sqrt(absdelta), L: Lsub}
    _num[region] = {k: sp.lambdify((T, a), sp.simplify(v.subs(s).doit()), "numpy")
                    for k, v in {"rho": rho, "p_base": p1, "p_fiber": p3}.items()}


class _Num(dict):
    def __getitem__(self, k):
        return lambda x, ast: _num["in" if x**4 - x**2 + ast**2 < 0 else "out"][k](x, ast)


num = _Num()

print("\n" + "=" * 90)
print("CHECKS 3-4: observer position and anisotropy for the fitted parameters")
print("=" * 90)
print("  Trapping region (T timelike) needs Delta(T) < 0, i.e. a*^2 < T^2 (1 - T^2).")
print("  With T0 = Omega_m:  a*_max = Omega_m * sqrt(1 - Omega_m^2)\n")
fits = [("Pantheon+ (rad)", 0.3133, 0.4138), ("DES-SN5YR orig.", 0.3180, 0.5203),
        ("DES-Dovekie", 0.3147, 0.4631), ("joint (doc 5.3)", 0.3059, 0.3882)]
for name, om, ast in fits:
    x = om
    delta = x**4 - x**2 + ast**2
    rp2 = 0.5 * (1 + np.sqrt(max(1 - 4 * ast**2, 0)))
    rm2 = 0.5 * (1 - np.sqrt(max(1 - 4 * ast**2, 0)))
    lam2 = 1 + ast**2 / x**4
    print(f"  {name:16s} Om={om:.4f} a*={ast:.4f}: a*_max={om * np.sqrt(1 - om**2):.3f}  "
          f"Delta(T0)={delta:+.4f} ({'inside, T timelike' if delta < 0 else 'OUTSIDE trapping region'})  "
          f"R-={np.sqrt(rm2):.3f} R+={np.sqrt(rp2):.3f}  lambda^2(T0)={lam2:.1f}")
    print(f"  {'':16s} 8piG*rho={num['rho'](x, ast):+.3f}  p_base={num['p_base'](x, ast):+.3f}  "
          f"p_fiber={num['p_fiber'](x, ast):+.3f}  (units 1/R_H^2)")

print("\n  CHECK 5: inside the trapping region (where T really is time), a* = 0.25 and 0.10:")
print("  (8piG rho_crit = 3 H0^2 = 3/R_H^2 for comparison)")
for ast in [0.25, 0.10]:
    rm = np.sqrt(0.5 * (1 - np.sqrt(1 - 4 * ast**2)))
    rp = np.sqrt(0.5 * (1 + np.sqrt(1 - 4 * ast**2)))
    for x in np.linspace(rm, rp, 7)[1:-1]:
        print(f"    a*={ast:.2f} T={x:.3f}: 8piG*rho={num['rho'](x, ast):+9.3f}  p_base={num['p_base'](x, ast):+9.3f}  "
              f"p_fiber={num['p_fiber'](x, ast):+9.3f}  lambda^2={1 + ast**2 / x**4:6.2f}")

print("\n  Couplings as written vs the metric quantities they cite (Section 4.4):")
om, ast = 0.3059, 0.3882
print(f"    Q_hopf uses (lambda^2-1)/4 * tau_0 with lambda evaluated at T = R_H: "
      f"{0.25 * ast**2 * (1 - om):.4f}")
print(f"    The same expression at the observer, T = T0 = Omega_m R_H:        "
      f"{0.25 * ast**2 / om**4 * (1 - om):.4f}")
print("=" * 90)


def refit_with_trapping_bound():
    """Re-fit the expansion data with the metric's own bound a* <= Omega_m sqrt(1 - Omega_m^2)."""
    from vortex_ratio_test import make_chi2 as make_chi2_pantheon, best
    import vortex_desy5 as d5
    sets = [("Pantheon+ (rad)", make_chi2_pantheon()),
            ("DES-SN5YR orig.", d5.make_chi2(*d5.load_original())),
            ("DES-Dovekie", d5.make_chi2(*d5.load_dovekie()))]
    ok = lambda hrd, om: 9000 < hrd < 11500 and 0.15 < om < 0.45
    print("\n" + "=" * 90)
    print("RE-FIT WITH THE TRAPPING BOUND  a* <= Omega_m sqrt(1 - Omega_m^2)   (observer inside R_- < T0 < R_+)")
    print("=" * 90)
    for name, chi2 in sets:
        l = best(lambda p: chi2(p[0], p[1], -1, 0) if ok(*p) else 1e10, [[10050, 0.31]])

        def vort(bounded):
            def obj(p):
                hrd, om, a_ = p
                amax = om * np.sqrt(1 - om**2) if bounded else 0.99
                if not (ok(hrd, om) and 0 <= a_ <= amax):
                    return 1e10
                return chi2(hrd, om, -1 + (1 - om) * a_**2, -3 * a_**2)
            return best(obj, [[10010, 0.313, 0.29], [10000, 0.32, 0.45], [10050, 0.31, 0.15]])
        vf, vb = vort(False), vort(True)
        print(f"  {name:16s} LCDM {l.fun:8.2f} | vortex free a*={vf.x[2]:.3f}: {l.fun - vf.fun:+.2f} vs LCDM | "
              f"bounded a*={vb.x[2]:.3f} (max {vb.x[1] * np.sqrt(1 - vb.x[1]**2):.3f}): {l.fun - vb.fun:+.2f} vs LCDM, "
              f"cost of bound {vb.fun - vf.fun:+.2f}")
    print("=" * 90)


if __name__ == "__main__":
    refit_with_trapping_bound()
