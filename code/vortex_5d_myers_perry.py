"""
Rebuilding the vortex geometry from the 5D equal-spin Myers-Perry black hole.

Cohomogeneity-1 form (sigma_i = left-invariant 1-forms on S^3, sigma_3 = dpsi + cos(th) dph):
    ds^2 = -(g^2/h^2) dt^2 + dr^2/g^2 + (r^2/4)(sigma_1^2 + sigma_2^2) + (r^2 h^2/4)(sigma_3 - W dt)^2
    g^2  = 1 - 2 mu/r^2 + 2 mu a^2/r^4        (r^4 g^2 = Delta of Section 4.1 with R_H^2 = 2 mu)
    h^2  = 1 + 2 mu a^2/r^4                   (= lambda^2 of Section 4.2)
    W    = c * mu a / (r^4 h^2)               (normalization c found by requiring Ricci = 0)

Steps:
  1. Find c such that the metric is an exact vacuum solution (R_mn = 0).
  2. Check the frame-dragging is physical here (unlike the 3+1D metric of Section 4.2).
  3. Interior (r_- < r < r_+): which directions are spatial, how each one scales, and the
     squashing anisotropy h^2 - 1 of the S^3, with a lower bound valid everywhere inside.
  4. Compare with the a* values the cosmological fits require.
"""
import numpy as np
import sympy as sp

t, r, th, ph, ps = sp.symbols("t r theta phi psi", real=True)
mu, a = sp.symbols("mu a", positive=True)
X = [t, r, th, ph, ps]


def mp_metric(c):
    g2 = 1 - 2 * mu / r**2 + 2 * mu * a**2 / r**4
    h2 = 1 + 2 * mu * a**2 / r**4
    W = c * mu * a / (r**4 * h2)
    s3 = sp.Matrix([-W, 0, 0, sp.cos(th), 1])  # sigma_3 - W dt
    G = sp.zeros(5, 5)
    G[0, 0] = -g2 / h2
    G[1, 1] = 1 / g2
    G[2, 2] = r**2 / 4
    G[3, 3] = r**2 / 4 * sp.sin(th)**2
    G += r**2 * h2 / 4 * (s3 * s3.T)
    return G.applyfunc(sp.cancel), g2, h2, W


def ricci(G):
    n = len(X)
    Gi = G.inv().applyfunc(sp.cancel)
    Gam = [[[sp.cancel(sum(Gi[l, s] * (sp.diff(G[s, m], X[k]) + sp.diff(G[s, k], X[m]) - sp.diff(G[m, k], X[s]))
                           for s in range(n)) / 2) for k in range(n)] for m in range(n)] for l in range(n)]
    R = sp.zeros(n, n)
    for m in range(n):
        for k in range(m, n):
            R[m, k] = R[k, m] = sp.simplify(
                sum(sp.diff(Gam[l][m][k], X[l]) - sp.diff(Gam[l][m][l], X[k]) for l in range(n))
                + sum(Gam[l][l][s] * Gam[s][m][k] - Gam[l][k][s] * Gam[s][m][l] for l in range(n) for s in range(n)))
    return R


print("=" * 92)
print("STEP 1: normalization of the frame-dragging W = c mu a / (r^4 h^2) from R_mn = 0")
print("=" * 92)
c_ok = None
for c in [1, 2, 4]:
    G, g2, h2, W = mp_metric(c)
    R = ricci(G)
    nz = [(i, j) for i in range(5) for j in range(i, 5) if R[i, j] != 0]
    print(f"  c = {c}: nonzero Ricci components = {nz or 'none -> exact vacuum solution'}")
    if not nz:
        c_ok = c
        break
assert c_ok is not None, "no normalization gave a vacuum solution"
G, g2, h2, W = mp_metric(c_ok)

print("\n" + "=" * 92)
print("STEP 2: is the frame-dragging physical?")
print("=" * 92)
dW = sp.simplify(sp.diff(W, r))
print(f"  W(r) = {sp.simplify(W)}")
print(f"  d(sigma_3 - W dt) contains  -W'(r) dr ^ dt  with W'(r) = {dW}")
print("  W depends on r, so no shift psi -> psi + const*t removes it: the twist is physical.")
print("  (In the 3+1D metric of Section 4.2 the term W(T) dT could be absorbed into psi.)")

print("\n" + "=" * 92)
print("STEP 3: the interior  r_- < r < r_+   (units R_H^2 = 2 mu = 1,  a* = a / R_H)")
print("=" * 92)
print("  Horizons: r^4 - r^2 + a*^2 = 0  ->  r_pm^2 = (1 +/- sqrt(1 - 4 a*^2))/2, exist only for a* <= 0.5")
print("  Inside, g^2 < 0: r is TIME, and t becomes a SPATIAL coordinate.")
print("  Spatial directions inside: t (scale |g|/h), two S^2 base directions (scale r/2),")
print("  Hopf fiber (scale r h/2). That is FOUR spatial directions, not three.\n")
print("  Squashing of the S^3:  h^2 - 1 = a*^2 / r^4  >=  a*^2 / r_+^4  >=  a*^2   everywhere inside,")
print("  because r_+ <= R_H. So the anisotropy can never be smaller than a*^2.\n")

ap = sp.symbols("ap", positive=True)
for a_s in [0.10, 0.30, 0.41, 0.46]:
    rm = np.sqrt((1 - np.sqrt(1 - 4 * a_s**2)) / 2)
    rp = np.sqrt((1 + np.sqrt(1 - 4 * a_s**2)) / 2)
    xs = np.linspace(rm, rp, 6)[1:-1]
    rows = []
    for x in xs:
        g2n = x**4 - x**2 + a_s**2  # = r^4 g^2 (negative inside)
        h2n = 1 + a_s**2 / x**4
        st = np.sqrt(-g2n) / x**2 / np.sqrt(h2n)  # |g|/h
        rows.append(f"r={x:.3f}: t-scale={st:.3f} base={x / 2:.3f} fiber={x * np.sqrt(h2n) / 2:.3f} h^2-1={h2n - 1:.3f}")
    print(f"  a* = {a_s:.2f}  (r_- = {rm:.3f}, r_+ = {rp:.3f}, minimum squashing a*^2/r_+^4 = {a_s**2 / rp**4:.3f})")
    for row in rows:
        print("     " + row)

print("\n" + "=" * 92)
print("STEP 4: what the fits need vs what the interior allows")
print("=" * 92)
for name, a_s in [("Pantheon+ (radiation)", 0.414), ("DES-Dovekie", 0.463),
                  ("DES-SN5YR original", 0.520), ("trapping bound (5.8)", 0.30)]:
    if a_s > 0.5:
        print(f"  {name:22s} a* = {a_s:.3f}: above 0.5 -> no horizons, no interior at all")
        continue
    rp = np.sqrt((1 + np.sqrt(1 - 4 * a_s**2)) / 2)
    print(f"  {name:22s} a* = {a_s:.3f}: minimum S^3 squashing inside = {a_s**2 / rp**4:.3f} "
          f"(fiber/base length ratio >= {np.sqrt(1 + a_s**2 / rp**4):.3f})")
a_iso = np.sqrt(1e-5)
print(f"\n  For squashing <~ 1e-5 (the level of CMB temperature anisotropy) one needs a* <~ {a_iso:.4f},")
print(f"  which gives |w_a| = 3 a*^2 <~ {3 * a_iso**2:.0e} and 1 + w_0 <~ {a_iso**2:.0e}: no observable dark-energy effect.")
print("=" * 92)
