"""
Independent audit of the SU(2) vortex proposal (Section 5.10).

1. Derive (not assume) the SU(2) field strength of A^a = psi(t) sigma^a on a round S^3, from the
   explicit left-invariant Maurer-Cartan forms in Euler coordinates, and check whether the electric
   and magnetic matrices E^a_i, B^a_i really come out proportional to the identity.
2. Yang-Mills stress tensor: trace and equation of state for this configuration.
3. Null energy condition of the vortex law: sign of rho + p across redshift.
4. Is z_cross = tau0/(3 - tau0) really tied to matter-dark energy equality z_eq?
"""
import numpy as np
import sympy as sp

t, th, ph, ch = sp.symbols("t theta phi chi", real=True)  # chi = Euler angle psi
g = sp.symbols("g", real=True)  # gauge coupling (sign convention absorbed)
psi = sp.Function("psi")(t)
a = sp.Function("a")(t)
X = [t, th, ph, ch]
eps = lambda i, j, k: sp.LeviCivita(i, j, k)

# Left-invariant 1-forms on S^3 as component vectors in (dt, dth, dph, dchi)
sig = [sp.Matrix([0, -sp.sin(ch), sp.cos(ch) * sp.sin(th), 0]),
       sp.Matrix([0, sp.cos(ch), sp.sin(ch) * sp.sin(th), 0]),
       sp.Matrix([0, 0, sp.cos(th), 1])]


def d(form):  # exterior derivative of a 1-form -> antisymmetric 2-form matrix F_mn = d_m A_n - d_n A_m
    return sp.Matrix(4, 4, lambda m, n: sp.diff(form[n], X[m]) - sp.diff(form[m], X[n]))


def wedge(u, v):
    return sp.Matrix(4, 4, lambda m, n: u[m] * v[n] - u[n] * v[m])


print("=" * 90)
print("1. FIELD STRENGTH OF A^a = psi(t) sigma^a ON A ROUND S^3 (derived, not assumed)")
print("=" * 90)
# check Maurer-Cartan structure equation  d sigma^a = (1/2) eps_abc sigma^b ^ sigma^c
mc_ok = all(sp.simplify(d(sig[i]) - sum((eps(i, j, k) * wedge(sig[j], sig[k]) for j in range(3) for k in range(3)), sp.zeros(4, 4)) / 2)
            == sp.zeros(4, 4) for i in range(3))
print(f"  Maurer-Cartan equations d sigma^a = 1/2 eps_abc sigma^b ^ sigma^c hold: {mc_ok}")
A = [psi * s for s in sig]
F = [sp.simplify(d(A[i]) + g / 2 * sum((eps(i, j, k) * wedge(A[j], A[k]) for j in range(3) for k in range(3)), sp.zeros(4, 4)))
     for i in range(3)]
# Orthonormal frame on S^3 of radius a: e^i = (a/2) sigma^i ; dual vectors E_i satisfy sigma^i(E_j) = delta
Smat = sp.Matrix([[sig[i][m] for m in range(1, 4)] for i in range(3)])  # sigma^i_m (3x3, spatial)
Sinv = sp.simplify(Smat.inv())  # columns: vector fields dual to sigma
vec = [sp.Matrix([0] + list(Sinv[:, j])) for j in range(3)]  # spatial vector dual to sigma^j
e_t = sp.Matrix([1, 0, 0, 0])
# frame components: E^a_i = F^a(e_t, e_i), B^a_i = 1/2 eps_ijk F^a(e_j, e_k), with e_i = (2/a) vec_i
Emat = sp.Matrix(3, 3, lambda aa, i: sp.simplify((e_t.T * F[aa] * (2 / a) * vec[i])[0]))
Bmat = sp.Matrix(3, 3, lambda aa, i: sp.simplify(sum((eps(i, j, k) * (((2 / a) * vec[j]).T * F[aa] * ((2 / a) * vec[k]))[0]
                                                      for j in range(3) for k in range(3)), 0) / 2))
print(f"  E^a_i = {Emat.tolist()}")
print(f"  B^a_i = {Bmat.tolist()}")
diag_E = all(sp.simplify(Emat[i, j]) == 0 for i in range(3) for j in range(3) if i != j) and \
    sp.simplify(Emat[0, 0] - Emat[1, 1]) == 0 and sp.simplify(Emat[1, 1] - Emat[2, 2]) == 0
diag_B = all(sp.simplify(Bmat[i, j]) == 0 for i in range(3) for j in range(3) if i != j) and \
    sp.simplify(Bmat[0, 0] - Bmat[1, 1]) == 0 and sp.simplify(Bmat[1, 1] - Bmat[2, 2]) == 0
print(f"  E proportional to identity: {diag_E};  B proportional to identity: {diag_B}")

print("\n" + "=" * 90)
print("2. YANG-MILLS STRESS TENSOR FOR THIS CONFIGURATION")
print("=" * 90)
e, b = Emat[0, 0], Bmat[0, 0]
rho = sp.simplify(sp.Rational(3, 2) * (e**2 + b**2))
p = sp.simplify(sp.Rational(1, 2) * (e**2 + b**2))  # each spatial diagonal: -e^2 - b^2 + 3/2(e^2+b^2)
print(f"  rho = {rho}")
print(f"  p   = {p}")
print(f"  trace -rho + 3p = {sp.simplify(-rho + 3 * p)}  ->  w = p/rho = {sp.simplify(p / rho)} for any psi(t)")
print("  Canonical Yang-Mills on a round S^3 is isotropic but always radiation-like (w = 1/3).")

print("\n" + "=" * 90)
print("3. NULL ENERGY CONDITION OF THE VORTEX LAW")
print("=" * 90)
for om, ast in [(0.307, 0.437), (0.3072, 0.445), (0.3075, 0.464)]:
    t0 = 1 - om
    zc = t0 / (3 - t0)
    zz = np.array([0.0, zc, 0.5, 1.0, 2.0])
    onepw = t0 * ast**2 - 3 * ast**2 * zz / (1 + zz)
    print(f"  Om={om}, a*={ast}: 1 + w at z = 0, {zc:.3f}, 0.5, 1, 2 = " + ", ".join(f"{x:+.3f}" for x in onepw))
print("  rho + p < 0 for z > z_cross: the vortex law is phantom there, so it cannot come from a single")
print("  field with positive kinetic energy; a reconstructed K(psi) must change sign at z_cross (a ghost).")

print("\n" + "=" * 90)
print("4. IS z_cross TIED TO MATTER-DARK ENERGY EQUALITY?")
print("=" * 90)
print("  z_cross = tau0/(3 - tau0),  z_eq(Lambda) = ((1-Om)/Om)^(1/3) - 1,  tau0 = 1 - Om")
for om in [0.20, 0.25, 0.30, 0.307, 0.31, 0.35, 0.40]:
    t0 = 1 - om
    print(f"    Om = {om:.3f}: z_cross = {t0 / (3 - t0):.3f}   z_eq = {((1 - om) / om) ** (1 / 3) - 1:.3f}")
from scipy.optimize import brentq
om_x = brentq(lambda om: (1 - om) / (2 + om) - (((1 - om) / om) ** (1 / 3) - 1), 0.2, 0.4)
print(f"  The two curves cross only at Om = {om_x:.4f}; they are different functions of Om.")
# with the vortex dark-energy density itself (not Lambda), equality where Om(1+z)^3 = (1-Om) f(z)
for om, ast in [(0.307, 0.437), (0.3075, 0.464)]:
    t0 = 1 - om
    f = lambda z: (1 + z) ** (3 * (t0 - 3) * ast**2) * np.exp(9 * ast**2 * z / (1 + z))
    zeq_v = brentq(lambda z: om * (1 + z) ** 3 - (1 - om) * f(z), 0.0, 2.0)
    print(f"  Vortex DE density itself, Om={om}, a*={ast}: z_eq = {zeq_v:.3f} vs z_cross = {t0 / (3 - t0):.3f}")
print("=" * 90)
