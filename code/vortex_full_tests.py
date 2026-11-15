"""
Extended data tests: the original 4D-to-3D vortex expansion law vs the standard model (LCDM)
and free w0waCDM.

Datasets (all public):
  * Supernovae, one sample at a time (they overlap at low z):
      Pantheon+ (1580, full stat+sys covariance), DES-Dovekie (1820, inverse covariance),
      Union3 (22 binned distance moduli with full covariance; Rubin et al. 2023, via Cobaya sn_data)
  * DESI DR2 BAO (13 measurements, Table IV)
  * Planck 2018 CMB distance priors (R, l_A, omega_b) with correlations
      (Chen, Huang & Wang 2019, arXiv:1808.05724, Table I)
  * Cosmic chronometers: 15 H(z) points of Moresco et al. 2012/2015/2016 with the
      Moresco et al. 2020 covariance (stat + IMF + SPS systematics; gitlab.com/mmoresco/CCcovariance)

Parameters common to all models: h, Omega_m, omega_b = Omega_b h^2, r_d (BAO sound horizon, free).
The CMB block computes z* (Hu & Sugiyama 1996 fit) and r_s(z*) from h, Omega_m, omega_b,
including photons + 3.044 neutrino species.

Models (extra parameters beyond LCDM):
  LCDM                        0
  4D-to-3D vortex (Sec 4.3)   1  a*
  4D-to-3D vortex, strict     1  a* <= Omega_m sqrt(1 - Omega_m^2)  (observer inside trapping region, Sec 5.5)
  w0waCDM (CPL)               2  w0, wa
"""
import numpy as np
from scipy.optimize import minimize

import vortex_pantheon as vp
import vortex_desy5 as d5

C = 299792.458
OMEGA_G_H2 = 2.469e-5
NEFF = 3.044
Z_GRID = np.linspace(0.0, 2.4, 2401)
DZ = Z_GRID[1] - Z_GRID[0]
GLX, GLW = np.polynomial.legendre.leggauss(96)

# Planck 2018 distance priors (TT,TE,EE+lowE), Chen, Huang & Wang 2019
CMB_MEAN = np.array([1.7502, 301.471, 0.02236])
CMB_SIG = np.array([0.0046, 0.0895, 0.00015])
CMB_CORR = np.array([[1.0, 0.46, -0.66], [0.46, 1.0, -0.33], [-0.66, -0.33, 1.0]])
CMB_PREC = np.linalg.inv(CMB_CORR * np.outer(CMB_SIG, CMB_SIG))


# ------------------------------------------------------------------ data loaders
def load_pantheon():
    z, zh, mu, cov = vp.load_or_download_pantheon()
    return "Pantheon+", z, zh, mu, np.linalg.inv(cov)


def load_dovekie():
    return ("DES-Dovekie",) + d5.load_dovekie()


def load_union3(d="union3_data"):
    rows = [l.split() for l in open(f"{d}/lcparam_full.txt") if not l.startswith("#") and l.strip()]
    z = np.array([float(r[1]) for r in rows])
    zh = np.array([float(r[2]) for r in rows])
    mb = np.array([float(r[4]) for r in rows])
    vals = np.loadtxt(f"{d}/mag_covmat.txt")
    n = int(vals[0])
    cov = vals[1:].reshape(n, n)
    assert n == len(z)
    return "Union3", z, zh, mb, np.linalg.inv(cov)


def load_cc(d="cc_data"):
    z, Hz, err = np.genfromtxt(f"{d}/HzTable_MM_BC03.dat", comments="#", usecols=(0, 1, 2), unpack=True, delimiter=",")
    zm, imf, slib, sps, spsooo = np.genfromtxt(f"{d}/data_MM20.dat", comments="#", unpack=True)
    imf_i = np.interp(z, zm, imf) / 100
    sps_i = np.interp(z, zm, spsooo) / 100
    cov = np.diag(err**2) + np.outer(Hz * imf_i, Hz * imf_i) + np.outer(Hz * sps_i, Hz * sps_i)
    return z, Hz, np.linalg.inv(cov)


# ------------------------------------------------------------------ models: E(z; Om, h, extra)
def omega_r(h):
    return OMEGA_G_H2 * (1 + 0.2271 * NEFF) / h**2


def de_vortex(z, om, a):
    t0 = 1 - om
    return (1 + z) ** (3 * (t0 - 3) * a**2) * np.exp(9 * a**2 * z / (1 + z))


def de_cpl(z, w0, wa):
    return (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))


def make_E(model):
    def E(z, om, h, *p):
        orr = omega_r(h)
        m = om * (1 + z)**3 + orr * (1 + z)**4
        if model == "LCDM":
            e2 = m + (1 - om - orr)
        elif model.startswith("Vortex"):
            e2 = m + (1 - om - orr) * de_vortex(z, om, p[0])
        elif model == "w0waCDM":
            e2 = m + (1 - om - orr) * de_cpl(z, p[0], p[1])
        return np.sqrt(np.where(e2 > 0, e2, np.nan))
    return E


MODELS = {  # name: (extra parameter starts, bounds check)
    "LCDM": ([], lambda om, p: True),
    "Vortex 4D->3D": ([[0.41], [0.25], [0.48]], lambda om, p: 0 <= p[0] < 0.99),
    "Vortex 4D->3D strict": ([[0.29], [0.15]], lambda om, p: 0 <= p[0] <= om * np.sqrt(1 - om**2)),
    "w0waCDM": ([[-0.85, -0.55], [-0.75, -0.85], [-0.95, -0.2]], lambda om, p: -3 < p[0] < 1 and -5 < p[1] < 3 and p[0] + p[1] < 0),
}
N_EXTRA = {"LCDM": 0, "Vortex 4D->3D": 1, "Vortex 4D->3D strict": 1, "w0waCDM": 2}


# ------------------------------------------------------------------ likelihood
def z_star(ob, om_h2):
    g1 = 0.0783 * ob**-0.238 / (1 + 39.5 * ob**0.763)
    g2 = 0.560 / (1 + 21.1 * ob**1.81)
    return 1048 * (1 + 0.00124 * ob**-0.738) * (1 + g1 * om_h2**g2)


def build_chi2(model, sn=None, cc=None, use_bao=True, use_cmb=True):
    E = make_E(model)
    if sn is not None:
        _, zs, zhs, mus, Ps = sn
        ones = np.ones_like(mus)
        oco = ones @ Ps @ ones
    if cc is not None:
        zc, Hc, Pc = cc

    def chi2(theta, parts=False):
        h, om, ob, rd = theta[:4]
        p = theta[4:]
        out = {}
        invE = 1 / E(Z_GRID, om, h, *p)
        if not np.all(np.isfinite(invE)):
            return 1e10
        cum = np.zeros_like(Z_GRID)
        cum[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * DZ)
        dH0 = C / (100 * h)  # c/H0 in Mpc
        if sn is not None:
            d = mus - 5 * np.log10((1 + zhs) * np.interp(zs, Z_GRID, cum))
            pd = Ps @ d
            out["SNe"] = d @ pd - (ones @ pd) ** 2 / oco
        if use_bao:
            c = 0.0
            zi, dvo, dve = vp.DESI_DR2_ISO
            dm, dh = dH0 * np.interp(zi, Z_GRID, cum) / rd, dH0 / E(zi, om, h, *p) / rd
            c += ((dvo - (zi * dm**2 * dh) ** (1 / 3)) / dve) ** 2
            for za, dmo, dme, dho, dhe, r in vp.DESI_DR2_ANISO:
                dm, dh = dH0 * np.interp(za, Z_GRID, cum) / rd, dH0 / E(za, om, h, *p) / rd
                rm, rh = (dmo - dm) / dme, (dho - dh) / dhe
                c += (rm**2 + rh**2 - 2 * r * rm * rh) / (1 - r**2)
            out["BAO"] = c
        if cc is not None:
            dvec = Hc - 100 * h * E(zc, om, h, *p)
            out["CC"] = dvec @ Pc @ dvec
        if use_cmb:
            zst = z_star(ob, om * h**2)
            u0, u1 = np.log1p(2.4), np.log1p(zst)
            zz = np.expm1(0.5 * (u1 - u0) * GLX + 0.5 * (u1 + u0))
            Ez = E(zz, om, h, *p)
            if not np.all(np.isfinite(Ez)):
                return 1e10
            I = cum[-1] + np.sum(0.5 * (u1 - u0) * GLW * (1 + zz) / Ez)
            # sound horizon r_s(z*) = int_{z*}^{inf} c_s / H dz, in ln(1+z) up to z = 1e8
            v0, v1 = np.log1p(zst), np.log1p(1e8)
            zr = np.expm1(0.5 * (v1 - v0) * GLX + 0.5 * (v1 + v0))
            Rb = 3 * ob / (4 * OMEGA_G_H2) / (1 + zr)
            cs = 1 / np.sqrt(3 * (1 + Rb))
            rs = dH0 * np.sum(0.5 * (v1 - v0) * GLW * (1 + zr) * cs / E(zr, om, h, *p))
            vec = np.array([np.sqrt(om) * I, np.pi * dH0 * I / rs, ob]) - CMB_MEAN
            out["CMB"] = vec @ CMB_PREC @ vec
        tot = sum(out.values())
        if not np.isfinite(tot):
            return 1e10
        return (tot, out) if parts else tot

    return chi2


def fit(model, chi2):
    starts_extra, ok = MODELS[model]
    base = [0.68, 0.31, 0.02236, 147.0]

    def obj(th):
        h, om, ob, rd = th[:4]
        if not (0.5 < h < 0.9 and 0.15 < om < 0.45 and 0.018 < ob < 0.027 and 120 < rd < 175 and ok(om, th[4:])):
            return 1e10
        return chi2(th)
    best = None
    for ex in (starts_extra or [[]]):
        for b in (base, [0.66, 0.32, 0.0224, 148.0]):
            r = minimize(obj, b + list(ex), method="Nelder-Mead",
                         options={"xatol": 1e-7, "fatol": 1e-7, "maxiter": 40000, "maxfev": 40000, "adaptive": True})
            r = minimize(obj, r.x, method="Nelder-Mead",
                         options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 40000, "maxfev": 40000, "adaptive": True})
            if best is None or r.fun < best.fun:
                best = r
    return best


def describe(model, x):
    h, om = x[0], x[1]
    p = x[4:]
    if model.startswith("Vortex"):
        a = p[0]
        return f"a*={a:.3f} w0={-1 + (1 - om) * a**2:+.3f} wa={-3 * a**2:+.3f}"
    if model == "w0waCDM":
        return f"w0={p[0]:+.3f} wa={p[1]:+.3f}"
    return ""


def run_combo(label, sn, cc, use_bao=True, use_cmb=True):
    n = (len(sn[3]) if sn else 0) + (13 if use_bao else 0) + (len(cc[0]) if cc else 0) + (3 if use_cmb else 0)
    print("=" * 118)
    print(f"{label}   [{n} data points]")
    print("=" * 118)
    print(f"  {'model':22s} {'k':>2s} {'chi2':>9s} {'dchi2':>7s} {'dAIC':>7s} {'dBIC':>7s}   {'h':>6s} {'Om':>6s}   extra / per-dataset chi2")
    res = {}
    for model in MODELS:
        chi2 = build_chi2(model, sn, cc, use_bao, use_cmb)
        r = fit(model, chi2)
        tot, parts = chi2(r.x, parts=True)
        res[model] = (r, parts)
    l = res["LCDM"][0].fun
    for model, (r, parts) in res.items():
        k = 4 + N_EXTRA[model]
        d = l - r.fun
        daic = -d + 2 * N_EXTRA[model]
        dbic = -d + N_EXTRA[model] * np.log(n)
        ps = " ".join(f"{k_}={v:.2f}" for k_, v in parts.items())
        print(f"  {model:22s} {k:2d} {r.fun:9.2f} {d:+7.2f} {daic:+7.2f} {dbic:+7.2f}   {r.x[0]:6.4f} {r.x[1]:6.4f}   "
              f"{describe(model, r.x)}")
        print(f"  {'':22s} {'':2s} {'':9s} {'':7s} {'':7s} {'':7s}   {'':6s} {'':6s}   [{ps}]")
    return res


if __name__ == "__main__":
    cc = load_cc()
    combos = [
        ("A. Pantheon+ + DESI DR2 + Planck priors + chronometers", load_pantheon()),
        ("B. DES-Dovekie + DESI DR2 + Planck priors + chronometers", load_dovekie()),
        ("C. Union3 + DESI DR2 + Planck priors + chronometers", load_union3()),
        ("D. DESI DR2 + Planck priors + chronometers (no supernovae)", None),
    ]
    for label, sn in combos:
        run_combo(label, sn, cc)
    print("=" * 118)
    print("dchi2 > 0: better than LCDM.  dAIC, dBIC < 0: preferred over LCDM after the parameter penalty.")
