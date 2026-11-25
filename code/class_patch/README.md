# Patch for CLASS v3.4.2: the depth-law fluid (VTX)

`class_v3.4.2_vtx.patch` modifies four files of CLASS v3.4.2 (https://github.com/lesgourg/class_public, tag `v3.4.2`):
`include/background.h`, `source/background.c`, `source/input.c` and `source/perturbations.c`. The Python wrapper
(`classy.pyx`) is unchanged; the new parameters pass through CLASS's normal parameter dictionary.

```sh
sh build_class.sh          # from code/: clone v3.4.2, apply the patch, build, pip-install classy, run a smoke test
```

The patch applies cleanly to an unmodified v3.4.2 checkout. Applied that way, it reproduces byte for byte the four
source files used for the paper.

## 1. Depth-law fluid (used in the paper)

Input: `fluid_equation_of_state = VTX`, with `vtx_s` (= a\*², default 0) and `vtx_k` (default 1).

    w(a) = -1 + 3 tanh[ vtx_s (vtx_k - Om a^-3) / 3 ],      Om = Omega_b + Omega_cdm + Omega_ncdm

- For |1 + w| ≪ 3 this is the depth law, 1 + w = a\*²[k − Ωₘ(1+z)³]. With k = 1 it is the paper's Eq. (depth law).
- The tanh is a smooth numerical safeguard: it caps 1 + w at −3 where the uncapped law runs to −∞ at high z.
- The patch codes w and dw/da analytically and computes the fluid's initial density by numerical integration.
- Settings used for every fit:
  - `Omega_Lambda = 0`, `use_ppf = yes`, `cs2_fld = 1`;
  - `tol_background_integration = 1e-13`. At the default tolerance, ρ_fld today has a 0.13% closure error.

**Check against the closed form.** At a\*² = 0.127 and Ωₘ = 0.3089, the CLASS fluid density matches
ρ_DE(z)/ρ_DE,0 = (1+z)^{3a\*²} exp[−a\*²Ωₘ((1+z)³ − 1)]:
- to ≤ 3×10⁻⁵ for z ≤ 1;
- to 10⁻³ at z = 1.5.

Above z ≈ 2 the safeguard takes over, but dark energy is by then a few per cent of the total. The largest change it
makes to H(z) is 3.6×10⁻⁴, at z ≈ 2.9, and 2.8×10⁻⁴ at the DESI Lyα redshift z = 2.33.

## 2. Interacting dark sector (exploratory, not used for the paper's results)

Input: `ide_Gamma` ≥ 0. This sets a cdm → dark-energy-fluid conversion rate:
- Γ(a) = `ide_Gamma` · H₀ · s(z)/s_max;
- s(z) is the Madau & Dickinson (2014) star-formation-rate shape.

It requires:
- a true fluid: `use_ppf = no`, `Omega_Lambda = 0`;
- synchronous gauge;
- w > −1 at all times.

**Perturbations:** energy transfer along the cdm velocity (Valiviita, Majerotto & Maartens 2008).

**Validation:**
- Switched off, C_ℓ agree with unmodified CLASS to 10⁻⁸–10⁻⁹ and P(k) to 3×10⁻⁶.
- Switched on (`ide_Gamma = 0.15`), H(z=0) = H₀ to 10⁻¹⁰.

This option was used only for the coupled-dark-sector exploration mentioned among the no-go routes (paper §6.3).
It is off by default.
