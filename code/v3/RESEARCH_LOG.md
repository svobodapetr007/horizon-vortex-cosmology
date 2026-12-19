# Next Research Plan: Infall Clock, Light-Cone Geometry and Seven Falsification Tests

**Paper:** *The 4D-to-3D Horizon Vortex Cosmology* (Zenodo, DOI [10.5281/zenodo.24246984](https://doi.org/10.5281/zenodo.24246984), v1, 15 Nov 2026)
**Status of this document:** working plan for v2. The LaTeX source has **not** been changed.
**Script so far:** `vortex_infall_and_tests.py` (runs; corrected version, see §4).

---

## 0. Where the theory stands (updated 16 Nov 2026)

**Framing:** the geometric derivation is **unsolved, not disproved**.

> **Latest consolidated status:** see §8, "Loop summary and next steps", at the end of this file. The empirical law is the result. The failed implementations are recorded as constraints any future derivation must meet.

**Layer 1: the expansion law. This is the strong part.**
- **Fits:** w(z) = −1 + τ₀a*² − 3a*² z/(1+z) improves on ΛCDM by Δχ² = 6.0–11.5 (full Planck + DESI DR2 ± supernovae). All values are reproduced from the minimum files.
- **Free curvature:** with Ω_k free, the law still beats ΛCDM + Ω_k by Δχ² = 3.7–7.8.
- **Evidence:** weakly favoured over ΛCDM, and favoured over w₀wₐCDM.
- **Locked predictions:**
  - wₐ/(1+w₀) = −4.33;
  - z_cross = 0.300 ± 0.003;
  - σ₈ about 1.5% higher and S₈ about +0.018 higher than ΛCDM at fixed A_s.

**Layer 2: the geometric origin. This is open, and now tightly constrained.** These implementations fail:
- metric frame-dragging, which squashes the sky;
- a pure SU(2) condensate, which has w = 1/3;
- the S³ radius = T, which gives Ω_k ≈ −6;
- a conformal rescaling, which gives Ω_k ≈ −0.27;
- a disformal map, which works only by construction.

**Layer 3: the quantum sector.** This is interpretive and makes no tested predictions.

### Requirements list for any derivation

1. **Reproduce the law**, including τ₀ = 1 − Ω_m.
2. **Isotropy** to about 10⁻⁵.
3. **|Ω_k| ≲ 0.002.** The physical 3-space can't have the interior radius (about 6 Gly). It needs a radius of at least about 320 Gly, or must not be that sphere at all.
4. **A growing scale factor** with z → ∞ at the start, derived rather than chosen.
5. **A ghost-free crossing of w = −1.** Pure Yang-Mills (w = 1/3) is not enough; it needs braiding, an axion or an (FF̃)² term.
6. **Handle the Union3 fit**, whose T₀ lies slightly beyond R₋.

---

## 1. Goals

1. Add an exact **proper-time infall clock** τ(T) to §4.3, and use it to fix the parent black hole scale R_H from the cosmic age.
2. Add a **geometric wave-emergence and light-cone localization** paragraph to §4.7, clearly labelled as interpretation.
3. Run **seven falsification tests** (plus one new consistency check, Test 0) that turn the model's locked structure into sharp predictions.

The guiding rule stays the same as in v1: every number goes in only after a script reproduces it, and every heuristic step is labelled as heuristic.

---

## 2. Proposed manuscript additions (to be checked before inserting)

### 2.1 §4.3: Exact proper-time infall integral

Along a comoving radial trajectory, write u = (T/R_H)² and u± = (1 ± √(1 − 4a*²))/2. The proper time since crossing R₊ is

> c τ(T) = ∫_T^{R₊} dT′/√V(T′) = (R_H/2) · ϑ(T),  ϑ(T) = arccos[(2(T/R_H)² − 1)/√(1 − 4a*²)]

- ϑ runs from 0 at R₊ to π at R₋, so the full interior cycle lasts τ_total = πR_H/(2c).
- **Verified symbolically in SymPy:** ratio = 1, with θ(R₊) = 0 and θ(R₋) = π.

Under the quadratic partition (T₀/R_H)² = Ω_m and taking τ₀ = 13.80 Gyr as the infall time since R₊:

> ϑ₀ = arccos[(2Ω_m − 1)/√(1 − 4a*²)],  R_H = 2cτ₀/ϑ₀,  τ_rem = τ₀(π/ϑ₀ − 1)

| Full-Planck fit | R_H | τ_total | τ_rem to R₋ |
|---|---|---|---|
| Planck + DESI + Pantheon+ | 11.08 Gly | 17.42 Gyr | 3.62 Gyr |
| Planck + DESI + DES-Dovekie | 10.71 Gly | 16.81 Gyr | 3.01 Gyr |
| Planck + DESI + Union3 | n/a (T₀ lies beyond R₋) | n/a | n/a |
| Planck + DESI (no SNe) | 10.36 Gly | 16.24 Gyr | 2.44 Gyr |

**Corrections needed in the draft text before it goes in:**

1. **The metric factor has a unit error.** The draft (and v1 Eq. 7) writes g_TT = −T²c²/|Δ|. Since Δ has units of length⁴, this is not dimensionless and does **not** equal −1/V. The consistent form is g_TT = −R_H² T²/|Δ| = −1/V(T). The τ(T) result above uses the consistent form, and the v1 line element should be corrected the same way.
2. **The quoted ranges leave out the no-SNe fit.** The ranges across the three fits that have an infall time are R_H ≈ 10.4–11.1 Gly, τ_total ≈ 16.2–17.4 Gyr and τ_rem ≈ 2.4–3.6 Gyr. The draft's "3.0–3.6 Gyr" covers only two fits.
3. **Union3 must be stated explicitly.** Its T₀ lies 2% beyond R₋, where T is no longer timelike, so no infall time is defined.
4. **Identifying τ₀ with the infall time since R₊ is an assumption.** It ties the Big Bang to the horizon crossing. State it as such; it is exactly what Test 1 must justify.

### 2.2 §4.3: Light-cone opening angle (the draft has this inverted)

For a null ray moving along the S³ (dl = T dχ), the consistent metric gives dT²/V = dl², so

> |dl/dT| = **1/√V(T)**, not √V(T) as in the draft.

Consequences:

- The coordinate light cone is **widest** (90°) at both horizons, where V → 0, and **narrowest** at T_peak = √a* R_H ≈ 0.66–0.67 R_H. The draft's T_peak location is right, but the peak is a minimum of the opening angle, not a maximum.
- Today (T₀ ≈ 0.554 R_H) the angle is arctan(1/√V) ≈ 75°–80°, not 12.5°–14.9°.
- The comoving light-cone radius is χ_LC(T) = ∫_T^{R₊} dT′/(T′√V(T′)), not ∫√V/T′. It converges at both ends, giving χ_LC(T₀) ≈ 1.71–1.87 rad (of the S³'s π).
- **Caution:** a coordinate opening angle has no invariant meaning, because in a local orthonormal frame every light cone is at 45°. Present χ_LC as the physical quantity, not θ_LC.
- The v1 script `vortex_infall_and_tests.py` copied the inverted √V form for θ_LC. **That column must be fixed** before the numbers are used.

### 2.3 §4.7: Helical Hopf-fiber worldlines and light-cone localization

The draft has three parts:

- **Helical winding.** The draft gives the winding as ψ_γ = ψ₀ + (2mc²/ħ)τ(T), so exp(−iψ/2) = exp(−imc²τ/ħ). This is internally consistent, but the Compton rate is **put in by hand** to reproduce de Broglie phase. It is not derived. Label it as a postulate.
- **Dimension count.** A timelike curve and a null hypersurface meet transversely, so dim(γ ∩ C⁻) = 1 + 3 − 4 = 0. This is correct, but it is true of **every** Lorentzian spacetime and every classical worldline. It does not explain quantum localization, and it does not derive the Lindblad term of Eq. 18. Keep it, but describe it as a geometric picture, not a derivation.
- **Wording.** Move this paragraph into the clearly-interpretive Page-Wootters subsection and avoid "geometrically enforcing" or "direct geometric origin".

---

## 3. Falsification tests

**Priority key:**
- **A:** decisive and doable now with our pipeline.
- **B:** needs new theory first (a coupling or an action).
- **C:** future data only.

### Test 0 (new, priority A, do first): Is the S³ radius consistent with flatness?

If the physical radius of our 3-sphere is T₀ = √Ω_m R_H, then the curvature is Ω_k = −(c/H₀)²/T₀².

| Fit | T₀ | c/H₀ | Implied Ω_k |
|---|---|---|---|
| Pantheon+ | 6.14 Gly | 14.35 Gly | −5.5 |
| Dovekie | 5.94 Gly | 14.36 Gly | −5.9 |
| No SNe | 5.75 Gly | 14.36 Gly | −6.2 |

Planck + BAO require |Ω_k| ≲ 0.002, so this is excluded by more than three orders of magnitude. It is the most serious issue raised by the new infall clock, and it must be resolved before Test 3 makes sense.

Possible ways out to investigate:
- The physical S³ radius is not T: for example a conformal or rescaled radius, or the radius seen by light-cone observers.
- The infall time is not the cosmic age, so R_H is not fixed as in §2.1.

Inflation cannot rescue this, because R_H fixes the radius directly.

### Test 1 (priority A/B): The T-to-z mapping

- **The problem.** In the line element, the S³ radius is T, and T **decreases** during infall. Identifying a ∝ T therefore gives contraction, i.e. blueshift, not redshift. This is v1 Limitation 5, now sharpened.
- **The draft's proposed fix** is ln(1 + z) = ∫ H dτ with H ∝ (R₊ − T)^(−1/2) near R₊. This works mathematically, but note that τ ∝ (R₊ − T)^(1/2) near R₊, so this is just H ∝ 1/τ: the ordinary Big Bang behaviour of any FRW model. It is a **consistency condition, not a test**, unless a(τ) is **derived** from the metric or from an action.
- **The actual task.** Find an observable scale factor a(T) defined by the geometry (for example from χ_LC(T), the fiber length T·λ(T), or redshift of null geodesics between comoving worldlines). Then check that:
  1. a → 0 at T → R₊;
  2. a increases monotonically to T₀;
  3. the implied E(z) reproduces the fitted vortex law, or at least has the same w₀, w_a.
- **Falsified if** no natural geometric a(T) reaches z* ≈ 1090 inside R₊ while staying monotonic.

### Test 2 (priority A): The locked phantom-crossing redshift

- **Prediction.** w(z) = −1 exactly at z_cross = (1 − Ω_m)/(2 + Ω_m). The spin a* cancels out.
- **Numbers.** For Ω_m = 0.307 ± 0.006, z_cross = 0.300 ± 0.003. The draft says ±0.0038; the correct propagation gives ±0.0034.
- **Method.** Reconstruct w(z) without assuming CPL (Gaussian process, or binned/spline w(z) in Cobaya) from DESI DR2 BAO + Pantheon+/DES-Dovekie/Union3, with and without Planck. Measure where the reconstruction crosses −1.
- **Threshold.** The draft gives two different windows (0.15–0.50 in the text, 0.22–0.38 in the table). Use one, set by the reconstruction's actual error bar, and fix it **before** looking at the result.
- **Caveat.** Current reconstructions have wide errors near z ~ 0.3–0.5, so this is probably a DESI DR3 / Euclid test.

### Test 3 (priority A, after Test 0): Free curvature in Cobaya + CAMB

- **Method.** Rerun the four Planck + DESI (+SNe) fits with Ω_k free (prior −0.05 to 0.05) alongside a*, using `run_planck_all.sh`. Also run ΛCDM + Ω_k and w₀w_aCDM + Ω_k as controls.
- **What to report:** best-fit Ω_k, the shift in a*, and Δχ² relative to the flat fits.
- **Expectation.** Dynamical dark energy and curvature are degenerate through D_M(z*), so a* may move.
- **Interpretation.** This tests whether the data allow slight closure. Given Test 0, a small Ω_k does **not** support the model unless the S³ radius issue is resolved.

### Test 4 (priority B): CMB cosmic birefringence (EB) from the chiral SU(2) sector

- **Idea.** The triad-locked SU(2) condensate has a parity-odd E·B ≠ 0. A Chern-Simons-type coupling to photons would rotate CMB polarization by β, producing C_ℓ^EB ≠ 0.
- **Data.** Reported hints are about β ≈ 0.34° ± 0.09° from Planck + WMAP (Eskilt & Komatsu 2022). Check the latest Planck PR4 and ACT DR6 values and citations before quoting.
- **What is missing.** The photon coupling is **not in the model yet**, and its strength is a free parameter. Until it is derived, the model can fit any β, so a detection would be "consistent with" the model, not a confirmation.
- **Real test.** Derive the coupling, then predict the **ratio** of reionization-era to recombination-era rotation (tomography). That is testable with LiteBIRD / Simons Observatory, independently of the amplitude.

### Test 5 (priority A for the background, B for perturbations): Growth rate fσ₈(z)

**Background-only result (already computed, Dovekie fit):** vortex and ΛCDM differ by ≤ 1% for 0 < z < 2.3. Current RSD errors are about 5–10%, so the background alone is not discriminating.

**To do:**
1. Normalize both models to the **same primordial amplitude** (A_s from the Planck fit), not the same σ₈ today. Better, take fσ₈ directly from CAMB at each best fit.
2. Fit the DESI DR2 full-shape / RSD likelihood in Cobaya if it is publicly available.
3. Once a ghost-free action exists (§6.2 open problem), compute G_eff(z) from its kinetic braiding. This is where a real signal across z_cross could appear.

### Test 6 (priority B/C): Gravitational-wave parity birefringence

- **Idea.** SU(2) tensor modes mix chirally with metric gravitational waves, so h_R and h_L propagate differently.
- **Status.** The size is set by a gauge-gravity mixing parameter that is not yet derived.
- **Method.** Compare with published LVK amplitude- and velocity-birefringence bounds from GWTC-3 / O4. At present this can only **bound** the mixing parameter, not falsify the model.
- **Future.** LISA and Cosmic Explorer become decisive once the amplitude is predicted.

### Test 7 (priority C): Sandage-Loeb redshift drift

The drift is Δv/Δt₀ = cH₀[1 − E(z)/(1 + z)]. Each model is evaluated at its own Planck + DESI + Dovekie best fit (after fixing the missing c in the script). The draft's figures are wrong on both counts below.

**Zero crossing:** z = 2.051 for ΛCDM and 2.087 for the vortex. This is a shift of **+0.04**, not the draft's 2.01 → 1.83.

**Drift over 10 years:**

| z | ΛCDM | Vortex | Difference |
|---|---|---|---|
| 0.30 | 2.13 cm/s | 1.85 cm/s | −14% |
| 0.51 | 2.64 cm/s | 2.45 cm/s | −7% |
| 0.71 | 2.72 cm/s | 2.64 cm/s | −3% |
| 0.93 | 2.54 cm/s | 2.54 cm/s | 0% |
| 1.32 | 1.83 cm/s | 1.92 cm/s | +5% |
| 1.48 | 1.46 cm/s | 1.56 cm/s | +7% |

The vortex is **lower only below z ≈ 0.9 and higher above it**. The draft's "8–12% lower over z = 0.5–1.5" is incorrect.

**Feasibility.** ELT-ANDES targets roughly cm/s precision over ~20 years at z ≈ 2–5, where the models differ by ≲ 0.1 cm/s per decade. SKA works at low z, where the difference is about 0.2–0.3 cm/s per decade. This is a long-term consistency check, not a near-term smoking gun.

### Summary table

| # | Test | Prediction | Falsified if | Priority |
|---|---|---|---|---|
| 0 | S³ radius vs flatness | T₀ ≈ 5.8–6.1 Gly gives Ω_k ≈ −6 | Unresolved: already excluded by Planck + BAO | **A, first** |
| 1 | Geometric a(T) | a → 0 at R₊, monotonic up to T₀ | No natural a(T) reaches z* ≈ 1090 | A/B |
| 2 | Locked z_cross | 0.300 ± 0.003, independent of a* | Model-free crossing outside a pre-registered window | A (DR3) |
| 3 | Free Ω_k | Ω_k ≤ 0 tolerated, a* stable | Ω_k > 0 at > 3σ | A |
| 4 | CMB birefringence | β ≠ 0, tomography ratio after deriving the coupling | Null EB at LiteBIRD level, once the coupling is fixed | B |
| 5 | fσ₈(z) | Background: ≤ 1% from ΛCDM; braiding: TBD | Full-shape data match ΛCDM to < 1% *and* a braiding prediction exists | A/B |
| 6 | GW birefringence | h_R ≠ h_L, amplitude TBD | Bounds only, until mixing is derived | B/C |
| 7 | Redshift drift | Zero crossing 2.09 vs 2.05 (ΛCDM) | ANDES precision is too low to decide | C |

---

## 4. Script status: `vortex_infall_and_tests.py`

**Fixed so far** (16 Nov 2026):

1. **Symbolic check:** the expected integrand was missing R_H (a unit error). SymPy also needed the assumption 1 − 4a*² > 0. The check now passes.
2. **Redshift drift:** it was missing the factor c (about 3 × 10⁵ too small).
3. **Best-fit values:** the vortex runs used ΛCDM H₀ values, and the ΛCDM curve used the vortex Ω_m. Each model now uses its own Dovekie best fit.
4. **Union3:** it now reports "n/a" instead of invented scales.

**Still to fix:**

- Change θ_LC to arctan(1/√V) and add χ_LC(T₀).
- Add Test 0 (implied Ω_k).
- Normalize fσ₈ at early times, or take it from CAMB.
- Read Ω_m, a* and H₀ directly from `planck_runs/*.minimum` instead of hard-coding them.

**New scripts to write:**

- `vortex_curvature_check.py`: Test 0, plus a scan of alternative S³-radius identifications.
- `vortex_scale_factor_map.py`: Test 1, comparing candidate a(T) definitions against the fitted E(z).
- `vortex_wz_reconstruction.py`: Test 2, using binned or GP w(z) on BAO + SNe.
- Ω_k-free Cobaya yaml files and a runner for Test 3, mirroring `run_planck_all.sh`.

---

## 5. Suggested order of work

1. **Test 0 and Test 1 together.** They are the same question: what is the physical scale of our S³, and how does it evolve? If neither has a consistent answer, the infall-clock section should go in v2 as a **documented negative result** (in the same spirit as the v1 metric audits), not as a success.
2. **Fix the script** (§4) and finalize the §4.3 text with the corrected metric factor, the 1/√V light cone and χ_LC.
3. **Test 3** (Ω_k free), reusing the existing Cobaya pipeline. It is about 4 × 3 minimizer runs.
4. **Test 2** reconstruction on current data, with the threshold set in advance.
5. **Test 5** with CAMB fσ₈.
6. **Tests 4 and 6:** write them up as open theoretical problems in §6.2, each with the specific coupling that needs deriving.
7. **Test 7:** a short paragraph stating the prediction and its long-term feasibility.

## 6. Citations to verify before v2

- **Cosmic birefringence:** Minami & Komatsu (2020); Eskilt & Komatsu (2022); the latest ACT DR6 / Planck PR4 analyses.
- **Redshift drift:** Sandage (1962); Loeb (1998); ELT-ANDES redshift-drift forecasts.
- **Curvature:** Planck 2018 (VI) and DESI DR2 constraints on Ω_k.
- **GW birefringence:** LVK GWTC-3 tests of GR (parity-violation bounds).
- **SU(2) tensor chirality:** chromo-natural inflation and gauge-flation literature (Adshead & Wyman 2012; Maleknejad & Sheikh-Jabbari 2013).

---

## 7. Results log

### 16 Nov 2026: tests completed

| Test | Script | Result |
|---|---|---|
| Infall clock (symbolic) | `vortex_infall_and_tests.py` | **Pass.** τ(T) = (R_H/2c)·arccos(...) holds with the consistent metric factor −R_H²T²/\|Δ\|. |
| 0: S³ radius vs curvature | `vortex_curvature_audit.py` | **No-go.** Options A, B and C all fail: Ω_k = −5.5 to −6.3 (A), about −2.4 (B), and C breaks the partition (τ₀ ≈ 0.27 instead of 0.69). |
| 1: conformal rescaling | `vortex_curvature_audit.py` §4 | **No-go.** The light-cone angle is fixed at 1.71–1.87 rad, so self-consistently Ω_k = −0.25 to −0.29 (about 120–150× too large). |
| 3: free Ω_k (Cobaya, 8 runs) | `vortex_planck_omk.py`, `run_omk_all.sh` | Ω_k = +0.0007 to +0.0018 (slightly open, never closed). Vortex + Ω_k beats ΛCDM + Ω_k by Δχ² = 3.7–7.8; a* falls to 0.41–0.43. Best fits only, minimizer noise about ±0.3. |
| 5: CMB-normalized growth (CAMB) | `vortex_camb_growth_test.py` | σ₈ is 1.4–1.6% higher, S₈ is 0.018–0.020 higher, and fσ₈ is 0.8–2.8% higher than ΛCDM. This pushes slightly against the weak-lensing S₈ values. |
| Likelihood table | `vortex_extract_likelihood_table.py` | The paper's χ² column is the pure likelihood χ², and all Δχ²/ΔAIC/ΔBIC values are reproduced. (An earlier claim that it included the prior was wrong.) |
| SU(2) isotropy in flat space | `vortex_su2_and_horosphere_audit.py` | **Pass:** zero shear for any curvature, with E·B ≠ 0. **But** the pure Yang-Mills stress tensor is traceless, so **w = 1/3**: it needs an axion or (FF̃)² term to act as dark energy. |
| Disformal map | same script | **Works only by construction.** With a free Ω(T) and a(T) it reproduces any FLRW model. The printed formula has a sign error (it needs +(Ω²−Ξ²)uu). |
| Enthalpy across z_cross | same script | **Correct:** 1 + w changes sign at 0.300. NEC violation is required; G₃ braiding is one ghost-free option, not the only one. |

### 16 Nov 2026: loop iteration 1

**Brane-world route (`vortex_brane_audit.py`).** Model our 3-space as a 3-brane at radius a(τ) in a 5D rotating bulk, so that H² = (κ²ρ/6)² − f(a)/a².

**Solves requirements 2, 3 and 4.**
- The brane radius *is* the scale factor. It grows, and it can be arbitrarily large, so |Ω_k| = (c/H₀a₀)² can be tiny.
- The bulk's Berger squashing on the brane falls as (R_H/a₀)⁴. It drops below 10⁻⁵ once a₀ ≳ 12 R_H (for a* = 0.445).
- So the brane picture removes the two hardest no-go results (curvature and isotropy) without fine-tuning.

**Cannot produce requirement 1 from geometry alone.** All the bulk terms are suppressed by |Ω_k|:
- curvature, a⁻², w = −1/3;
- dark radiation, a⁻⁴;
- spin, a⁻⁶, w = +1.

That gives |1 + w_eff| ≲ |Ω_k| ≤ 0.002, about 70× smaller than the vortex 1 + w₀ = 0.14.

**Consequence: a hybrid picture.** The brane in the rotating bulk provides the *arena* (scale factor, flatness, isotropy), and the dark energy must be a *field on the brane*.

**Lead to examine:**
- The 5D equal-spin Myers-Perry bulk has isometry U(2) = SU(2) × U(1).
- An SU(2) gauge sector on the brane, tied to that bulk isometry, would connect the black hole's spin to the chiral SU(2) condensate that already passed the isotropy test.
- It still needs an axion or (FF̃)² term to reach w ≈ −1 (see the SU(2) result above).

**Full-Planck free-ratio profile (running, `vortex_ratio_profile_planck.py`).** χ²(r) for r = wₐ/(1+w₀) fixed on the grid {0, −1.5, −3, −4.33, −6, −9, −15}, Planck + DESI + DES-Dovekie.
- Prior hint: the w₀wₐ best fits already give r = wₐ/(1+w₀) = −3.73 (Dovekie), −3.98 (Pantheon+), −3.23 (Union3) and −2.99 (no SNe).
- The vortex prediction is −4.33, so the data's free ratio lands close to it.

### 16 Nov 2026: loop iteration 2

**SU(2) dark-energy actions obey the null energy condition (SymPy check).** With E = ψ̇ + Hψ and B = gψ²:

| Action | ρ + p | Can it cross w = −1? |
|---|---|---|
| Chromo-natural (SU(2) + axion, χFF̃ coupling) | χ̇² + 2(E² + B²) ≥ 0 | No |
| Gauge-flation / gaugessence (YM + κ(FF̃)²) | 2(E² + B²) ≥ 0 (the κ term has w = −1 and cancels in ρ + p) | No |

**No-go:** the standard SU(2) dark-energy actions give w ≥ −1 at all times. They can explain today's quintessence-like w₀ ≈ −0.86, but **not the phantom phase at z > 0.30**. The phantom phase must come from somewhere else:
- G₃ braiding;
- non-minimal coupling to gravity;
- or an energy exchange (see the next lead).

**New lead: energy transfer from matter, with possible cosmologically coupled black holes.** Suppose matter converts into a vacuum-like component (w = −1), at rate Q. Then:
- If the analysis normalizes matter **today** (ρ_m ∝ a⁻³ from Ω_m0), the inferred DE density obeys dρ_eff/d ln a = −3M/a³ ≤ 0 (M = comoving matter converted later). It never looks phantom.
- If matter is **anchored early by the CMB**, as in our Planck fits, dρ_eff/d ln a = +3(M_early − M)/a³ ≥ 0. Conversion *looks phantom*.

A possible combined picture:
1. **True DE:** an SU(2) condensate with w ≥ −1 (quintessence-like today, isotropic, chiral).
2. **Plus matter-to-vacuum conversion** concentrated at z ≳ 0.3. This produces the apparent phantom phase, and the crossing happens where the conversion fades.

This connects to the "universe inside a black hole" theme: cosmologically coupled black holes (Farrah et al. 2023; Croker et al. 2024 report that this can reproduce the DESI w(z) trend — **verify these citations**). Black-hole formation follows the cosmic star-formation history, which peaks at z ≈ 2.

**Next:** compute the conversion history Q(z) that the vortex E(z) requires (for a chosen w ≥ −1 true component), and compare its shape with the Madau–Dickinson star-formation-rate density.

**Conversion history required by the vortex fit (`vortex_conversion_history.py`, Dovekie fit, minimal conversion).**

**What works:**
- A NEC-respecting dark energy plus matter-to-DE conversion reproduces the vortex E(z) exactly.
- The **true DE** comes out as a textbook **thawing field**: w = −1.000 for z ≥ 1, then −0.990 (z = 0.5), −0.956 (z = 0.3) and −0.844 (z = 0). An SU(2)-axion condensate can be thawing, so this is compatible with the SU(2) route.
- The **conversion rate** peaks at **z = 1.46** (half-maximum range z = 0.85–3.48) and stops at z = 0.69. The cosmic star-formation-rate density (Madau & Dickinson 2014) peaks at **z = 1.86** over a similar range.
- The apparent "phantom crossing" is then simply the epoch when the conversion ends and the thawing field takes over.

**What doesn't:**
- **The budget is too large for astrophysics.** The total converted is 0.0153 ρ_crit = **5.0% of Ω_m**, about 30% of all baryons and roughly 5× the total stellar mass ever formed (Ω_* ≈ 0.003).
- So ordinary accretion onto astrophysical black holes **cannot** supply it. It would need either:
  - a **dark-sector conversion** (dark matter → DE, with a rate following structure formation);
  - or cosmologically coupled black-hole mass growth that does not consume matter. That changes the decomposition and needs its own calculation.

**Epicycle warning.** Each added ingredient (brane, SU(2)-axion, conversion) adds freedom. The vortex law was interesting *because* it locks wₐ/(1+w₀) = −3/(1 − Ω_m) with one parameter. A composite model only counts as an explanation if it **predicts** that ratio (and z_cross = 0.300). Otherwise it is a reinterpretation.

**Next test:** does a conversion rate tied to structure formation, Q ∝ ψ_SFRD(z) with a single amplitude, combined with a thawing field, naturally land on r ≈ −4.3? If it does, the conversion picture *explains* the locked ratio instead of absorbing it.

### 16 Nov 2026: loop iteration 3

**Full-Planck profile likelihood of the slope ratio (Planck + DESI DR2 + DES-Dovekie).** Two passes: the large-|r| points were rerun from w₀ ≈ −1 with 4 restarts, and the best χ² of the two passes is kept.

| r = wₐ/(1+w₀) | 0 | −1.5 | −2.25 | −3.0 | **−3.73** | **−4.33 (vortex)** | −5 | −6 | −9 | −15 |
|---|---|---|---|---|---|---|---|---|---|---|
| Δχ² from minimum | 11.55 | 9.84 | 5.86 | 1.57 | **0** | **1.88** | 4.71 | 7.51 | 10.55 | 12.21 |

- **Measured ratio:** a quadratic fit near the minimum gives r = **−3.69 ± 0.61**. The vortex prediction, −3/(1 − Ω_m) = −4.33, lies **1.0σ** away. **This is a success for the locked ratio**: the data, free to choose any ratio, land on the vortex value within 1σ.
- **Equivalent crossing redshift.** In CPL, every line through the ΛCDM point corresponds to a crossing at z_cross = −1/(r + 1). The data give **z_cross = 0.37 (+0.11/−0.07)**, against the predicted 0.300.
- **Ratios far from −3.7 are disfavoured.** Constant w (r = 0) has Δχ² = 11.6. Ratios of about −1.5, typical of simple thawing models, have Δχ² ≈ 9.8 (about 3σ). The large-|r| end returns to ΛCDM, as expected.
- **Caveats:** minimizer noise is about ±0.3 in χ². This is one SN sample, and best fits only. MCMC chains would give a proper interval.
- Script: `vortex_ratio_profile_planck.py`, runners `run_ratio_profile.sh` and `run_ratio_profile2.sh`; outputs in `planck_runs/ratio/`.

**Conversion + thawing: does it predict the ratio? (`vortex_conversion_ratio_scan.py`)**
- **Setup:** conversion following the Madau–Dickinson star-formation history, with amplitude A, plus thawing DE w_x = −1 + ε a³. The fitted CPL ratio over A = 0.005–0.03 and ε = 0.05–0.3 spans **r = −1.8 to −6.7**.
- **It accommodates the data but does not predict the ratio.** It needs a specific relation between A and ε; r ≈ −4.2 needs A ≈ 0.015 with ε ≈ 0.1. With two amplitudes it is *less* predictive than the one-parameter vortex law.
- **Lead:** a mechanism in which the conversion *drives* the thawing (the injected energy kicks the field) would tie A to ε. That could produce a lock, and is worth one dedicated calculation.

**S₈ against weak lensing (CAMB values from iteration 1; check the survey numbers before quoting).**

| Survey | S₈ | ΛCDM (0.809) | Vortex (0.827) |
|---|---|---|---|
| DES Y3 3×2pt | 0.776 ± 0.017 | +1.9σ | **+3.0σ** |
| HSC Y3 shear | 0.769 (+0.031/−0.034) | +1.3σ | +1.9σ |
| KiDS-Legacy | 0.815 (+0.016/−0.021) | −0.3σ | +0.7σ |

- **This is a genuine weak point.** The vortex model sharpens the tension with DES Y3, but it is fine with the newest KiDS result.
- **Possible fix inside the theory:** a growth-suppressing perturbation sector (G₃ braiding modifies G_eff), or dark-matter → DE conversion. The latter removes clustering matter after z ≈ 1.5, which **lowers σ₈**. This is something the conversion picture could solve.
- **Next:** quantify how much the conversion picture lowers S₈.

**Conversion lowers S₈ at a fixed expansion history (`vortex_conversion_s8.py`).**

**Setup.** The minimal conversion takes 5.0% of matter (clustering Ω_m today: 0.3072 → 0.2919). Uniform per-particle decay leaves the dark-matter contrast equation unchanged and shrinks only the clustering source.

**Result:**
- **σ₈:** 0.817 → **0.806** (ratio 0.986).
- **S₈:** **0.827 → 0.795**, below ΛCDM's 0.809.
- **Growth rate f:** 0.750 → 0.735 at z = 0.5, and 0.880 → 0.869 at z = 1.

**Against weak lensing:** +1.1σ from DES Y3 (it was +3.0σ), −1.0σ from KiDS-Legacy, and +0.8σ from HSC Y3.

**Second problem solved by the same ingredient.** The conversion that produces the apparent phantom phase also turns the model's S₈ weakness into a mild *improvement* over ΛCDM. That is a non-trivial cross-check: nothing was tuned for S₈.

**Caveats:**
- The background is kept identical by construction. In a real fit, Planck lensing and RSD would respond to the lower clustering, so this needs a proper Boltzmann treatment (CLASS/CAMB with interacting DM → DE: CAMB has no built-in interacting module; CLASS forks such as `class_idm` or a custom fluid could be used).
- Baryons are assumed not to convert.
- It needs a dark-sector mechanism for the 5% conversion.

### 16 Nov 2026: loop iteration 4

**One-coupling lock test: coupled quintessence (`vortex_coupled_lock.py`).**

**Setup.** Dark-matter mass m ∝ e^(−βφ) (Amendola 2000). One coupling both *converts* dark matter into the field and *drives* its thawing. The field obeys the null energy condition and has no ghost. Matter is anchored early, as in the Planck fits, which makes the inferred DE look phantom.

| Case | Parameters | r = wₐ/(1+w₀) | z_cross |
|---|---|---|---|
| Uncoupled thawing (β = 0, exponential V) | λ | −1.4 (any λ) | ≈ 2.4 (no crossing in range) |
| **Coupled, flat potential** | **β only** | **−5.76 (β → 0) to −5.1 (β = 0.05) to −4.5 (β = 0.07)** | **0.21–0.29** |
| Coupled, exponential V | β, λ | −1.7 to −4.5 (tunable) | 0.28–1.4 |

**What this shows:**
1. **Ordinary quintessence cannot give the observed ratio** (r ≈ −1.4, about 3.7σ from the data's −3.69 ± 0.61).
2. **A physical, ghost-free, one-parameter lock exists.** With a flat potential, 1+w₀ and wₐ both scale as β², so their ratio is β-independent: r → −5.76. At β ≈ 0.05 (the Planck-allowed edge) it gives w₀ = −0.889 and wₐ = −0.566, close to the vortex fit's (−0.863, −0.594). It converts 3% of dark matter, crosses at z ≈ 0.24, and the conversion also lowers S₈ (see iteration 3).
3. **But its lock has the wrong value and the wrong structure.** It barely depends on Ω_m (−5.76 to −5.72 for Ω_m = 0.25–0.37), whereas the vortex value is −3/(1 − Ω_m). The data prefer the vortex value. The coupled lock lies 3.4σ (small β) or 2.3σ (β = 0.05) from the measured ratio; the vortex lies 1.0σ away.
4. **An exponential potential can be tuned to the vortex value** (β = 0.05, λ ≈ 0.4), but that uses two parameters, so it is no longer a lock.

**Where this leaves the theory.** Coupled quintessence is the first *action-based* route that reproduces the vortex phenomenology qualitatively, with:
- a locked ratio;
- an apparent phantom crossing at z ≈ 0.25 with no ghost;
- a lower S₈;
- one parameter.

It misses the precise value. **The vortex law remains the better-fitting one-parameter law.**

**Lead connecting back to the black hole picture.** In a braneworld, the brane's position in the bulk (the *radion*) is a scalar that couples conformally to the matter trace. That is exactly an Amendola-type coupling.

**Next theory question:** what modification of the flat coupled model turns the constant −5.76 into −3/(1 − Ω_m)? Candidates:
- a coupling that depends on the field (β(φ));
- coupling to the *total* matter trace including baryons (screened);
- a potential set by the bulk geometry (V(φ) from the brane's position in a Myers-Perry bulk, which brings in R_H and a*).

**Practical note:** a real Planck fit of coupled quintessence needs CLASS with an interacting-DE module (CAMB has none). That's a bigger job, to plan separately.

### 16 Nov 2026: loop iteration 5

**Model-independent w(z) reconstruction (`vortex_wz_reconstruction.py`).**

**Setup.** Piecewise-constant w in 5 bins over z = 0–2.5, sampled with emcee (40 walkers × 6000 steps) on the compressed likelihood: SNe + DESI DR2 + Planck distance priors + cosmic chronometers. Autocorrelation times are about 90–160 steps, so the chains are usable but should be run longer before quoting.

| Bin | Dovekie: w (68%) | Pantheon+: w (68%) | Vortex |
|---|---|---|---|
| 0.0–0.2 | −0.82 [−0.90, −0.74] | −0.95 [−1.02, −0.88] | −0.92 |
| 0.2–0.4 | −1.27 [−1.45, −1.10] | −1.00 [−1.17, −0.81] | −1.00 |
| 0.4–0.7 | **−0.63** [−0.83, −0.43] | **−0.72** [−0.94, −0.51] | −1.07 |
| 0.7–1.2 | −1.48 [−1.74, −1.22] | −1.58 [−1.85, −1.31] | −1.15 |
| 1.2–2.5 | −1.24 [−1.79, −0.85] | −1.13 [−1.66, −0.76] | −1.25 |

**Goodness of fit against the binned posterior (full covariance, 5 bins):**

| Model | Dovekie χ² | p | Pantheon+ χ² | p |
|---|---|---|---|---|
| Vortex | 6.16 | 0.29 | 6.21 | 0.29 |
| ΛCDM | 12.71 | 0.026 | 10.84 | 0.055 |

**Successes:**
- With no CPL shape assumed, ΛCDM is disfavoured at about 2σ.
- The vortex curve is fully acceptable (p = 0.29 with both SN samples).
- The free-form reconstruction prefers the vortex over ΛCDM by Δχ² = 6.6 (Dovekie) and 4.6 (Pantheon+), in line with the parametric fits.

**Not yet seen.** The data do *not* show a clean single crossing at z ≈ 0.3. Instead they oscillate: the 0.4–0.7 bin sits *above* −1 (vortex pull −2.2σ for Dovekie, −1.7σ for Pantheon+), and the bins either side are phantom. That bin covers the DESI LRG measurements at z_eff ≈ 0.51, a known feature of the DESI data. The probability of the full vortex pattern (w > −1 below z = 0.2 *and* w < −1 in both the 0.4–0.7 and 0.7–1.2 bins) is 0.02–0.05. **Test 2 (the crossing redshift) stays open, for DESI DR3.** A smoother reconstruction (correlated-bin prior or Gaussian process) would reduce the bin-to-bin oscillation.

**MCMC chains** (vortex, Planck + DESI + Dovekie). These are 6 independent chains, so R−1 above is reported per chain (split-chain) and is still 0.5–7 after about 1,000–1,400 accepted steps. They are early: the proposal is still being learned. Keep them running.

**Problem not solved by the vortex law: H₀.** The vortex fits give H₀ = 68.1, slightly *lower* than ΛCDM's 68.3, so the law does not ease the H₀ tension with SH0ES (about 73). Say so explicitly in v2.

### 16 Nov 2026: loop iteration 6

**Coupled quintessence with λ = 8β: a one-parameter action that tracks the vortex lock** (`vortex_coupled_relation.py`, `vortex_cq_match.py`).

**1. Finding the relation.** Within coupled quintessence (dark-matter coupling β, exponential potential V₀e^(−λφ)), the λ that reproduces the vortex ratio −3/(1 − Ω_m) satisfies λ/β → **7.86, 8.17 and 8.26** as β → 0, for Ω_m = 0.28, 0.31 and 0.34. That is nearly constant, ≈ 8.

**2. Testing λ = 8β exactly.** With λ fixed to 8β, the CPL-projected ratio (fitted over 0 < z < 2.5) is:

| Ω_m | 0.26 | 0.29 | 0.31 | 0.33 | 0.36 |
|---|---|---|---|---|---|
| r (β = 0.02) | −3.93 | −4.20 | −4.36 | −4.49 | −4.66 |
| −3/(1 − Ω_m) | −4.05 | −4.23 | −4.35 | −4.48 | −4.69 |

It agrees to within 1% for Ω_m = 0.29–0.36, **Ω_m dependence included**. It is about 3% off at β = 0.05, which gives (w₀, wₐ) = (−0.870, −0.550) against the vortex fit's (−0.863, −0.594).

**3. Caveat from the full history.** The CQ effective w(z) is *not* close to linear in a:

| z | 0 | 0.3 | 0.5 | 1.0 | 1.5 | 2.0 | 3.0 |
|---|---|---|---|---|---|---|---|
| w_CQ (β = 0.05) | −0.980 | −0.999 | −1.013 | −1.063 | −1.145 | −1.286 | −2.09 |
| w_vortex | −0.863 | −1.000 | −1.061 | −1.160 | −1.219 | −1.259 | −1.308 |
| E_CQ/E_vortex − 1 | 0 | −1.09% | −0.64% | +0.38% | +0.54% | +0.35% | −0.12% |

- The two share the **instantaneous crossing** (z ≈ 0.31–0.32 against 0.300).
- They share the CPL-projected (w₀, wₐ) and its ratio.
- Their **shapes differ**: CQ stays near −1 at low z and goes steeply phantom at high z (because ρ_eff is small there).
- E(z) differs by at most about **1.1%** (at z ≈ 0.2–0.3), roughly DESI's per-bin precision. So the "lock" agreement lives in the CPL projection, and the data may or may not tell the two apart.

**Interpretation.** If it survives a real fit, the vortex law would be the **CPL-level summary of a ghost-free coupled scalar** whose potential slope is tied to its dark-matter coupling by λ = 8β. Its phantom phase is only apparent, and it lowers S₈. The black-hole "spin" a* would map onto the coupling, since 1 + w₀ ∝ β² and 1 + w₀ = (1 − Ω_m)a*² imply a* ∝ β.

**Open: why 8?**
- A Jordan-frame cosmological constant with dark-matter conformal coupling A = e^(−βφ) gives V = A⁴Λ, i.e. λ = **4β**. So λ = 8β needs V ∝ A⁸, or a different coupling convention.
- **Lead:** look for a higher-dimensional reduction (a brane radion, or a 5D → 4D modulus) where the potential exponent is twice the matter-coupling exponent. That would tie this back to the 4D/5D black-hole picture.

**Next:** fit CQ (λ = 8β) to the data, scanning χ²(β) with the compressed likelihood using a tabulated E(z). Then compare its χ² with the vortex law's. If competitive, plan a CLASS implementation for full Planck.

### 16 Nov 2026: loop iteration 7

**Data test of coupled quintessence with λ = 8β (`vortex_cq_fit.py`, `run_cq_fit.sh`).**

**Setup.** The compressed likelihood (DES-Dovekie + DESI DR2 + Planck distance priors + cosmic chronometers), with E(z) from the field ODE. Validation: at β = 0 the code reproduces ΛCDM's χ² to 0.01.

| Model | χ² | Δχ² vs ΛCDM | Extra parameters | H₀ |
|---|---|---|---|---|
| ΛCDM | 1652.72 | 0 | 0 | 68.08 |
| CQ, λ = 8β, β = 0.02 / 0.03 / 0.04 / 0.05 / 0.06 / 0.07 | 1651.74 / 1650.82 / 1650.10 / 1650.10 / 1651.46 / 1654.87 | +1.0 / +1.9 / +2.6 / +2.6 / +1.3 / −2.1 | 1 | 68.2–69.9 |
| **CQ, λ = 8β, best (β = 0.045)** | **1649.98** | **+2.74** | 1 | **68.82** |
| **Vortex law** | **1645.73** | **+6.99** | 1 | 67.95 |

**Verdict.** The coupled model captures only about **40%** of the vortex improvement (Δχ² 2.7 against 7.0). The data prefer the vortex shape: w₀ ≈ −0.86 *today* with a linear drift in a. CQ stays near w ≈ −1 at low z (instantaneous w₀ ≈ −0.98). So **CQ with λ = 8β is not the explanation**, even though its CPL projection matched. Lesson: matching (w₀, wₐ) after projection is not enough; the shape at z < 0.5 matters.

**Something CQ does better.** It *raises* H₀ (68.8 at the best fit, and up to 69.4 at β = 0.06), whereas the vortex law lowers it (67.95). A hybrid could ease the H₀ tension slightly, but that is a minor effect.

**Where the vortex preference comes from** (full-Planck minima, Δχ² = ΛCDM − vortex):

| Data | BAO | CMB total | (lowℓ TT / lowℓ EE / plik / lensing) | SN | Ω_m (ΛCDM → vortex) |
|---|---|---|---|---|---|
| Pantheon+ | +1.45 | +5.70 | (−0.50 / +0.17 / +5.31 / +0.73) | +2.56 | 0.302 → 0.307 |
| DES-Dovekie | +2.15 | +4.60 | (−0.57 / +0.16 / +4.30 / +0.72) | +4.76 | 0.303 → 0.307 |
| Union3 | +1.32 | +5.20 | (−0.85 / +0.34 / +4.92 / +0.79) | +3.86 | 0.303 → 0.308 |
| No SNe | +0.70 | +5.31 | (−0.77 / +1.25 / +4.49 / +0.34) | 0 | 0.301 → 0.308 |

**Reading.** Half or more of the gain is in **high-ℓ Planck (plik, +4.3 to +5.3)**:
- In ΛCDM, DESI BAO pulls Ω_m down to about 0.302, below what Planck alone prefers.
- The vortex dark energy lets Ω_m relax to about 0.307, which relieves the **Planck–DESI tension**. That is the same mechanism behind DESI's own w₀wₐ signal.
- The supernovae add +2.6 to +4.8.

**For v2:** say plainly that the vortex law's preference is the DESI dynamical-DE signal, expressed through one locked parameter. Its specific merit over w₀wₐ is the **locked ratio** (measured r = −3.69 ± 0.61, against the predicted −4.33), not a larger Δχ².

### 16 Nov 2026: loop iteration 8

**MCMC posterior for the vortex law** (Planck 2018 + DESI DR2 + DES-Dovekie; `vortex_mcmc_planck.py`, summary in `vortex_mcmc_summary.py`).

**Setup.** 6 independent chains, about 2,800–3,400 samples each after 30% burn-in. Between-chain Gelman–Rubin R−1 is 0.006–0.028 for all parameters. The chains are stopped but resumable (`resume: True`).

| Parameter | Mean | 68% | 95% |
|---|---|---|---|
| a* | 0.409 | [0.341, 0.478] | [0.217, 0.497] (upper edge = prior limit 0.5) |
| Ω_m | 0.3067 | [0.3029, 0.3103] | [0.2994, 0.3141] |
| H₀ | 68.12 | [67.84, 68.40] | [67.57, 68.67] |
| σ₈ | 0.816 | [0.810, 0.822] | [0.805, 0.828] |
| S₈ | 0.825 | [0.817, 0.834] | [0.808, 0.842] |
| w₀ (derived) | −0.881 | [−0.919, −0.842] | [−0.968, −0.829] |
| wₐ (derived) | −0.517 | [−0.686, −0.349] | [−0.742, −0.142] |

**What the posterior shows:**
- **a* is clearly non-zero:** P(a* < 0.05, i.e. close to ΛCDM) = 0.001.
- **The locked ratio is sharply fixed** by Ω_m: −3/(1 − Ω_m) = −4.328 ± 0.023. The model's prediction is effectively parameter-free, while the data's free ratio is −3.69 ± 0.61.
- **The trapping bound** a* ≤ √(Ω_m(1 − Ω_m)) ≈ 0.461 is violated with posterior probability **0.27**. Under the (T₀/R_H)² = Ω_m partition, about a quarter of the posterior lies beyond R₋. This is consistent with the Union3 issue (requirement 6), and is softer than the best fits suggested.
- **S₈ = 0.825 ± 0.009** confirms the CAMB estimate: 2.6σ above DES Y3 (combined error) and 0.4σ above KiDS-Legacy. The conversion picture's S₈ = 0.795 (iteration 3) remains the possible fix.

**Running:** a ratio-profile robustness check on Planck + DESI with **Pantheon+** and with **Union3** (`run_ratio_profile3.sh`).

### 16 Nov 2026: loop iteration 9

**Robustness of the measured slope ratio across supernova samples** (full Planck + DESI DR2; `run_ratio_profile3.sh`). Values are Δχ² from each combination's minimum (including the free w₀wₐ fit).

| r | −2.25 | −3.0 | −3.73 | **−4.33 (vortex)** | −5.0 | −6.0 | Best r (quadratic) | z_cross |
|---|---|---|---|---|---|---|---|---|
| Pantheon+ | 5.37 | 1.49 | 0.00 | **1.05** | 2.82 | 4.32 | −3.83 ± 0.70 | 0.35 |
| DES-Dovekie | 5.86 | 1.57 | 0.00 | **1.88** | 4.71 | 7.51 | −3.69 ± 0.61 | 0.37 |
| Union3 | 7.37 | 0.57 | 2.60 | **6.17** | 8.70 | 11.19 | −3.44 ± 0.56 | 0.41 |

**Distance of the vortex ratio from the best ratio, read directly from Δχ²** (the profiles are not exactly parabolic, so σ ≈ √Δχ² is the honest number):

| SN sample | Δχ² | Distance |
|---|---|---|
| Pantheon+ | 1.05 | **1.0σ** |
| DES-Dovekie | 1.88 | **1.4σ** (iteration 3 quoted "1.0σ" from the quadratic width; 1.4σ is the correct figure) |
| Union3 | 6.17 | **2.5σ** |

**What this shows:**
- **Robust:** all three samples prefer r ≈ −3.4 to −3.8, i.e. crossing at z ≈ 0.35–0.41. Constant w and simple thawing ratios (|r| ≲ 2) are disfavoured in every sample.
- **Vortex lock (−4.33):** acceptable with Pantheon+ and Dovekie (1.0–1.4σ), and **in mild tension with Union3 (2.5σ)**. Union3 is also the sample whose best-fit a* falls beyond R₋ (requirement 6). So Union3 consistently prefers a slightly shallower ratio and a larger 1 + w₀ than the lock allows.
- **The data's preferred crossing (0.35–0.41) is a bit later than the locked z_cross = 0.300.** This is the same statement in a different form, and it is worth tracking with DESI DR3.


---

## 8. Loop summary and next steps (16 Nov 2026, after 9 research iterations)

### What now stands as success

1. **The locked slope ratio is supported by the data.**
   - Fitting the ratio freely, full Planck + DESI DR2 + SNe gives r = wₐ/(1+w₀) ≈ −3.4 to −3.8 with every SN sample.
   - The vortex value −3/(1 − Ω_m) = −4.33 lies 1.0σ (Pantheon+), 1.4σ (Dovekie) and 2.5σ (Union3) away.
   - Simple thawing quintessence (r ≈ −1.4) and constant w are disfavoured at about 3σ in all samples.
2. **The posterior is clean.** a* = 0.41 ± 0.07 (MCMC, Dovekie), with P(a* < 0.05) = 0.001, and the ratio is fixed to ±0.02.
3. **It survives free curvature** (Ω_k ≈ +0.001, never closed), still beating ΛCDM + Ω_k by Δχ² = 3.7–7.8.
4. **Free-form w(z):** ΛCDM is disfavoured at about 2σ and the vortex curve fits well (p = 0.29).
5. **The brane-world arena** solves the curvature, isotropy and scale-factor requirements without tuning (squashing ∝ (R_H/a₀)⁴).
6. **Matter → DE conversion** (5% of matter, peaking at z ≈ 1.5) reproduces the vortex history with a non-phantom true DE that is a thawing field. It also lowers S₈ from 0.825 to 0.795.

### What failed (keep as documented constraints)

- **Geometry:** S³ radius = T, conformal rescaling and the disformal map (by construction) all fail on curvature. Metric frame-dragging squashes the sky.
- **SU(2) actions:** pure Yang–Mills has w = 1/3; SU(2) + axion and gauge-flation obey the null energy condition, so they cannot cross w = −1.
- **Brane bulk terms** contribute at most 0.002 to 1 + w, so dark energy has to be a field on the brane.
- **Coupled quintessence:** the flat potential locks at r = −5.76, independent of Ω_m. With λ = 8β it tracks the CPL lock, but fits worse than the vortex law (Δχ² 2.7 against 7.0) because its w stays near −1 at low z.
- **Union3** prefers a shallower ratio (2.5σ) and puts a* beyond R₋. The trapping bound is violated with posterior probability 0.27 (Dovekie).

### Open weaknesses to state in v2

- **S₈ = 0.825 ± 0.009**, about 2.6σ above DES Y3 (fine against KiDS-Legacy).
- **H₀ is not eased** (68.1).
- **The preference is largely the known Planck–DESI Ω_m tension:** high-ℓ Planck contributes +4.3 to +5.3 of the Δχ².

### Recommended next steps (in priority order)

1. **[Done 16 Nov 2026: no-go for the SFRD-shaped, w > −1 version. Full Planck lensing rejects the lower clustering; see the end of §7.]** **Interacting dark sector in a Boltzmann code** (CLASS fork, or a custom fluid in CAMB). This tests the conversion picture against full Planck, including lensing, and checks the S₈ fix properly. It is the most promising physical route: it explains the apparent phantom phase, keeps the true DE ghost-free, and lowers S₈. **Key test:** can a *single* mechanism (for example, conversion that drives the field) reproduce the vortex lock, not just host it?
2. **[Partly done 17 Nov 2026: the lock emerges as the CPL projection of the depth law w = −1 + a*²[1 − Ω_m(1+z)³], which also fits better; see the end of §7.]** **Theory: why the slope ratio is −3/(1 − Ω_m).** The data now support this specific relation. A derivation is the single most valuable theoretical result. Leads:
   - a brane radion whose potential is set by its position in the Myers–Perry bulk;
   - a field-dependent coupling β(φ).
3. **Union3 tension:** check whether it is driven by the Union3 calibration (it is the most different sample) or points to a real departure from the lock.
4. **DESI DR3:** pre-register the prediction now. The model gives r = −4.33 ± 0.02 and z_cross = 0.300 ± 0.003; the data currently give r ≈ −3.4 to −3.8, i.e. z_cross ≈ 0.35–0.41. The model is falsified if DR3 pins r above −3.5 at more than 3σ.
5. **For the v2 paper:**
   - present the law as the result, with the locked ratio and its free-ratio test as the key evidence;
   - add the no-go results as a "Constraints on the geometric interpretation" section;
   - add the brane + field + conversion picture as the open route;
   - fix the metric-factor unit error and the light-cone 1/√V error.

### 16 Nov 2026: interacting dark sector in a Boltzmann code (follow-up to §8 step 1)

**Implementation.** Modified CLASS v3.4.2 (`class_ide/`; see `class_ide/README_IDE.md`):
- cdm converts into a non-phantom dark-energy fluid at rate Γ(a) ∝ star-formation-rate shape;
- the energy transfer runs along the cdm velocity (Valiviita, Majerotto & Maartens 2008);
- the full background and the perturbations are both modified;
- a shooting loop closes the budget (H(z=0) = H₀ to 10⁻¹⁰).

**Validation:** switched off, it reproduces unmodified CLASS (C_ℓ to 10⁻⁸ of scale, P(k) to 3×10⁻⁶).

**Full-Boltzmann S₈ check at a fixed expansion history (`vortex_ide_class_match.py`).** Fitting (Γ, w₀_fld, wₐ_fld) to the vortex H(z) at the Dovekie MCMC means:

| | σ₈ | S₈ | Clustering Ω_m today | fσ₈ (z = 0.3 / 0.5 / 1.0) |
|---|---|---|---|---|
| Vortex (all matter clusters) | 0.816 | 0.825 | 0.307 | 0.467 / 0.472 / 0.437 |
| Conversion with the same H(z) (to 0.35%) | 0.802 | **0.777** | 0.282 | 0.448 / 0.455 / 0.427 |

**Result:**
- **Confirmed with full perturbations:** conversion lowers S₈ by about 0.05, to 0.777, which is right on DES Y3 (0.776).
- The match needs **9.7%** of cdm converted, with ide_Gamma = 0.24, w₀_fld = −0.90 and w(a → 0) → −0.999. The fluid presses against the w > −1 bound, so a CPL fluid needs more conversion than the earlier 5% (which used a free thawing shape).

**Caveat on fixed σ₈ comparisons.** At *fixed fluid w*, switching conversion on *raises* σ₈ slightly (0.789 → 0.793), because the fluid starts smaller. The S₈ reduction holds at a fixed *expansion history*, which is what the data constrain. Only a full fit settles it.

**Running:** full Planck 2018 + DESI DR2 + SN minimizations, all in the same modified CLASS (`vortex_planck_class.py`, `run_class_fits.sh`): ΛCDM, the vortex law (PPF fluid), and the conversion model (3 extra parameters: Γ, w₀_fld and dw = 1 + w₀ + wₐ), each with DES-Dovekie and with Pantheon+. Each evaluation takes about 8 s, so expect 1–4 hours.

**Full-Planck fits in the modified CLASS, first results.**

| Data | Model | χ² | Δχ² vs ΛCDM (CLASS) | CAMB Δχ² | H₀ | σ₈ |
|---|---|---|---|---|---|---|
| Planck + DESI + Dovekie | ΛCDM | 2663.02 | 0 | 0 | 67.98 | 0.807 |
| | Vortex | 2651.40 | **+11.62** | +11.52 | 68.13 | 0.817 |
| Planck + DESI + Pantheon+ | ΛCDM | 2433.97 | 0 | 0 | 68.00 | 0.806 |
| | Vortex | 2424.46 | **+9.51** | +9.71 | 68.04 | 0.817 |

- **CLASS reproduces the CAMB results** to ±0.2 in Δχ² (a* = 0.427 and 0.410). This cross-checks the original paper with an independent Boltzmann code.
- **The first conversion-model fits failed** in BOBYQA (singular interpolation matrix). Above Γ ≈ 0.5 the conversion would supply more energy than all of today's dark energy, so CLASS's shooting has no solution, and that wall broke the minimizer. Rerunning with Γ ≤ 0.45 and a start at the background-matched point.

**Cost of the S₈ reduction.** At the background-matched point (Γ = 0.241, w₀_fld = −0.899, dw = 0.001, vortex best-fit Planck parameters), χ² = 2669.15, i.e. **+17.8 above the vortex law**:
- Planck lensing +5.0 (13.6 against 8.6);
- plik +7.7;
- low-ℓ TT +4.5.

Planck CMB lensing prefers the higher clustering amplitude. The conversion's S₈ fix therefore pays a price inside Planck itself, unless re-optimizing the other parameters (the run in progress) absorbs it.

**Conversion-model reruns: not converged.** Both BOBYQA runs again stopped with a singular-matrix error, near their starting point.
- Dovekie: χ² = 2667.59 (Γ = 0.223, w₀_fld = −0.883, wₐ_fld = −0.113, σ₈ = 0.796).
- Pantheon+: χ² = 2440.91 (Γ = 0.228).

Both are **above ΛCDM**, which a converged fit cannot be, since the model contains an almost-ΛCDM limit (Γ = 0, w → −0.999). **These numbers are not results.**

Now running a **profile over fixed Γ** (0, 0.08, 0.15, 0.22, 0.30 for Dovekie; 0, 0.15, 0.22 for Pantheon+), with dw sampled in log₁₀ so the w → −1 edge is smooth. Fixing Γ removes the shooting wall from the minimizer's space. Script: `run_class_ide_profile.sh`.

**Conversion-model profile, converged (full Planck 2018 + DESI DR2 + SN, modified CLASS, Γ fixed per run).**

| Data | Model | lowℓ TT | lowℓ EE | plik | lensing | BAO | SN | **χ²** | Δχ² vs ΛCDM |
|---|---|---|---|---|---|---|---|---|---|
| Dovekie | ΛCDM | 22.82 | 396.17 | 584.73 | 8.99 | 16.43 | 1633.90 | **2663.02** | 0 |
| | Vortex | 23.20 | 396.26 | 582.10 | 8.56 | 11.14 | 1630.14 | **2651.40** | **+11.62** |
| | Conversion, Γ = 0 | 22.27 | 396.29 | 589.81 | 10.56 | 12.41 | 1630.53 | 2661.88 | +1.14 |
| | Γ = 0.08 | 23.94 | 396.13 | 588.04 | 10.97 | 13.34 | 1630.48 | 2662.90 | +0.12 |
| | Γ = 0.15 | 24.86 | 396.03 | 588.74 | 12.11 | 10.77 | 1630.36 | 2662.86 | +0.16 |
| | Γ = 0.22 | 26.76 | 396.18 | 589.76 | 13.74 | 9.97 | 1630.73 | 2667.14 | −4.12 |
| | Γ = 0.30 | no solution near w₀ ≈ −0.9 (conversion exceeds today's dark energy) | | | | | | | |
| Pantheon+ | ΛCDM | | | | | | | 2433.97 | 0 |
| | Vortex | | | | | | | 2424.46 | +9.51 |
| | Conversion, Γ = 0 / 0.15 / 0.22 | | | | | | | 2431.70 / 2434.80 / 2437.69 | +2.3 / −0.8 / −3.7 |

At the best fits, σ₈ = 0.787–0.803 with H₀ = 67.0–68.0.

**Verdict: no-go for this implementation of the conversion picture.**

**What was implemented:**
- the rate follows the SFRD shape;
- the energy transfer runs along the cdm velocity;
- the true dark energy is a CPL fluid with w > −1 and c_s² = 1.

**What the profile shows:**
1. **The best fit is at Γ → 0, and any conversion makes χ² worse.** The model never gets close to the vortex law: it sits about 10–11 behind it with Dovekie, and 7–13 behind with Pantheon+.
2. **Conversion does help the late-time distances.** BAO improves to 9.97 at Γ = 0.22, better than the vortex law's 11.14, and the SN fit is equally good.
3. **The CMB pays for it, and the cost grows with Γ.** Planck lensing rises from 10.6 to 13.7, and low-ℓ TT from 22.3 to 26.8. Planck's lensing measures the clustering amplitude that conversion removes.
4. **A non-phantom fluid (Γ = 0) cannot reproduce the vortex gain in plik** (589.8 against 582.1). The CMB part of the vortex improvement needs an effective phantom phase. Conversion supplies that only by reducing clustering, which costs in lensing.

**Consequence for S₈.** The lower S₈ (iteration 3, and the background-matched check: 0.777) is real, but **Planck lensing does not allow it** inside this model. The S₈ "second success" from §7 iteration 3 is withdrawn for the full-Planck combination. It only holds if CMB lensing is left out.

**Possible escapes (not tested):**
- a free-shape thawing fluid instead of CPL (that changes the background, not the lensing cost);
- conversion into a component that still clusters;
- momentum-transfer couplings.

The core tension stays the same in all of these: lower clustering against Planck lensing.

### 17 Nov 2026: deriving the slope ratio (§8 step 2)

**Script:** `vortex_ratio_derivation.py` (output in `planck_runs/ratio_derivation.txt`). Full-Planck fits use the modified CLASS with a new fluid option `fluid_equation_of_state = VTX` (`vortex_planck_class.py <sn> vtx`, runner `run_class_vtx.sh`).

**1. What the lock requires (SymPy).** Write 1 + w(a) = a*² F(a). To first order about today, r = wₐ/(1+w₀) = −F′(1)/F(1). The lock −3/(1−Ω_m), holding for *every* Ω_m, needs F(1) = 1 − Ω_m **and** dF/dln a = 3, the bare volume exponent.
- **Fails:** any depth that tracks the matter density or the matter fraction carries a factor Ω_m in the slope:

  | Depth mapping | First-order r | at Ω_m = 0.315 |
  |---|---|---|
  | x = ρ_m/ρ_c0 | −3Ω_m/(1−Ω_m) | −1.38 |
  | x² = ρ_m/ρ_c0 | — | −1.92 |
  | x = Ω_m(a) | −3Ω_m | −0.95 |

- **Exact locks:** only forms built on comoving volume or e-folds lock exactly: x = Ω_m − ln a³, F = a³ − Ω_m, x = Ω_m + (a⁻³ − 1).
- **So a strict first-order derivation needs a depth coordinate that advances by one R_H per ⅓ e-fold, independent of Ω_m.** Nothing in the geometry supplies that.

**2. But the data do not measure the first-order slope; they measure a projection over 0 < z < 2.5.** Forms that share a first-order slope differ beyond it, and forms that don't can project onto the lock.
- **The striking case:** the paper's own identification T₀/R_H = Ω_m, applied at every epoch along the light cone, is T(a)/R_H = ρ_m(a)/ρ_c0. With 1 + w = a*²τ and τ = 1 − T/R_H, it gives

  > **w(z) = −1 + a*² [1 − Ω_m (1+z)³]**   (the "depth law")

- **Its first-order slope is thawing-like (−1.38), but its distance-matched CPL projection is r = −4.25 at Ω_m = 0.31.** The projection is the CPL (w₀, wₐ) whose H(z) and D_M(z) best match the law over 0 < z < 2.5.
- **The projection tracks the lock across Ω_m:**

  | Ω_m | −3/(1−Ω_m) | depth-law projection (s = 0.05–0.15) |
  |---|---|---|
  | 0.25 | −4.00 | −3.60 to −3.67 |
  | 0.28 | −4.17 | −3.89 to −3.97 |
  | 0.31 | −4.35 | −4.18 to −4.26 |
  | 0.34 | −4.55 | −4.47 to −4.55 |
  | 0.37 | −4.76 | −4.77 to −4.84 |

- **The linear vortex law reads as the CPL shadow of the depth law,** and the locked ratio emerges (to ±0.4, exact near Ω_m ≈ 0.34) from the matter dilution exponent combined with τ₀ = 1 − Ω_m.
- **Geometric reading:** w = −1 exactly where ρ_m(z) = ρ_c0, i.e. where the backward light cone reaches the outer horizon T = R_H. This is at z = Ω_m^(−1/3) − 1 ≈ 0.47. It is phantom beyond (outer-horizon lapse pull) and quintessence-like inside (inner-horizon braking), as the paper's narrative says.

**3. Data tests (same single parameter a*² = s; Ω_m enters only through the background).**

Compressed likelihood (SNe + DESI DR2 + Planck distance priors + CC), Δχ² vs ΛCDM:

| Form | Dovekie | Pantheon+ | Union3 |
|---|---|---|---|
| linear (paper) | 6.99 | 4.99 | 6.62 |
| **depth law** | 6.82 | **5.95** | **7.19** |
| headroom a³ − Ω_m | 5.95 | 3.75 | 10.15 |
| e-fold Ω_DE0 + ln a³ | 5.08 | 4.09 | 4.41 |
| Ω_DE(a) (contrast) | 1.84 | 1.24 | 2.08 |

Binned w(z) reconstruction (5 bins, full covariance): depth law χ² = 4.59 (Dovekie) and 4.06 (Pantheon+), against 6.03 and 6.25 for the linear law and 12.71 and 10.84 for ΛCDM.

**Full Planck 2018 (lowl TT/EE, plik-lite, lensing) + DESI DR2 + SNe, modified CLASS:**

| SN sample | ΛCDM χ² | vortex (linear) Δχ² | **depth law Δχ²** | depth law s = a*² | σ₈ (ΛCDM / linear / depth) |
|---|---|---|---|---|---|
| DES-Dovekie | 2663.02 | +11.62 | **+12.47** | 0.114 (a* = 0.34) | 0.807 / 0.817 / 0.822 |
| Pantheon+ | 2433.97 | +9.51 | **+10.83** | 0.115 | 0.806 / 0.817 / 0.824 |
| Union3 | 1056.33 | +10.30 | **+11.75** | 0.115 | 0.806 / 0.818 / 0.823 |

- **The depth law beats the linear law with every sample** (by 0.9–1.5 in χ², same number of parameters).
- **The gain is BAO and plik:**
  - BAO 10.1 against 11.1 (Dovekie);
  - plik 582.0 against 582.1;
  - lensing 8.9 against 8.6.
- **Union3 improves the most,** which eases the Union3 tension of iteration 9. The depth law's effective ratio is slightly shallower over the low-z range that SNe weight.
- **a* drops to 0.34** (from 0.41–0.43), with a consistent s ≈ 0.115 across all three samples.

**Caveats (honest):**
- The depth law is a **new one-parameter law, not a derivation of the exact −3/(1−Ω_m)**. That ratio becomes an approximate projection.
- **The geometry breaks above z ≈ 0.47:** there x = Ω_m(1+z)³ exceeds 1, so the light-cone point sits *outside* R_H. The paper's interior picture needs an account of that region, or a saturating x(a).
- **The w(z) needs a regulator.** It is strongly phantom at high z (w ≈ −2.2 at z = 2.5), and the CLASS run uses a smooth cap 1 + w ≥ −3 (z ≳ 3). Dark energy is below 10⁻⁴ of matter there, so the cap has no effect on the fit, but a field theory would need to supply it.
- **σ₈ rises a little more (0.822), so S₈ is slightly worse.** The S₈ tension is not helped.
- **This is still a phenomenological identification** (1 + w = a*²τ, x = ρ_m/ρ_c0), not an action. It is, however, the *paper's own* partition applied consistently in time rather than a first-order truncation.

**Verdict:**
- **Partial success.** The −3/(1−Ω_m) lock is no longer an unexplained number. It is what the depth law looks like through a CPL lens, and the depth law itself fits full Planck + DESI + SNe better than the linear law in all three SN samples.
- **Pre-registration for DESI DR3:** the depth law predicts:
  - a true crossing at z = 0.47;
  - steepening phantom behaviour at z > 1 (w(z = 1.5) ≈ −1.4);
  - a CPL-projected ratio ≈ −4.2.

  The linear law predicts a crossing at z = 0.30 and a w(z) that stays linear in (1 − a). The z > 1.2 BAO bins discriminate between them.

### 17 Nov 2026: interpretation check of the depth law (Gemini discussion, while the MCMC runs)

Claims from an outside discussion (Gemini) were checked against the numbers and the paper's metric, Δ = R⁴ − R_H²R² + a*²R_H⁴. The numbers use the full-Planck best fit s = a*² = 0.114 and Ω_m = 0.3105.

**Confirmed:**
- **Closed form of the dark-energy density:** ρ_DE/ρ_DE0 = (1+z)^{3s} · exp{−sΩ_m[(1+z)³ − 1]}. This is the same as `lnrho("matter")`.
- **ρ_DE peaks exactly at the w = −1 crossing,** z = Ω_m^{-1/3} − 1 = 0.477, at 1.056 × ρ_DE0. It falls super-exponentially beyond that:

  | z | 1 | 2 | 3 | 5 |
  |---|---|---|---|---|
  | Ω_DE | 0.215 | 0.046 | 6.0e−3 | 9e−6 |

  So the strongly phantom w at high z carries no energy. The CLASS cap (1+w ≥ −3) only changes w above z ≈ 2, where Ω_DE < 5%: at z = 2.5, w goes from −2.40 to −2.31. The cap is a numerical convenience, not a physics change.
- **a\* = √0.114 = 0.338 under the depth law,** compared with 0.41–0.46 under the linear law.

**Corrected:**
- **The trapping bound is NOT satisfied.** The paper's eq. (linear_trapping_bound) needs a* ≤ Ω_m√(1−Ω_m²) = 0.295, and 0.338 still exceeds it. The excess is smaller than under the linear law, but the bound is not met.
- **Where the horizons sit, with the depth law and the paper's Δ:**
  - R₋/R_H = 0.362, at z = 0.053;
  - R₊/R_H = 0.932, at z = 0.443.

  Two problems follow:
  - (i) The trapped (timelike-T) region is 0.05 < z < 0.44. Today, x = Ω_m = 0.31, lies just *past the inner Cauchy throat R₋*.
  - (ii) The w = −1 crossing is at x = 1 (R_H), not at the event horizon R₊ = 0.93 R_H. The 3–4% offset in z matters for any "crossing = horizon" claim.

  A consistent v2 statement needs either τ defined relative to R₊ instead of R_H, or a* small enough that R₊ → R_H.
- **"Painlevé–Gullstrand river" metric:** the proposed v² = x² − a*²/x² does not follow from Δ. With 1 − v² = Δ/(R²R_H²) = x² − 1 + a*²/x²:

  | x | 0.31 | 0.5 | 1 | 10 |
  |---|---|---|---|---|
  | 1 − v² | 0.28 | −0.29 | 0.11 | 99 |

  So v² < 0 at large x. The metric is not asymptotically flat, and a PG (rain-frame) chart does not exist far outside. At the CMB, x = Ω_m(1+z)³ ≈ 4×10⁸, which is deep in that region. The horizon-penetrating form has to be built from the 5D Myers–Perry metric; it can't be read off Δ.
- **"Resolves the Union3 tension" is untested.** The depth law gains +1.45 in Δχ² on Union3 in full Planck (11.75 vs 10.30), but no free-ratio fit has been run with the depth-law shape.

**Interpretation to resolve (open, not tested):**
- **CMB as exterior light.** The depth law makes x > 1 for z > 0.48, so "the CMB is light from outside the parent horizon that fell in" is a natural reading. All fits so far, however, assume one homogeneous FLRW history from z = 1090 to 0, and the identification T/R_H = ρ_m(a)/ρ_c0 is a statement about cosmic *time*, not position along the light cone.
- Read literally, the whole 3-slice was "outside" until about 5 Gyr ago (z ≈ 0.48). That conflicts with Axiom 1, where the Big Bang is the horizon formation.
- To make the exterior-CMB idea a model, one must show that light falling in from x ≫ 1 reproduces the FLRW distance–redshift relation and the acoustic scale. That is the test the user asked for: horizon-penetrating coordinates across the crossing.
- **Physical picture (user):** light stays on the null spiral (ds² = 0, fixed pitch), while matter can fall along the cone axis with almost no peculiar motion (comoving flow). This is consistent with standard GR causal structure, but it doesn't yet constrain anything quantitatively.

### 17 Nov 2026: depth-law geometry and free-ratio test (`vortex_depth_geometry.py`, output `planck_runs/depth_geometry.txt`)

**1. Readings of the depth coordinate.** Inputs: a* = 0.338 (s = 0.114) and Ω_m = 0.3105. All three readings give the same w(z).

| Reading | T₀/R_H today | Trapped zone [R₋, R₊] = [0.362, 0.932] | Spin bound | z(R₊) | z(R_H) |
|---|---|---|---|---|---|
| linear: T/R_H = Ω_m(1+z)³ | 0.310 | outside (past R₋) | a* ≤ 0.295, violated | 0.443 | 0.477 |
| quad (paper §5.10): (T/R_H)² = Ω_m(1+z)³ | 0.557 | inside | a* ≤ 0.463, ok | 0.409 | 0.477 |
| R₊-normalised: (T/R₊)² = Ω_m(1+z)³ | 0.519 | inside | a* ≤ √Ω_m/(1+Ω_m) = 0.425, ok | 0.477 | 0.548 |

- The quadratic partition is the post-hoc §5.10 identification already in the paper. With the depth law it is satisfied comfortably; with the linear law, a* = 0.44–0.46 sat right at the edge.
- The R₊ reading is the only one with w = −1 exactly on the event horizon. It is a relabelling, not a new prediction.
- The bound Gemini quoted for this reading, √(Ω_m/(1+Ω_m²)) = 0.532, is wrong. A brute-force scan confirms 0.425.

**2. 5D equal-spin Myers–Perry, SymPy.** All of these hold:
- r⁴g² equals the paper's Δ.
- The metric is asymptotically flat.
- In ingoing Eddington–Finkelstein form the (v, r) block is −(g²/h²)dv² + (2/h)dv dr, which is regular at both horizons.
- A zero-angular-momentum geodesic falling from rest at infinity has (dr/dτ)² = h² − g² = R_H²/r² exactly. The spin terms cancel.

This is standard GR and confirms the algebra. It does not test the cosmology.

**3. NO-GO for the CMB as infalling exterior light (in the simplest version).**
- Take ingoing radial light received by an observer falling from rest. That observer measures ν/E_∞ = h/(h + R_H/r).
- For emitters and an observer that both fall from rest (the "comoving" infall flow): 1 + z = [h_e/(h_e + R_H/r_e)]/[h_o/(h_o + R_H/r_o)].
- Because spin makes h ~ a*R_H²/r² dominate near the centre, the redshift is bounded **at any observer depth**: z_max = 1/√(2a*).
  - a* = 0.338 gives z_max = 1.22.
  - a* = 0.05 gives z_max = 3.2.
  - Reaching z = 1089 would need a* ≈ 4×10⁻⁷.
- For the quadratic-reading observer, an emitter crossing R_H appears at z = 0.14, not 0.48. In the linear reading it even appears blueshifted.

So, in this geometry, falling matter cannot be the source of the CMB (z = 1090), quasars (z ~ 7) or even DESI Lyα BAO (z = 2.33). Also, the observed redshift is not the depth-law z.

Escape routes, none worked out yet:
- (i) emitters with E ≫ 1, i.e. not comoving;
- (ii) a dynamical 3-brane, not test particles;
- (iii) the depth law read as a statement about cosmic *time* (the 3-slice's history), with the redshift coming from FLRW expansion rather than infall kinematics. This is the only reading consistent with the fits so far.

**4. Free-ratio test of the depth-law shape** (compressed likelihood: SNe + DESI DR2 + Planck distance priors + CC). The model is 1 + w = B(k − Ω_m(1+z)³); the lock is k = 1.

| SN | Δχ² lock vs ΛCDM | Δχ² free | k (68%) | tension with k = 1 | free crossing z |
|---|---|---|---|---|---|
| Dovekie | 6.82 | 7.18 | 1.18 [0.93, 1.56] | 0.60σ | 0.55 |
| Pantheon+ | 5.95 | 6.27 | 1.19 [0.93, 1.66] | 0.56σ | 0.56 |
| Union3 | 7.19 | 9.10 | 1.38 [1.19, 1.78] | 1.38σ | 0.62 |

**The lock is consistent with all three samples.** Under the linear law, Union3 was in 2.5σ tension with the fixed ratio; under the depth law it is 1.4σ. This is compressed only; a CLASS check would need a k parameter in the VTX fluid.

**Verdict.**
- Gemini's algebra (Myers–Perry, quadratic partition) holds, except the R₊ bound.
- The cosmology improves: the trapping bound is now met in the quadratic reading, and the Union3 tension is eased.
- The "CMB is exterior light that fell in" picture fails quantitatively for comoving infall: z ≤ 1.22. That picture needs a different mechanism, or it should be dropped in favour of the time reading.

### 18 Nov 2026: depth-law MCMC, INTERIM (Planck 2018 + DESI DR2 + DES-Dovekie, CLASS VTX)

Six chains, about 4,000 accepted samples each (30% burn-in dropped). Convergence:
- **Between chains:** R−1 = 0.04 for s and ≤ 0.013 for all other parameters.
- **Cobaya's own per-chain R−1:** still about 0.5, so the chains keep running and **these numbers are preliminary**.

**Posteriors**

| Quantity | Value |
|---|---|
| s = a*² | 0.123 [0.078, 0.168] (68%); 95%: [0.044, 0.223] |
| a* | 0.344 [0.278, 0.410] (68%); 95%: [0.209, 0.473] |
| Ω_m | 0.3088 ± 0.0041 |
| H₀ | 68.05 ± 0.31 |
| σ₈ | 0.8205 ± 0.006 |
| S₈ | 0.832 ± 0.009 |

- **Best χ² in the chains:** 2650.18, i.e. Δχ² = 12.8 vs ΛCDM. The minimizer gave 12.47.
- **ΛCDM-like region:** P(s < 0.01) = 0.0003.

**Predictions (DR3 pre-registration)**
- Crossing at z = 0.480 [0.473, 0.486].
- w(0) = −0.915 ± 0.03.
- w(1.5) = −1.47 [−1.65, −1.29].
- CPL projection: w₀ = −0.84 ± 0.05, wₐ = −0.67 ± 0.22.
- Projected ratio r = −4.19 ± 0.04. That is 0.15 above the old lock of −4.34, a resolvable shift, so DR3 can separate the two laws through r.

**Trapping bound, posterior probability that a* lies within it**

| Reading | P |
|---|---|
| linear | 0.23 |
| R₊ reading | 0.89 |
| quadratic (§5.10) | 0.97 |

**Comparison with the linear-law MCMC** (a* = 0.41 ± 0.07, S₈ = 0.825 ± 0.009):
- lower spin;
- same Ω_m and H₀;
- S₈ slightly higher (0.832), about 0.8σ further from the weak-lensing values.

### 18 Nov 2026: free-ratio test of the depth law in full Planck (CLASS)

**Setup**
- **Model:** 1 + w = s(k − Ω_m a⁻³); k = 1 is the depth-law lock. In CLASS this is VTX plus a new parameter `vtx_k`.
- **Build:** a separate classy build in `classy_vtxk/`, so the running MCMC chains are untouched. Script: `run_class_vtxk.sh`.
- **Data:** Planck 2018 (TTTEEE lite + lowℓ + lensing) + DESI DR2 + SNe, BOBYQA best-of-2.
- **Validation:** at the MCMC best point, k = 1 gives χ² = 2650.177, against 2650.180 from the chain.

**Results**

| SN | ΛCDM χ² | lock χ² (min) | free χ² | k | Δχ² lock−free | tension | free Δχ² vs ΛCDM |
|---|---|---|---|---|---|---|---|
| Dovekie | 2663.02 | 2650.55 (chain: 2650.18) | 2650.25 | 1.158 | 0.30 (chain: −0.07) | 0.5σ (none) | 12.78 |
| Pantheon+ | 2433.97 | 2423.14 | 2422.59 | 1.170 | 0.55 | 0.7σ | 11.38 |
| Union3 | 1056.33 | 1044.58 | 1043.29 | 1.164 | 1.29 | 1.1σ | 13.04 |

- **The lock holds in full Planck for all three samples.** Freeing k gains at most 1.3 in χ², and the minimizer noise is about 0.3: the chain beat the Dovekie lock minimizer by 0.37.
- **Union3:** 1.1σ here and 1.4σ in the compressed likelihood, compared with 2.5σ for the linear law's fixed ratio in v1.
- **All three samples agree on the direction:** k ≈ 1.16, i.e. a crossing slightly earlier, at z ≈ (k/Ω_m)^{1/3} − 1 ≈ 0.55 instead of 0.48. The size is within 1σ.
- **Not yet available:** an interval on k. A rough estimate from the Δχ² values is σ_k ~ 0.15–0.3; a profile or MCMC would be needed to state it properly.
- **Verdict:** the depth law's one-parameter lock is consistent with full Planck + DESI DR2 + every SN sample, with no extra freedom needed. The DR3 target is k = 1 vs ≈ 1.16, which is the same as a crossing at z = 0.48 vs 0.55.

### 19 Nov 2026: where the depth law gains, and its future (`vortex_bao_bins.py`, output `planck_runs/bao_bins_desdovekie.txt`)

**Per-likelihood χ² at the full-Planck best fits (Dovekie)**

| Likelihood | linear − ΛCDM | depth − ΛCDM | depth − linear |
|---|---|---|---|
| Planck high-ℓ | −2.53 | −2.75 | −0.22 |
| lensing | −0.42 | −0.10 | +0.32 |
| DESI DR2 | −5.29 | −6.32 | **−1.03** |
| SNe | −3.76 | −3.41 | +0.34 |
| total | −11.54 | −12.48 | −0.94 |

**DESI DR2 per bin, depth − linear**

| z | 0.295 | 0.51 | 0.706 | 0.934 | 1.321 | 1.484 | 2.33 |
|---|---|---|---|---|---|---|---|
| Δχ² | −0.08 | −0.10 | **−2.04** | +0.07 | −0.36 | +0.16 | **+1.19** |

- **The gain comes from z = 0.706.** The depth law pulls D_H there from −1.82σ to −1.41σ.
- **There is a cost at Lyα (z = 2.33).** The depth law predicts a larger D_H/r_d, pulling it from −0.62σ to −1.19σ, because it is phantom there (w ≈ −2.3).
- **DR3 discriminators:**
  - D_H at z ≈ 0.7: the depth law needs the −1.4σ low point to stay.
  - D_H at z = 2.33: the depth law predicts about 1% higher than the linear law.
- **Chronometers** don't separate the models (χ² = 6.2 / 6.5 / 6.5).
- My recomputed BAO total (10.33) matches Cobaya's (10.11) to 0.2.

**Future (a > 1), using the MCMC means s = 0.125, Ω_m = 0.309**
- w rises monotonically to −1 + s = −0.875.
- ρ_DE decays as a^(−0.375); q goes to −0.81 (with Ω_DE → 1).
- Acceleration is permanent: no turnaround, no recollapse, no big rip.
- The inner-horizon braking or turnaround in the physical picture is **not** in the depth law. It would need an extra term that switches on at a > 1, i.e. as T approaches R₋. In the quadratic reading, R₋ is reached at 1 + z = (u₋/Ω_m)^{1/3} = 0.75, so a ≈ 1.33. In other words, the law as written runs through the inner horizon without noticing it.

### 19 Nov 2026: Bayesian evidence for the depth law (`vortex_evidence.py <sn> depth`, output `planck_runs/evidence_depth_*.txt`)

**Setup:** compressed likelihood (SNe + DESI DR2 + Planck distance priors + CC); dynesty, nlive = 500; prior a* ~ U(0, 0.5) for both laws. Each ln B has an error of about ±0.24.

| Data | ln B linear vs ΛCDM | ln B depth vs ΛCDM | ln B depth vs linear | ln B depth vs w₀wₐ |
|---|---|---|---|---|
| Dovekie | +2.38 | +2.26 | −0.13 | +5.01 |
| Pantheon+ | +1.84 | +2.11 | +0.27 | +5.73 |
| Union3 | +2.13 | +2.79 | +0.66 | +3.41 |
| no SNe | +0.74 | +1.28 | +0.54 | +3.34 |

- **Head-to-head, the two laws are not distinguishable:** |ln B| < 1 everywhere. The depth law is marginally ahead in three of the four combinations.
- **Against ΛCDM:** weak to moderate (+1.3 to +2.8), unchanged from v1 within the errors.
- **Against w₀wₐCDM:** moderate to strong (+3.3 to +5.7).
- **No "jump" in the Bayes factor.** The χ² gain is only about 1, so the evidence barely moves.
- **What the depth law does improve is theoretical rather than statistical:** no hand-inserted 3, the trapping bound is met (quadratic reading), and the Union3 ratio tension is gone.

### 21 Nov 2026: infall clock under the depth law (`vortex_v2_final_tests.py --test infall`, output `planck_runs/infall_depth.txt`)

**A. v1 recipe** (13.8 Gyr = proper infall time since R₊; quadratic reading T₀/R_H = √Ω_m = 0.556; posterior a* = 0.349):
- R_H = 12.9 Gly (11.8–13.5 Gly over a* ± 1σ);
- τ_total = 20.3 Gyr;
- τ_rem to R₋ = 6.5 Gyr (4.7–7.3 Gyr).

**B. But the recipe contradicts the depth law itself.** In the quadratic reading, T(a)/R_H = √Ω_m · a^(−3/2), so the law puts the R₊ crossing at **z = 0.406, only 4.40 Gyr ago** (FLRW age 13.73 Gyr). The Big Bang is not at R₊. Three ways to calibrate R_H disagree:

| Calibration | R_H |
|---|---|
| (i) 13.8 Gyr since R₊ (v1 recipe) | 12.9 Gly |
| (ii) the depth law's own 4.40 Gyr since R₊ | 4.1 Gly |
| (iii) matching today's rate, c√V(T₀) = (3/2)H₀T₀ | 9.4 Gly |

- With (ii), the *shapes* also disagree. At z = 0.16, the geodesic infall gives a lookback of 1.1 Gyr against FLRW's 2.1 Gyr.
- **No-go:** the depth law's T(a) is **not** comoving geodesic infall in the paper's Δ(T). The infall clock and the depth law are mutually inconsistent, so v2 cannot quote R_H, τ_total or τ_rem from the infall clock alongside the depth law.
- Either T(a) is a *labelling* of the epoch (the time reading, with no geodesic meaning), or the interior metric must be changed so that its infall reproduces T ∝ a^(−3/2).
- Under the linear v1 law the same issue was hidden, because the recipe never had to agree with an explicit T(a).

### 21 Nov 2026: final full-Planck v2 tests (`vortex_v2_final_tests.py`, `run_v2_final_tests.sh`, outputs `planck_runs/class_v2/`)
Full Planck 2018 + DESI DR2 (+ DES-Dovekie where stated); BOBYQA best_of 2; ΛCDM Dovekie reference χ² = 2663.02.

**A. No supernovae (Planck + DESI DR2 only).**

| Model | χ² | Δχ² vs ΛCDM | H₀ | σ₈ | s = a\*² | k |
|---|---|---|---|---|---|---|
| ΛCDM | 1027.25 | 0 | 68.26 | 0.804 | | |
| depth law (k = 1) | 1020.07 | **+7.18** | 68.20 | 0.822 | 0.119 | |
| free k | 1019.89 | +7.36 | 67.88 | 0.816 | 0.122 | 1.164 |

- **The preference does not depend on supernovae.** Planck + DESI alone gives Δχ² = 7.2 for one parameter (≈ 2.7σ); the SNe add about 5 (12.5 with Dovekie).
- k = 1.16 again without SNe, so the k ≈ 1.16 lean comes from Planck + DESI, not from SN systematics. Freeing k gains only 0.17.

**B. Free curvature (depth law + Ω_k, Dovekie).**
- Ω_k = +0.00007, χ² = 2650.23 vs 2650.55 with Ω_k = 0 (gain 0.3, minimizer noise).
- The depth law does not need, and is not mimicked by, curvature; s = 0.118 is unchanged.

**C. Profile χ²(k), s free at each point (Dovekie).**

| k | 0.85 | 0.95 | 1.00 | 1.08 | 1.16 | 1.30 | 1.45 | 1.60 |
|---|---|---|---|---|---|---|---|---|
| Δχ² | 3.09 | 1.88 | 1.11 | 0.49 | 0.38 | 0.00 | 1.01 | 1.04 |
| s | 0.117 | 0.114 | 0.116 | 0.115 | 0.113 | 0.111 | 0.108 | 0.076 |

- **k = 1 sits at Δχ² = 1.1 above the profile minimum, i.e. ≈ 1σ. The lock is consistent with the data.**
- The profile is flat and one-sided: bounded below (k = 0.85 is Δχ² = 3.1), essentially unconstrained above to k = 1.6, where s drops to compensate (s and k are degenerate in 1 + w = s(k − Ω_m a⁻³) once the crossing moves to higher z).
- Formal quadratic fit: k = 1.30 ± 0.28. Not Gaussian, so quote the profile instead: **k ≳ 1.0 (68%; k = 1 lies right at the edge), k ≳ 0.8 (95%), no upper bound below 1.6.**
- Minimizer noise is ≈ 0.4: the earlier free fit (k = 1.158, χ² 2650.25) sits 0.44 above the fixed k = 1.16 point. Best free-k Δχ² vs ΛCDM is therefore ≈ 13.6, not 12.8.
- Consequence for v2: the data cannot pin k; they say "k = 1 is allowed, k < 0.9 is disfavoured". A real test of the lock needs DR3/Euclid. Do not claim the data "select" k = 1.

### 21 Nov 2026: Variant 2, "bounded depth law" w = −1 + s[Ω_crit − Ω_m(z)] with the matter FRACTION Ω_m(z) (`vortex_variant2_bounded_test.py`, output `planck_runs/variant2_bounded.txt`)
Compressed: Pantheon+ (1580 SNe, full cov) + DESI DR2 + Planck R_CMB. Gemini draft fixed (SH0ES file names; local cache, no download; Nelder–Mead was unconverged at default iterations → rescaled, tighter tolerances, restarts; added w₀wₐ, ΔAIC and an Ω_crit profile).

| Model | k | Δχ² vs ΛCDM | ΔAIC | z_cross | w(0) | w(∞) |
|---|---|---|---|---|---|---|
| w₀wₐCDM | 2 | +5.80 | +1.80 | | −0.865 | −1.370 |
| v1 linear law | 1 | +5.32 | +3.32 | 0.297 | −0.882 | −1.396 |
| **v2 depth law** | 1 | **+6.33** | **+4.33** | 0.473 | −0.930 | −∞ (ρ_DE → 0) |
| Variant 2, Ω_crit = 0.50 | 1 | +5.58 | +3.58 | 0.319 | −0.898 | −1.274 |
| Variant 2, Ω_crit = 0.60 | 1 | +5.20 | +3.20 | 0.516 | −0.886 | −1.160 |
| Variant 2, Ω_crit free (0.538) | 2 | +6.15 | +2.15 | 0.391 | −0.879 | −1.252 |

Profile in Ω_crit: Δχ² = 1.8 (0.40), 3.5 (0.45), 5.6 (0.50), **6.1 (0.55)**, 5.2 (0.60), 4.1 (0.65), 3.2 (0.70), 2.1 (0.80), 1.6 (0.90).

- **No improvement.** The unbounded depth law fits best with one parameter. Variant 2 at either fixed Ω_crit is 0.75–1.1 worse; even with Ω_crit free (2 parameters) it is 0.2 worse, so its ΔAIC is 2.2 lower.
- The "unboundedness" of the depth law is not a practical problem: w → −∞ only where ρ_DE is already exponentially negligible, so the tanh cap in CLASS never affects observables. Variant 2 solves a non-problem.
- **Geometry does not fix Ω_crit.** The claim "the whole history stays inside R₊" needs the mapping (T/R₊)² = Ω_m(z); in the paper's quadratic reading (T/R_H)² the past tends to T → R_H, which lies outside R₊ for any a\* > 0. Under the R₊ mapping, keeping w = −1 at T = R_H would need Ω_crit = (R_H/R₊)² > 1 (never crossed). So Ω_crit = 0.50 ("equality") or 0.60 (tuned to z_cross ≈ 0.5) is a new, unanchored choice; 0.60 is effectively fitted to data.
- One geometric candidate, the light-cone pinch T_peak = √a\* R_H, gives Ω_crit = a\*/u₊ ≈ 0.41 for a\* = 0.349 — disfavoured (Δχ² ≈ +2, worse than the depth law by ≈ 4).
- **Verdict:** keep the v2 depth law. Variant 2 can go in v2 as a tested alternative ("bounded variant gives no gain and needs an extra unanchored constant").

## 21 Nov 2026: Pantheon+/Union3 full-Planck k profiles and CLASS linear law without SNe

Script: `run_v2_extra_tests.sh` (calls `vortex_v2_final_tests.py --test profile_k --sn … --k …` and `--test linear_nosne`). Outputs: `planck_runs/class_v2/`, summary in `extra_summary.txt`.

**Linear law, no SNe (CLASS):** χ² = 1021.44 → Δχ² = **+5.81** vs ΛCDM (v1 CAMB +6.01). The depth law gives +7.18, so it is ahead by 1.37 without SNe as well.

**Profiles (Δχ² at k = 0.85 / 0.95 / 1.00 / 1.08 / 1.16 / 1.30 / 1.45 / 1.60):**
- Pantheon+: 2.02 / 0.40 / 1.07 / 0.19 / 0.16 / 0.00 / 0.81 / 0.42. Minimum at k = 1.30 (+11.96 vs ΛCDM); k = 1 at 1.0σ. Noisy: the k = 0.95 dip is probably minimizer luck.
- Union3: 5.35 / 3.48 / 3.36 / 2.51 / 2.10 / 0.63 / 0.00 / 0.51. Minimum at k = 1.45 (+15.11 vs ΛCDM); **k = 1 at 1.8σ**; k ≳ 1.27 (68%), k ≳ 0.92 (95%).

**Honest result:**
- The single-run Union3 value (k = 1.16, 1.1σ) was a minimizer stopping short. The full profile puts Union3 at 1.8σ from the lock, which agrees with the compressed analysis (1.4σ).
- All three SN samples prefer k ≈ 1.3–1.45 (z_cross ≈ 0.61–0.67). None excludes k = 1 at 2σ.
- The free-k Δχ² values (+13.6 / +12.0 / +15.1) track DESI IV's w₀wₐ values with the same SN samples (12.9 / 11.5 / 15.4). So a free threshold captures as much of the signal as CPL, and the depth law with k = 1 gives up 1.1–3.4 of it.

**What it means for the theory:**
- If DR3 confirms k ≈ 1.4, the crossing is not at Ω_m(1+z)³ = 1. The depth coordinate would then need an offset, (T/R_H)² = Ω_m(1+z)³/k, i.e. a horizon depth set by something other than the matter density alone.
- That is a concrete open question, not a no-go: no current sample excludes k = 1 at 2σ.

`fig_kprofile` now shows all three samples.

## 23 Nov 2026: depth-law MCMC finished

All 6 chains stopped on their own rule (per-chain R−1 0.015–0.020; between-chain R−1 ≤ 0.004). 156,800 samples in total. Summary: `planck_runs/mcmc_vtx_final_summary.txt`.

**Final values:**
- a\* = 0.349 [0.280, 0.418], 95% [0.207, 0.483]; a\*² = 0.127 [0.079, 0.175].
- Ω_m = 0.3088 ± 0.0042; H₀ = 68.05 ± 0.31; S₈ = 0.832 ± 0.009.
- z_cross = 0.480 [0.473, 0.486]; w(0) = −0.912 ± 0.033; w(1.5) = −1.49 [−1.68, −1.30].
- CPL w₀ = −0.831 ± 0.057, wₐ = −0.706 ± 0.234; r = −4.19 ± 0.04.
- P(a\* ≤ 0.463) = 0.952; P(a\* > 0.5) = 0.012; P(a\*² < 0.01) = 0.0004.

**Against the interim values:**
- Nothing moved by more than 0.01.
- The wₐ offset from DESI IV is now 0.28σ, so "within 0.25σ" in the draft becomes "within 0.3σ". The 2D distance is Δχ² = 1.10, still inside the 68% contour for ρ > −0.953.
- The figures are redrawn, and the replacements are in V2_FIGURES_AND_FIXES.md.

## 26 Nov 2026: does our position relative to the rotation axis matter? (`vortex_position_axis.py`, output `planck_runs/position_axis.txt`)

Question (user): an observer on the rotation axis should see light "twisted", one off to the side should see it "curved"; could our position explain anomalies such as a one-sided galaxy-spin excess?

**Result 1 (rigid rotation of S³, exact):** every rotation of the spatial 3-sphere splits into a left (Hopf) and a right part, both Beltrami fields (curl = ∓2 × field). At any position the observer sees a local translation v and a local twist w with |v|² + |w|² and |v·w| the same everywhere. Position only trades one for the other: on the axis pure twist, on the "equator" pure translation (single-plane rotation: |v| = sin χ, |w| = cos χ, v ⊥ w). This puts the user's picture into exact form. Caveat: if matter co-rotates rigidly, the translation is a coordinate effect; only the twist (vorticity relative to gyroscopes) is observable, and the CMB limits it to ~10⁻¹⁰ H (Saadeh et al. 2016: vector shear (σ_V/H)₀ < 4.7×10⁻¹¹). So rigid rotation cannot give a large position effect.

**Result 2 (5D Myers–Perry, unequal spins, exact):** all v1/v2 audits used equal spins a = b, which are homogeneous on S³, so position never mattered. With a ≠ b the frame-dragging rates depend on the position θ on S³:
  dΩ_φ/dθ ∝ −a μ (a² − b²)(b² + r²) Δ(r) sin θ cos θ / (…)²   (same for Ω_ψ with a ↔ b)
with Δ = (r² + a²)(r² + b²) − μ r², the horizon function. So genuine position dependence (differential rotation, i.e. shear) needs a second spin parameter. It vanishes on both rotation axes and is largest at θ = 45°. It is proportional to Δ, which also sets our trapping region: the shear is zero at the horizons and changes sign inside the trapped region. In the depth reading T ↔ r this gives the anisotropy a built-in time history.

**Data check (illustrative only; both claims are contested):**
- CatWISE quasar dipole: about 2× the kinematic amplitude, 4.9σ (Secrest et al. 2021); (l, b) = (238.2°, 28.8°) = RA 140.0°, Dec −6.5°, 27.8° from the CMB dipole. 2025–26 reanalyses argue the significance is overstated.
- Galaxy-spin handedness dipole: RA 132°, Dec 32° (Shamir 2012; 1σ range in RA 107°–179°); Patel & Desmond 2024 find no significant dipole in HSC data.
- A net spin alignment along the twist w would show up as a handedness dipole with its axis along w. With zero helicity, v ⊥ w. The spin axis lies 39° from the quasar dipole (52° from the CMB dipole), so not perpendicular; with nonzero helicity any angle is allowed, so this alone is not predictive.

**Status:** a new, honest degree of freedom (second spin b, our position θ₀), but no prediction yet. To make it predictive:
1. Derive how bulk differential rotation projects onto the brane (the earlier (R_H/a₀)⁴ suppression) to get the shear amplitude in units of H as a function of (a, b, θ₀, T₀).
2. Check it against the vector-shear limit 4.7×10⁻¹¹; this decides whether any observable dipole survives.
3. If it survives: the shear pattern (quadrupole, axis set by θ₀) fixes one direction that the CMB low-ℓ alignment, the quasar dipole excess and the spin dipole would have to share.

### 26 Nov 2026: review of Gemini's reply on position/orientation

Useful from Gemini:
- Null geodesics of 5D Myers–Perry with a ≠ b separate (Carter constant), so backward light cones from any (r₀, θ₀) need only 1D integrals. Keep this as the tool for later ray tracing.
- Parity argument: flipping the spin (a* → −a*) cannot change sky-averaged observables, so any isotropic effect starts at a*². This explains in general why the depth law is quadratic.
- **Correction to the entry above:** the Saadeh et al. limit (σ_V/H < 4.7×10⁻¹¹) assumes shear present since early times. Shear produced only at late times (depth-law dark energy vanishes above z ≈ 3) is limited instead by the CMB quadrupole it imprints through the integrated shear, about 10⁻⁵. The literature confirms the quadrupole bound is much stronger than SN bounds: Koivisto & Mota 2008 (arXiv:0801.3676), arXiv:0912.0397; arXiv:1103.2658 needs skewness ~10⁻⁴ to explain the low quadrupole.

Where Gemini is wrong or overreaches:
- "Loophole: only ISW at ℓ = 2–4": anisotropic late-time expansion makes a CMB quadrupole directly, not only through ISW. The budget is ~10⁻⁵, not unlimited.
- Regime A (equal spins, viewing angle to the Hopf fiber) is the Berger squashing already excluded at O(a*²) ≫ 10⁻⁵.
- Regime C's O(a*) sideways dipole is the translation part of a rigid rotation, a coordinate effect for co-moving matter. Differential rotation gives shear, which shows up as a QUADRUPOLE in distances; a dipole is mostly kinematic or peculiar-velocity nuisance.
- The survey-footprint explanation of Pantheon+/DES-Dovekie/Union3 differences fails: DES-SN5YR original and DES-Dovekie share the same sky and still differ, so the differences are calibration.
- An isotropic pseudoscalar (the SU(2) condensate's E·B) cannot produce a net clockwise/counter-clockwise excess: a spiral's apparent handedness flips when seen from the other side, so isotropic spins give 50/50 for any parity violation. Only a preferred axis gives a handedness signal, and that signal is a dipole.

Plan (in order):
1. CMB-quadrupole budget for an anisotropic depth law, a*²(n̂) = ā*²[1 + δ₂ P₂(n̂·p̂)]: the integrated shear gives the CMB quadrupole as a function of δ₂. Expect |δ₂| ≲ 10⁻⁴. Also check whether δ₂ ~ 10⁻⁴ can lower the observed quadrupole and with which axis.
2. Pantheon+ directional scan (RA/DEC are in the file; the DES-Dovekie HD file has no coordinates), as a null test with a sky scan and look-elsewhere correction. Step 1 predicts a null at SN precision; a detection would point to systematics or a pure light-propagation effect.
3. Brane projection of the a ≠ b shear, to see whether it lands near the 10⁻⁴–10⁻⁵ level that step 1 allows.
4. Myers–Perry ray tracing only if step 3 leaves a viable window.

### 26 Nov 2026: all four position/anisotropy tests

**Step 1, CMB budget (`vortex_aniso_cmb.py` → `planck_runs/aniso_cmb.txt`).** Direction-dependent depth law a*²(n̂) = ā*²[1 + δ₂ P₂(n̂·p̂)], Bianchi I with anisotropic dark-energy stress, shear starting only at late times. Integrated shear S = −0.040 δ₂, shear today σ/H = +0.011 δ₂ (it changes sign at the phantom crossing). The induced CMB quadrupole is D₂ = 5.8×10⁹ δ₂² μK², so staying below the observed D₂ = 226 μK² needs **|δ₂| < 2.0×10⁻⁴** (4×10⁻⁴ against the ΛCDM expectation of ~1000 μK²). At that size the largest change in SN distance modulus is 7×10⁻⁶ mag: invisible. A Bianchi I shear makes a pure m = 0 quadrupole with no octupole, so it cannot by itself produce the quadrupole–octupole alignment.

**Step 2, Pantheon+ sky scan (`vortex_sn_sky_scan.py` → `planck_runs/sn_sky_scan{,_survey}.txt`).** 1,580 Hubble-flow SNe, full STAT+SYS covariance, 1,000 trial axes, nuisance terms for M, Ωm, ā*² and a bulk-flow dipole; 2,000 isotropic simulations for the look-elsewhere correction.
- Dipole + quadrupole: best axis RA 250°, Dec −16°, Δχ² = 11.9, p = 0.049; δ₂ = 4.0 ± 1.2.
- Quadrupole only: RA 243°, Dec +13°, Δχ² = 8.9, p = 0.062.
- With one free offset per survey (20 surveys): p = 0.12 and 0.19, and the quadrupole axis jumps to RA 335°, Dec +29°.
- **Verdict: no robust anisotropy.** The ~2σ hint is partly survey-to-survey offsets and moves when they are freed. A δ₂ of order 1–4 is also excluded by the CMB by a factor of ~10⁴. SN sensitivity is σ(δ₂) ≈ 0.6–0.8, about 3,000× weaker than the CMB limit.

**Step 3, brane projection (`vortex_brane_shear.py` → `planck_runs/brane_shear.txt`).** ZAMO shear within a brane at radius a₀ outside the 5D Myers–Perry hole, against H_μ = √μ/a₀² (dark radiation, a lower limit on H): σ/H ≲ 2×10⁻² (r_H/a₀)⁴ for b = 0, falling as a₀⁻⁴ (same law as the squashing). It is largest 46°–55° from the axis and zero for equal spins (numerically 10⁻¹⁶). At a₀ = 12 the maximum is 8×10⁻⁷ (b = 0), 6.7×10⁻⁷ (b = a/2), 2×10⁻⁷ (b = 0.9a). Today this is inside the CMB budget and invisible to SNe.
- **Caveat that matters:** if the brane radius tracks the scale factor (the standard brane-world picture), the shear grows as (1+z)⁴ into the past, and the brane would have been inside r_H by z ~ 10 for a₀ ~ 12 r_H. Early-time isotropy (Saadeh: σ_V/H < 4.7×10⁻¹¹) would then require |a² − b²| ≈ 0. So CMB isotropy argues FOR equal spins: equal spins are required, not fine-tuned. The a₀ ≳ 12 r_H arena itself needs a brane history that does not track a(t), an open problem of §6.3.

**Step 4, ray tracing: not run.** The vacuum interior gives O(a*²) anisotropies that are already excluded, and the brane window gives only unobservable late-time shear. Exact light cones would not change either conclusion.

**Overall:** the position/orientation idea is now a documented constraint. Any position-dependent anisotropy must be ≲ 10⁻⁴ (late-time) or ~0 (if it persists to early times), so it cannot explain survey differences or a galaxy-spin dipole. The one constructive piece: a late-time quadrupole of |δ₂| ~ 10⁻⁴ could still reduce the low CMB quadrupole along an axis. That needs a Bayesian low-ℓ fit with the primordial a₂ₘ marginalised, and would be a CMB-only test.

### 26 Nov 2026: low-ℓ CMB fit, geometric quadrupole vs the low quadrupole (`vortex_lowl_quadrupole.py` → `planck_runs/lowl_quadrupole.txt`)

Setup: observed a₂ₘ = primordial (Gaussian, C₂ from the depth-law best fit in CLASS, D₂ = 1016 μK²) + geometric m = 0 pattern from the direction-dependent depth law (D₂,geom = 5.8×10⁹ δ₂² μK²). Planck 2018 Commander: D₂ = 229.2 μK² (from Cobaya's lowT data), ratio 0.226; without a geometric term P(power ≤ observed) = 0.048.

- (A) Best a posteriori fit (axis + amplitude, 3 parameters): Δχ² ≤ 5 Ĉ₂/C₂ = 1.13, even if all of the observed quadrupole were cancelled. 1σ for 3 parameters needs 3.5, 95% needs 7.8. Cancelling it needs |δ₂| ≈ 2×10⁻⁴, right at the CMB limit.
- (B) Prediction: an independent added quadrupole can only RAISE the expected power (the distribution becomes noncentral χ²), so the observed low quadrupole becomes LESS likely: P = 0.048 → 0.043 (δ₂ = 10⁻⁴) → 0.030 (2×10⁻⁴) → 0.007 (4×10⁻⁴).
- (C) Bayes factor for δ₂ ~ U(−4×10⁻⁴, 4×10⁻⁴), random axis, averaged over the unknown orientation of the observed quadrupole: B = 0.63; upper limit 1.76 even for the most favourable orientation.

**Verdict: closed.** A late-time geometric quadrupole cannot explain the low quadrupole, and on average it slightly worsens the fit. The "ellipsoidal universe" claims (e.g. arXiv:1103.2658) work only by tuning the axis to cancel the observed quadrupole after the fact, and that tuning buys at most Δχ² = 1.1 for 3 parameters. This is a general result for any late-time anisotropy that is independent of the primordial field, not just ours.

**Position/orientation route, final status:** a documented no-go. Rigid rotation gives only twist, limited to ~10⁻¹⁰ H. Unequal spins give real position dependence ∝ (a² − b²)Δ sin 2θ, but late-time effects are limited to |δ₂| < 2×10⁻⁴ by the CMB, invisible to SNe, and unable to help with low-ℓ anomalies; early-time isotropy forces a ≈ b. The Pantheon+ ~2σ axis is survey calibration. Kept for v3: one sentence that CMB isotropy requires equal spins in the brane picture.

### 26 Nov 2026: review of Gemini's follow-up (brane history, "Route A/B")

- **Brane history (Gemini's point, correct and stronger than stated).** If the brane radius tracks the scale factor, the equal-spin squashing a*²(r_H/a)⁴ grows as (1+z)⁴ into the past. Requirements:
  - squashing < 10⁻⁵ at recombination: a₀ ≳ 1.2×10⁴ r_H;
  - the CMB limit on early shear (σ/H ≈ 4(h² − 1) < 4.7×10⁻¹¹): a₀ ≳ 3.5×10⁵ r_H;
  - the brane outside the hole by BBN (z ~ 4×10⁸): a₀ ≳ 4×10⁸ r_H.
  With a₀ ≥ the curvature radius (> 99 Gpc for |Ω_k| < 0.002), the bulk horizon is r_H ≲ 250 pc. **Consequence:** in the brane picture the parent hole is tiny next to the Hubble scale, so the depth law's T/R_H (R_H ~ Hubble-sized) cannot be the brane's distance from the bulk horizon. The density (cosmic-time) reading of v2 is forced, not optional. This does not "resolve" the age conflict; it shows the depth law is not geometric in that picture.
- **Route A** ((T/R_H)² = H_m²(z)/H₀² = ρ_m/ρ_c0) is the identity v2 already uses. Its real content: the law needs a FIXED density, 1 + w = s(1 − ρ_m/ρ_*). Then k = ρ_*/ρ_c0, and the k = 1 "lock" becomes a why-now coincidence (ρ_* equals today's critical density). The k profiles (k = 1.30–1.45 preferred at 1.0–1.8σ) already test this; Route A adds no new prediction.
- **Route B** (brane tension λ ≈ 1.3 ρ_c0 explaining k ≈ 1.3) is excluded: in brane-world gravity the ρ²/2λ term then dominates the expansion at BBN; λ ≳ (1 MeV)⁴ ≈ 2.6×10³⁴ ρ_c0. If ρ/λ entered only the dark-energy sector, λ would just be ρ_* renamed (Route A). "λ = 1.3 ρ_c0 explains k = 1.3" restates the free k.
- **Open problem, sharpened:** find a field mechanism with a built-in density scale ρ_* at which 1 + w changes sign: a density-triggered dark-sector coupling (symmetron-like transition at ρ_m = ρ_*) or an interacting-vacuum mapping of the depth law. The plain symmetron is frozen at w = −1 above ρ_*, while the depth law is phantom there (w(1.5) = −1.49), so its shape needs checking before any fit.

### 26 Nov 2026: density-triggered dark-sector coupling (`vortex_trigger_vacuum.py` → `planck_runs/trigger_vacuum.txt`)

1. **Plain symmetron: fails the shape test (analytic).** For ρ_m > ρ_* the field sits at φ = 0 where A′(0) = 0: no exchange and w = −1 exactly, but the depth law needs w < −1 there (w(1.5) = −1.49).
2. **Density-triggered interacting vacuum:** V (w = −1) exchanges energy with CDM at Q = 3sHV(ρ_m/ρ_* − 1), with k = 1. Validated against the library: s = 0 reproduces ΛCDM χ² to 0.004; the depth-law fits reproduce `one_param_compressed.txt`.
   - Shape: relative to today's matter density the model looks phantom at every redshift (w_eff = −1.16 at z = 0.48, −1.41 at z = 1) and reaches −1 only at z = 0. General reason: the inferred dark energy changes only through δ = ρ_c − ρ_c0 a⁻³ (dρ_DE,inf/dN = −3δ, w_eff = −1 + δ/ρ_DE,inf). δ(0) = 0 by definition, and late energy flow into CDM makes δ < 0, so w_eff > −1 at low z is impossible with this sign.
   - Compressed fits, Δχ² vs ΛCDM:

     | Dataset | Depth law | Triggered vacuum | Triggered-vacuum s |
     |---|---|---|---|
     | DES-Dovekie | +6.82 | +0.72 | 0.004 |
     | Pantheon+ | +5.95 | +0.94 | 0.005 |
     | Union3 | +7.19 | +1.00 | 0.006 |
     | No SNe | +3.83 | +2.28 | 0.011 |

     The data push the coupling to nearly zero: **rejected.**
   - The opposite sign (vacuum growing at late times) makes V grow super-exponentially into the past (d ln V/dN = −3s(ρ_m/ρ_* − 1)), which is excluded.
3. **What it means.** By the dark degeneracy the depth law IS a vacuum + CDM system, with exchange Q/H = ρ_DE[3w(1+w) − 3sρ_m/ρ_*] and V = −wρ_DE, CDM = ρ_c0 a⁻³ + (1+w)ρ_DE. That exchange is not a simple density trigger. Simple triggered couplings join Amendola coupling and matter conversion on the no-go list. The surviving theoretical target is unchanged: a single field with kinetic braiding (G₃) whose 1 + w changes sign at a fixed density.

### 26 Nov 2026: review of Gemini's reply (interacting-vacuum identity, KGB route)

- **Identity 1 + w_eff = (ρ_m − ρ̃_m0(1+z)³)/ρ_DE,eff: correct**, the same as δ/ρ_DE,inf above, and general for any vacuum exchanging energy with dust.
- **"The whole interacting-vacuum branch is closed": wrong.** By the dark degeneracy the depth law is EXACTLY a vacuum + CDM system (V = −wρ_DE, CDM = ρ̃_c0 a⁻³ + (1+w)ρ_DE). It is also Planck-compatible: (1+w)ρ_DE → 0 super-exponentially at high z, so the early CDM density equals ρ̃_c0. What is closed: the natural density trigger Q ∝ V(ρ_m/ρ_* − 1), whose flow reverses at ρ_m = ρ_* (z = 0.48). **Correction (26 Nov, Gemini, verified):** the exact mapping has dV/d ln a = 3a*²ρ_DE[a*²(x − 1)² − 1], x = Ω_m(1+z)³. The flow reverses at x = 1 + 1/a* = 3.87 (z = 1.32): dark matter → vacuum above z = 1.32, vacuum → dark matter below, including all of z < 0.48. It escapes w_eff(0) = −1 because the reference ρ̃_m0 is the early-dilution value: the physical dark matter today is Ω_m + (1 + w₀)Ω_DE ≈ 0.37, about 20% more. That excess is what perturbations would test in any physical version.
- **KGB background equations, shift current J = φ̇K_X + 6HXG₃,X, and ρ + p = φ̇J − 2Xφ̈G₃,X: correct** (Deffayet, Pujolàs, Sawicki, Vikman 2010). The (1+z)³ from the conserved shift charge is a nice structural match, but only a hint: J ∝ a⁻³ multiplies φ̇, which also evolves.
- **Caution on the proposed tilted cubic Galileon (K = −V₀ + αφ + c₂X, G₃ = c₃X):** pure cubic Galileon cosmology is excluded by the ISW–galaxy cross-correlation (wrong sign). A version dominated by V₀ with small braiding may survive, but this is a prior to check, not a free choice.
- **G_eff ≥ G for stable pure G₃ (α_M = α_T = 0): consistent with the literature.** Braiding can only raise S₈, not lower it.
- **Better first step than one explicit Lagrangian:** a designer check in the EFT α-basis on the exact depth-law background. With α_M = α_T = 0, the gradient-stability condition (Bellini–Sawicki convention) is
  D c_s² = (2 − α_B)(−Ḣ/H² + α_B/2) − 3Ω_m + dα_B/dN > 0, with D = α_K + (3/2)α_B² > 0.
  For α_B = 0 this is 3(1+w)Ω_DE < 0 in the phantom phase (Vikman's no-go). So the question is: does some α_B(z) (e.g. c_B Ω_DE(z)) keep D c_s² > 0 for all z, and with what G_eff/G? If no α_B works, pure G₃ is closed for the depth law without writing any Lagrangian. If a window exists, the explicit (K, G₃) search starts there.

### 26 Nov 2026: designer kinetic-braiding (G₃) check (`vortex_kgb_designer.py` → `planck_runs/kgb_designer.txt`)

EFT α-basis (Bellini–Sawicki), α_M = α_T = 0 (pure G₃, minimal coupling), on the depth-law MCMC background. Stability: D = α_K + (3/2)α_B² > 0 (always achievable through α_K) and F = D c_s² = (2 − α_B)(A + α_B/2) − 3Ω_m + dα_B/dN > 0. Growth from the quasi-static μ = G_eff/G = 1 + α_B²/(2F).

- Unbraided, F = 3(1+w)Ω_DE: +0.18 today, −0.12 at z = 1, −0.15 at z = 1.5 (Vikman's no-go in the phantom phase).
- **Braiding fixes it.** Family α_B = cΩ_DE^n: stable for n = 1 with c ≥ 0.65; no stable c for n = 0.5 or n = 2. Minimal-braiding paths (α_B grows only where needed) are also stable, with α_B today = 0.11–0.17.
- **The cost is extra clustering, with a lower limit:**

  | Model | max G_eff/G − 1 (z < 3) | σ₈ ratio | S₈ |
  |---|---|---|---|
  | n = 1, c = 0.66 (mildest) | 0.16 | 1.016 | 0.845 |
  | n = 1, c = 1.0 | 0.29 | 1.020 | 0.849 |
  | n = 1, c = 2.0 | 0.94 | 1.043 | 0.868 |
  | minimal path, floor 0.3 Ω_DE | 0.09 | 1.024 | — |
  | minimal path, floor 0.1 Ω_DE | 0.20 | 1.055 | — |

  So a pure-G₃ depth law needs σ₈ at least ~1.5–2.5% above the PPF value (S₈ ≳ 0.845 instead of 0.832). The tension with DES rises from about 2.9σ to about 3.5σ.
- **Verdict:** pure G₃ is NOT excluded by stability. It is a viable mechanism that makes a falsifiable prediction: enhanced growth, fσ₈ and S₈ higher by ≳ 2%. That runs against current weak lensing and has to be checked against Planck lensing and ISW.
- Caveats: quasi-static μ formula; α-basis conventions (factor 2 in α_B between papers) affect the c window but not the existence result; the ISW sign in particular needs a full Boltzmann code.
- Next: hi_class (CLASS for Horndeski, with built-in α_B ∝ Ω_DE) on the depth-law background, giving exact Planck TT/lensing, ISW and S₈ for c = 0.66–1, plus a check that an explicit (K, G₃) exists along that α_B.

### 26 Nov 2026: hi_class check of the braided depth law (`vortex_hiclass_braiding.py`, `vortex_hiclass_cobaya.py`, `run_hiclass_braid.sh`)

- hi_class (github.com/emiliobellini/hi_class_public @ 4f0aad6) cloned into `./hi_class`. Patched with an expansion model `depth` identical to our VTX fluid (w = −1 + 3 tanh(s(k − Ω_m a⁻³)/3), ρ integrated with Simpson as in our patch); 3 files, about 40 lines. Installed as `hiclassy`, so the patched `classy` is untouched.
- **Background:** H(z) agrees with the patched CLASS to 6×10⁻⁶.
- **Stability (hi_class's own tests):** fails for c ≤ 0.66; the threshold is **c = 0.785** (designer estimate 0.65).
- **Observables at the PPF best-fit parameters vs the PPF depth law:**

  | c | σ₈ ratio | S₈ | TT ℓ = 2 ratio | lensing φφ (ℓ = 40–400) |
  |---|---|---|---|---|
  | 0.8 | ×1.017 | 0.846 | 0.67 | +5.1% |
  | 1.0 | ×1.020 | 0.848 | 0.65 | +6.2% |
  | 1.5 | ×1.031 | 0.857 | 0.83 | +9.5% |
  | 2.0 | ×1.044 | 0.868 | 1.56 | +13.6% |

  σ₈ ratios agree with the designer estimate (×1.0166 at c = 0.8). Braiding LOWERS the low-ℓ TT power (late-ISW suppression) for c ≲ 1.5.
- **Planck + DESI + DES-Dovekie χ² at the PPF best fit, c = 0.8, not re-minimized:** 2654.26 vs 2650.55 (+3.7). By likelihood: low-ℓ TT −1.10, low-ℓ EE −0.02, high-ℓ −3.27, lensing **+8.09**. The lensing reconstruction rejects the extra φφ, while the high-ℓ (A_L-like smoothing) and the low quadrupole prefer braiding.
- Full minimizations running: Dovekie c = 0.8, 1.0, 1.5 and no SNe c = 0.8, each started from the PPF best fit (outputs `planck_runs/hiclass/`).

### 26 Nov 2026: ISW sign test of the braided depth law (`vortex_hiclass_isw.py` → `planck_runs/hiclass_isw.txt`)

CLASS and hi_class switch off the temperature × galaxy spectrum (C_ℓ^Td), so the test uses the temperature × CMB-lensing cross-spectrum C_ℓ^{Tφ}. At low ℓ this is the late-ISW–lensing correlation: positive when potentials decay (ΛCDM-like, the same sign as the observed galaxy–ISW correlation) and negative when they grow (cubic Galileon, excluded). Ratio to the PPF depth law at the same parameters:

| Model | ℓ = 2 | ℓ = 10 | ℓ = 30 | ℓ = 100 | sign, ℓ = 2–100 |
|---|---|---|---|---|---|
| c = 0.8 | +0.17 | +0.03 | +0.03 | +0.56 | positive but nearly cancelled |
| c = 1.0 | −0.18 | −0.34 | −0.26 | +0.52 | flips at low ℓ |
| c = 1.5 | −1.32 | −1.51 | −1.12 | +0.37 | flips at low ℓ |

**Pure G₃ braiding fails the ISW test inside its stable range.** Stability needs c ≥ 0.785, and there the ISW correlation is already down to 3–17% (c = 0.8) or reversed (c ≥ 1). The observed galaxy–ISW correlation is detected at roughly 4σ with amplitude consistent with ΛCDM, so a near-zero or negative amplitude is disfavoured at that level. This is the same mechanism that killed the cubic Galileon. The low TT quadrupole found earlier is the same effect (the late-ISW contribution is cancelled), so it is not an independent success. Other α_B(z) profiles are being scanned (`vortex_hiclass_alphab_shapes.py`). The full-Planck minimizations cannot change this, since the ISW suppression is set by c itself.

Gemini's notes: the sign catch on the exact vacuum split is correct (fixed above). Its caveat is also right: the −3.3 high-ℓ gain comes from Planck 2018's A_L > 1 preference and would largely vanish with PR4 + ACT DR6. Next escape hatch, if wanted: α_M ≠ 0 with α_T = 0 (non-minimal coupling G₄(φ)R), which changes stability, lensing and ISW together.

### 26 Nov 2026: braiding profiles and full-Planck fits (`vortex_hiclass_alphab_shapes.py`, `run_hiclass_braid.sh`)

**Profile scan** (hi_class stability, then C_ℓ^{Tφ}/PPF at ℓ = 2, 10, 30 at the smallest stable amplitude and 1.25× it):

| α_B profile | stable for | C_ℓ^{Tφ}/PPF (ℓ = 2, 10, 30) | σ₈ | lensing |
|---|---|---|---|---|
| c Ω_DE | c ≥ 0.80 | +0.17, +0.03, +0.05 (c = 0.8); −0.18, −0.33, −0.25 (c = 1) | ×1.017–1.020 | ×1.05–1.06 |
| x a^0.5, x a^1, x a^4 | no stable x in [−3, 3] | — | — | — |
| x a² | x ≥ 0.65 | +0.03, +1.53, −7.07 (x = 0.65); +0.41, +0.17, −0.30 (x = 0.81) | ×1.23 / ×1.05 | ×2.2 / ×1.16 |
| x a³ | x ≥ 1.30 | +0.04, +0.36, −0.34 (x = 1.3); −0.16, −0.03, +0.06 (x = 1.63) | ×1.04 / ×1.02 | ×1.12 / ×1.07 |

No stable profile keeps the ISW–lensing correlation near its ΛCDM-like value: all suppress it below ~0.4 or flip its sign at some ℓ, and all add 5–120% lensing. **Pure G₃ braiding is closed for the depth law** (stability against ISW, the cubic-Galileon mechanism).

**Full-Planck fits** (Planck 2018 + DESI DR2 + SNe, BOBYQA best of 2 from the PPF best fit):

| Data | Braiding | χ² | vs PPF depth law | vs ΛCDM |
|---|---|---|---|---|
| DES-Dovekie | c = 0.8 | 2653.46 | +2.91 | −9.56 |
| DES-Dovekie | c = 1.0 | 2656.89 | +6.34 | −6.13 |
| No SNe | c = 0.8 | 1021.94 | +1.87 | — |

The c = 1.5 run was stopped: worse on every diagnostic. Breakdown at c = 0.8: low-ℓ TT −1.01, high-ℓ −3.65, lensing **+7.52**, BAO −0.15, SNe +0.23. The minimizer did NOT lower A_s or τ to buy back the lensing (logA 3.0434 vs 3.0432, τ 0.0549 vs 0.0550; Gemini predicted it would). It lowered a*² instead (vtx_s 0.1024 vs 0.1136; 0.061 without SNe). S₈ = 0.844 (c = 0.8), 0.846 (c = 1.0). These fits do not include galaxy–ISW data, which would add the penalty above.

**Conclusion:** braiding gives the depth law a stable perturbation sector, but it costs +2.9 in χ² with Planck 2018 (more with PR4/ACT, where the A_L-driven high-ℓ gain disappears), raises S₈ to ~0.845, and suppresses or reverses the ISW correlation. As a realization of the depth law, pure G₃ is disfavoured. Remaining field-theory options: α_M ≠ 0 with α_T = 0 (G₄(φ)R), or accept that the depth law's perturbations are PPF-like and need a different sector.

### 26 Nov 2026: braiding + running Planck mass (`vortex_hiclass_alpham.py` → `planck_runs/hiclass_alpham{,_wide,_fine}.txt`)

α_B = x_b Ω_DE, α_M = x_m Ω_DE, α_T = 0 (G₄(φ)R; gravitational waves at c), α_K = Ω_DE, on the depth-law background at the PPF best-fit parameters.
- **Stability** allows only a band: x_b ≳ 0.75; negative x_m needs larger x_b; for each x_b the most negative stable x_m sits right at the stability edge.
- **ISW:** positive x_m makes it worse. Negative x_m restores the ISW–lensing correlation only in a thin strip at the stability edge. Candidates (ISW 0.5–1.5, lensing < 3%, σ₈ < 2%):
  - (x_b, x_m) = (1.10, −0.65): C^{Tφ}/PPF = 0.67/0.76/0.68, lensing +2.2%, σ₈ +1.9%;
  - (1.20, −0.70): 0.60/0.68/0.60, lensing +2.6%, σ₈ +2.0%.
  Both need α_M,0 ≈ −0.45 to −0.49 and M*²(0) ≈ 0.77–0.79, a Planck mass ~22% lower today than early on. That is far beyond the lunar-ranging limit |α_M,0| ≲ 0.01–0.02 unless screened.
- **Planck + DESI + DES-Dovekie χ² at the PPF parameters** (PPF depth law 2650.55, ΛCDM 2663.02):

  | (x_b, x_m) | χ² | low-ℓ TT | high-ℓ | lensing |
  |---|---|---|---|---|
  | (1.10, −0.65) | 2666.40 | +13.93 | +0.21 | +1.73 |
  | (1.20, −0.70) | 2663.89 | +11.76 | −0.74 | +2.33 |
  | (1.25, −0.75) | 2700.63 | +40.56 | +7.90 | +1.65 |
  | (0.80, 0) for comparison | 2654.26 | −1.10 | −3.27 | +8.09 |

  Restoring the ISW sign makes the potentials evolve strongly, which over-produces large-scale TT power (the low-ℓ TT likelihood rises by 12–41). Every ISW-viable point is worse than ΛCDM. Re-fits of the two candidates are running (`planck_runs/hiclass/desdovekie_braid1.10_m-0.65`, `…1.20_m-0.70`), but low-ℓ ISW power hardly responds to the base parameters.
- **Verdict (pending the re-fits):** α_M does not rescue braiding. Within Horndeski with α_T = 0 and α ∝ Ω_DE, no tested point is stable, ISW-consistent, Planck-consistent and within local G-dot limits at the same time. The depth law's perturbations are best described as PPF-like (smooth dark energy); its field-theory origin stays open, with G₃ and G₃ + G₄(φ) now on the no-go list.

### 26 Nov 2026: review of Gemini's reply (the high-z cap sets the braiding threshold)

- **Verified, and important.** In matter domination with the CLASS safeguard capping 1 + w at −Δ, α_B = cΩ_DE gives D c_s² ≈ Ω_DE[−3Δ + c(3Δ + 2.5)], so c_min = 3Δ/(3Δ + 2.5). For Δ = 3 this is 0.7826, matching hi_class's 0.785. **The braiding amplitude, and with it the ISW, lensing and α_M problems, was set by the unobservable z ≳ 3 cap regime, not by the data.** For Δ = 1, 0.6, 0.5: c_min = 0.545, 0.419, 0.375.
- Consistent with my designer check: without the cap, ρ_DE dies super-exponentially and radiation stabilises the early era, so only c ≥ 0.65 was needed. The power-law tail under the Δ = 3 cap is what pushed it to 0.785.
- **Caveat Gemini understates:** a gentler cap changes the background where DESI has data. w(z) uncapped / Δ = 3 / Δ = 0.6 / Δ = 0.5:
  - z = 1.0: −1.187 / −1.186 / −1.181 / −1.179
  - z = 1.5: −1.486 / −1.482 / −1.402 / −1.375
  - z = 2.33: −2.321 / −2.242 / −1.586 / −1.495
  So Δ ≲ 1 is a model change at z ≳ 1.2 (it might help the Lyα bin, where the depth law paid +1.20 against the linear law). Δ must be fixed a priori (a regulator choice) or counted as a parameter.
- Test (not yet run): (1) compressed fits of the depth law with Δ = 3, 1, 0.6, 0.5; (2) hi_class with Δ as a fourth expansion parameter: c_min(Δ), then ISW (C^{Tφ}), lensing, σ₈ and the Planck χ² just above c_min, with and without α_M. Either outcome is useful: a surviving corner gives the regulator a physical role, and a failure makes the Horndeski no-go regulator-independent.
- Gemini's alternative arenas (non-proportional G₄(φ) "thawing gravity", beyond-Horndeski α_H, multi-field / SU(2) vector dark energy) noted for later.

### 26 Nov 2026: cap test in hi_class (`vortex_hiclass_caps.py` → `planck_runs/hiclass_caps.txt`) and the α_M re-fit

**Gemini's formula confirmed exactly.** hi_class c_min = 0.783 / 0.546 / 0.423 / 0.380 for Δ = 3 / 1 / 0.6 / 0.5, against 3Δ/(3Δ+2.5) = 0.783 / 0.545 / 0.419 / 0.375. hi_class now takes `depth_cap_smg` (default 3, earlier runs unchanged).

At the Δ = 3 PPF best-fit parameters (not re-fitted; background differs for Δ < 3), pure G₃:

| Δ | c | C^{Tφ}/PPF (ℓ = 2, 10, 30) | lensing | σ₈ | χ² (PPF 2650.55) | low-ℓ TT / high-ℓ / lensing / BAO |
|---|---|---|---|---|---|---|
| 3 | 0.803 | +0.17 / +0.03 / +0.04 | ×1.052 | ×1.017 | 2654.30 | −1.10 / −3.26 / +8.13 / 0 |
| 1 | 0.566 | +0.53 / +0.42 / +0.35 | ×1.046 | ×1.015 | 2653.19 | −0.86 / −1.92 / +5.79 / −0.35 |
| 1 | 0.696 | +0.34 / +0.21 / +0.20 | ×1.045 | ×1.014 | 2653.07 | −1.12 / −1.87 / +5.89 / −0.35 |
| 0.6 | 0.573 | +0.52 / +0.40 / +0.37 | ×1.037 | ×1.011 | 2655.80 | −1.13 / +3.33 / +3.81 / −0.74 |
| 0.5 | 0.530 | +0.58 / +0.46 / +0.43 | ×1.034 | ×1.010 | 2658.80 | −1.12 / +7.19 / +3.09 / −0.90 |

A gentler cap roughly halves the ISW suppression and lowers the lensing excess. Just above c_min the low-ℓ TT gets worse (edge of stability), so c_min + 0.15 is better. The BAO improves with smaller Δ (Lyα, as Gemini guessed); the high-ℓ term worsens at the old parameters. Re-fits running: (Δ, c) = (1, 0.65), (0.6, 0.55), (0.5, 0.50).

**α_M re-fit, (x_b, x_m) = (1.10, −0.65), Δ = 3: χ² = 2649.42, better than PPF (2650.55) by 1.13 and than ΛCDM by 13.6.** Breakdown vs PPF: low-ℓ TT −0.50 (it was +13.93 before re-fitting), high-ℓ −2.29, lensing +1.63, BAO −0.09, SN +0.15. The fit moved only a*² (0.1136 → 0.1060) and n_s (0.9667 → 0.9657); that step away from the stability edge removed the low-ℓ TT penalty. **Correction to my earlier statement that "low-ℓ ISW power hardly responds to the parameters": near the stability edge it responds strongly.**
At its own best fit vs the PPF best fit (`vortex_hiclass_check_fit.py`): C^{Tφ} ratio 0.69 / 0.77 / 0.78 / 0.69 / 0.66 / 0.57 at ℓ = 2 / 5 / 10 / 20 / 30 / 50 (positive, about 30% low, so roughly 1σ against an observed ISW amplitude near 1 ± 0.25); TT ℓ = 2 ×0.89; lensing ×1.022; σ₈ 0.837 vs 0.822 (S₈ 0.846).
**Problem:** M*²(today) = 0.784 and α_M,0 = −0.45, so G changes at ~0.45 H₀ ≈ 3×10⁻¹¹ /yr against the lunar-ranging limit of ~10⁻¹² /yr. In shift-symmetric theories with Vainshtein screening, the cosmological Ġ/G generally still shows up locally (Babichev, Deffayet & Esposito-Farèse 2011), so this is excluded unless a further mechanism protects local G. **Status: cosmologically viable, locally excluded.** The second α_M re-fit (1.20, −0.70) is still running.

### 26 Nov 2026: second α_M re-fit, and notes on Gemini's reply

- **(x_b, x_m) = (1.20, −0.70), Δ = 3: χ² = 2649.57** (PPF 2650.55). Vs PPF: low-ℓ TT −0.62, low-ℓ EE −0.06, high-ℓ −2.65, lensing +2.34, BAO −0.15, SN +0.16. At its best fit: C^{Tφ} ratio 0.49–0.69 (ℓ = 2–50), TT(ℓ = 2) ×0.87, lensing ×1.026, σ₈ 0.838, M*²(0) = 0.770, α_M,0 = −0.485.
- **Where the α_M edge over PPF comes from:** in both re-fits the gain is the Planck 2018 high-ℓ term (−2.3 / −2.7, the A_L-like lensing smoothing), partly offset by the lensing reconstruction (+1.6 / +2.3). With PR4 + ACT DR6, where A_L ≈ 1, the edge would likely become a small deficit. Both need G-dot ~ 0.45–0.49 H₀, excluded by lunar ranging.
- Gemini's numbers check out (x(z = 1.5) = −0.436 at a*² = 0.114; 1 + w softened to −0.410 at Δ = 1 and −0.351 at Δ = 0.5). Its point is right that pure G₃ keeps G₄ constant, so Ġ = 0 and there is no lunar-ranging problem. The θ_s explanation for the pre-fit χ² jump at Δ = 0.5 is plausible; the re-fits will test it.

### 26 Nov 2026: same-Δ PPF reference (Gemini's check 1)

- Added the research option `vtx_cap` (default 3) to the local patched CLASS (`class_ide/class_public-3.4.2`; the installed `classy` was backed up to `classy_backup_v21/`, and the `.bak` copies of the three edited source files are kept). **Regression check:** at the published DES-Dovekie best fit the new build gives χ² = 2650.5459 against 2650.5497 logged. For the no-SNe best fit it gives 1020.1827 against 1020.0667 logged, but the old (backed-up) build gives the same 1020.1827, so that offset comes from the settings of the original no-SNe run, not from this change. The repo's `class_patch` is unchanged (v2.1 release).
- Running: PPF depth-law re-fits with Δ = 1, 0.6, 0.5 on Planck + DESI + DES-Dovekie (`vortex_ppf_cap.py` → `planck_runs/class_cap/`), as the same-Δ references for the braided re-fits.

### 26 Nov 2026: gentle-cap results, the decisive braiding test

**Compressed fits** (`vortex_cap_compressed.py` → `planck_runs/cap_compressed.txt`), Δχ² vs ΛCDM for Δ = ∞ / 3 / 1 / 0.6 / 0.5:
- DES-Dovekie: +6.82 / +6.86 / +7.14 / +7.49 / +7.63
- Pantheon+: +5.95 / +5.98 / +6.19 / +6.45 / +6.56
- Union3: +7.19 / +7.30 / +8.07 / +9.07 / +9.50
- No SNe: +3.83 / +3.85 / +4.00 / +4.30 / +4.47

**The background data prefer a gentler regulator** (w ≥ −1.5 rather than −4): +0.3 to +2.3, through the DESI BAO (Dovekie 8.82 → 8.23). Best-fit a*² rises (0.108 → 0.140 Dovekie; 0.144 → 0.258 Union3) to make up for the softened phantom phase.

**Full Planck + DESI + DES-Dovekie** (PPF at the same Δ: `vortex_ppf_cap.py` → `planck_runs/class_cap/`; braided: `vortex_hiclass_cobaya.py` → `planck_runs/hiclass/*_cap*`):

| Δ | PPF χ² | braided χ² (c) | braided − PPF | low-ℓ TT | high-ℓ | lensing | a*² braided / PPF | S₈ braided / PPF | C^{Tφ} ratio, ℓ = 2–50 | σ₈ ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 2650.55 | 2653.46 (0.80) | +2.91 | −1.01 | −3.65 | +7.52 | 0.102 / 0.114 | 0.844 / 0.832 | 0.03–0.17 | 1.016 |
| 1 | 2650.00 | 2651.27 (0.65) | +1.27 | −1.34 | −3.20 | +5.70 | 0.116 / 0.117 | 0.842 / 0.832 | 0.26–0.41 | 1.014 |
| 0.6 | 2649.93 | 2649.35 (0.55) | −0.57 | −0.98 | −3.73 | +4.17 | 0.117 / 0.112 | 0.839 / 0.828 | 0.39–0.56 | 1.013 |
| 0.5 | 2649.46 | **2648.58 (0.50)** | **−0.88** | −1.31 | −2.81 | +3.02 | 0.121 / 0.125 | 0.837 / 0.829 | 0.45–0.63 | 1.011 |

(BAO and SN change by < 0.15 in every row. The ISW ratio is against PPF at the same Δ, each at its own best fit.) The PPF depth law itself also improves with a gentler cap: 2650.55 → 2649.46 at Δ = 0.5.

**Against Gemini's bar** (χ² within 1–2 of same-Δ PPF; lensing ≲ +2–3; S₈ ≲ 0.842; ISW ≳ 0.5; a*² not collapsing):
- Δ = 0.5: χ² ✓ (−0.88), lensing borderline (+3.02), S₈ ✓ (0.837), ISW borderline (0.45–0.63), a*² ✓ (0.121). **Borderline pass.**
- Δ = 0.6: lensing ✗ (+4.17), ISW ✗ (0.39–0.56).
- Δ = 1: lensing ✗ (+5.70), ISW ✗ (0.26–0.41).
- **Caveat that decides it:** the braided edge rests on Planck 2018's high-ℓ A_L-like gain (−2.81 at Δ = 0.5). Without it, braiding would be about +1.9 worse than PPF. Planck PR4 + ACT DR6 (A_L ≈ 1, tighter lensing) is the real test. An ISW amplitude of ~0.5 is about 2σ low against galaxy–ISW measurements (A ≈ 1 ± 0.25), but this proxy (C^{Tφ}) is not an ISW likelihood.
- **Status:** pure G₃ with a physical regulator w ≥ −1.5 (Δ ≈ 0.5) is the first mechanism that is stable, has no local-gravity problem (G₄ constant), keeps the ISW sign and roughly matches PPF on Planck 2018. It is not a clear success: it survives only at the edge of every cut, and leans on A_L.

### 26 Nov 2026: review of Gemini's reply (does the regulator replace free k?)

- **Checked:** ΛCDM − PPF(Δ = 0.5) = 13.56, matching the free-k Dovekie profile maximum (+13.59 at k = 1.30). Hypothesis: the k ≈ 1.3–1.45 lean was the data softening the steep high-z phantom tail, not moving the crossing. The tanh regulator does the same while leaving z_cross untouched (tanh(0) = 0, so the k = 1 crossing at z = 0.48 is preserved) and shifting w(0) by < 0.001 at Δ ≥ 0.3. Within the minimizer scatter (0.3–0.7) this is suggestive, not proven; a free-k fit at small Δ tests it directly.
- **Fair-scoring caution (agreed):** if Δ is fitted, the law has two parameters (a*², Δ) and must be compared with w₀wₐCDM by evidence or AIC. It stays one-parameter only if a theory fixes Δ.
- **The compressed Δχ² is still rising at Δ = 0.5**, so a scan to Δ = 0.4, 0.35, 0.3, 0.25, 0.2 is cheap and tells us which Δ to take to PR4 + ACT. c_min(0.3) = 0.265. DESI's CPL band reaches w ≈ −1.29 at z = 2.5 (−1.47 at z → ∞), so Δ ≈ 0.3–0.5 is where it levels off.
- **PR4 + ACT DR6 plan:** planck_NPIPE_highl_CamSpec (or hillipop + lollipop), PR4 lensing and act_dr6_lenslike. Download sizes to be checked before asking for approval.

### 26 Nov 2026: cap scan (`vortex_cap_scan.py` → `planck_runs/cap_scan.txt`)

Compressed likelihood, Δχ² vs ΛCDM, w = −1 + Δ tanh(s[k − Ω_m(1+z)³]/Δ):

| Data | Δ = ∞ (v2) | 0.5 | 0.4 | 0.35 | 0.3 | 0.25 | 0.2 | 0.15 | 0.1 | best Δ (free) | w₀wₐCDM |
|---|---|---|---|---|---|---|---|---|---|---|---|
| DES-Dovekie | +6.82 | +7.63 | +7.76 | +7.82 | **+7.85** | +7.82 | +7.69 | +7.37 | +6.67 | 0.293 → +7.85 | +7.82 |
| Pantheon+ | +5.95 | +6.56 | +6.67 | +6.71 | **+6.73** | +6.70 | +6.58 | +6.30 | +5.71 | 0.301 → +6.73 | +5.50 |
| Union3 | +7.19 | +9.50 | +10.01 | +10.26 | +10.46 | **+10.55** | +10.41 | +9.82 | +8.32 | 0.250 → +10.55 | +10.92 |
| No SNe | +3.83 | +4.47 | +4.72 | +4.88 | +5.04 | **+5.15** | +5.11 | +4.75 | +3.87 | 0.232 → +5.16 | +5.73 |

- **The turnover is at Δ ≈ 0.23–0.30 (w floor ≈ −1.25 to −1.3)**, the same level where DESI's w₀wₐ band flattens. Gains over the v2 law: +1.0 / +0.8 / +3.4 / +1.3.
- **The free-k lean largely goes away with the regulator.** Best k at Δ = 3 / 0.5 / 0.3:
  - DES-Dovekie: 1.17 / 1.06 / **1.01**
  - Pantheon+: 1.18 / 1.08 / **1.04**
  - Union3: 1.36 / 1.21 / 1.15
  - No SNe: 1.32 / 1.28 / 1.22

  For Dovekie and Pantheon+ the k ≈ 1.3 preference was the data softening the high-z tail; Union3 and no-SNe keep a smaller lean.
- **Two-parameter comparison (Δ free):** equal to w₀wₐCDM for Dovekie (+7.85 vs +7.82), better for Pantheon+ (+6.73 vs +5.50), slightly worse for Union3 (+10.55 vs +10.92) and no SNe (+5.16 vs +5.73).
- **Catch: a*² rises as Δ falls.** At Δ = 0.3: s = 0.153 (a* = 0.39), 0.139 (0.37), 0.319 (0.56), 0.286 (0.53) for Dovekie / Pantheon+ / Union3 / no SNe. Union3 and no-SNe then exceed the quadratic trapping bound (a* ≤ 0.462) and the horizon-existence limit (a* < 0.5). With supernovae from Dovekie or Pantheon+ the bound holds. Full Planck will pin a*.
- Running: full Planck 2018 + DESI + DES-Dovekie at Δ = 0.3: PPF, and braided with c = 0.31 and 0.40 (c_min(0.3) = 0.265).
- PR4 + ACT plan: planck_NPIPE_highl_CamSpec (CamSpec_NPIPE.zip, 85 MB, CobayaSampler/planck_native_data); act_dr6_lenslike (PyPI 1.2.1 plus its data); Planck PR4 lensing (carronj/planck_PR4_lensing on GitHub).

### 26 Nov 2026: rational (bounded) depth law, Gemini's proposal (`vortex_rational_law.py` → `planck_runs/rational_law.txt`)

w_rat = −1 + 2a*²(1 − u)/(1 + u) = −1 − 2a*² tanh(ln(T/R_H)), u = Ω_m(1+z)³. SymPy-verified: the same crossing (u = 1) and crossing slope (dw/du = −a*²) as the v2 law; bounded between −1 ∓ 2a*²; analytic ρ_DE ∝ [u/(1+u)²]^{2a*²} ∝ (1+z)^{−6a*²} at high z. One parameter, no safeguard.

Compressed Δχ² vs ΛCDM (best-fit a* in brackets):

| Data | v2 depth law | cap Δ = 0.3 (2 par.) | rational (1 par.) | w₀wₐCDM (2 par.) |
|---|---|---|---|---|
| DES-Dovekie | +6.82 (0.329) | +7.85 (0.391) | +7.31 (0.357) | +7.82 |
| Pantheon+ | +5.95 (0.313) | +6.73 (0.372) | +5.54 (0.334) | +5.50 |
| Union3 | +7.19 (0.379) | +10.46 (0.564) | **+10.87** (0.488) | +10.92 |
| No SNe | +3.83 (0.294) | +5.04 (0.535) | +5.17 (0.500) | +5.73 |

Rational-law w₀ = −0.868 / −0.884 / −0.758 / −0.747; w(∞) = −1.255 / −1.223 / −1.476 / −1.500.
- **With one parameter it matches w₀wₐCDM** (two parameters) to within 0.05 on Pantheon+ and Union3, and to −0.5 / −0.56 on Dovekie and no SNe. It beats the v2 law on 3 of 4 (+0.49, +3.68, +1.34) but loses on Pantheon+ (−0.41).
- **a* is better behaved than with the fixed cap but not fully inside the bounds:** Union3 0.488 (above the quadratic trapping bound 0.462, below the horizon limit 0.5); no SNe 0.500 (at the limit). Gemini's claim that Union3 stays below 0.462 is not borne out.
- **Honesty note:** this is a new functional form chosen after seeing the data (a Padé-bounded version of the depth term). It is one-parameter and elegant, but needs either a derivation or a look-elsewhere penalty before it is claimed as a prediction. The v2 law was fixed before the full-Planck tests.
- Gemini's ACT note is correct: act_dr6_lenslike includes the joint ACT DR6 + Planck PR4 lensing likelihood (actplanck_baseline variant) with the cross-covariance, so no separate PR4-lensing repository is needed, and low-ℓ TT/EE should stay in. Plan: CamSpec NPIPE (85 MB) + act_dr6_lenslike (pip + data).

### 26 Nov 2026: Δ = 0.3 full-Planck results, the first clean braiding survivor (Planck 2018)

Planck 2018 + DESI DR2 + DES-Dovekie; Δχ² by likelihood vs the PPF depth law at the same Δ:

| Model | χ² | Δχ² | low-ℓ TT | high-ℓ | lensing | BAO | SN | a*² | S₈ | C^{Tφ} ratio, ℓ = 2–50 |
|---|---|---|---|---|---|---|---|---|---|---|
| PPF, Δ = 0.3 | 2650.46 | — | — | — | — | — | — | 0.116 | 0.830 | — |
| braided c = 0.31 | 2649.45 | −1.01 | −0.32 | −2.84 | +2.29 | −0.46 | +0.36 | 0.098 | 0.835 | 0.62–0.85 |
| **braided c = 0.40** | **2647.91** | **−2.55** | −1.19 | −2.67 | **+1.83** | −0.59 | +0.12 | **0.113** | **0.834** | **0.58–0.75** |

- **c = 0.40, Δ = 0.3 passes every item of the bar:** χ² 2.55 below same-Δ PPF (15.1 below ΛCDM); lensing +1.83 (≤ 2–3); S₈ 0.834 (≤ 0.842); ISW correlation 0.58–0.75 (≥ 0.5, right sign); a*² 0.113 (not collapsing); G₄ constant (no Ġ). TT(ℓ = 2) ×0.85; σ₈ +0.9% over the same-Δ PPF.
- **The A_L share:** the high-ℓ gain is −2.67, so without it the braided model is level with PPF (+0.12), not ahead. Pure braiding is no longer penalised once the regulator is physical, but its edge on Planck 2018 is A_L.
- c = 0.31 sits near the stability edge (c_min = 0.265): better ISW, but a*² drops to 0.098.
- **PPF oddity explained:** PPF at Δ = 0.3 is +1.00 worse than at Δ = 0.5, from BAO +0.62 and high-ℓ +0.29. Full Planck uses DESI's released covariance and no chronometers or distance priors, so its preferred Δ (~0.5) is somewhat larger than the compressed one (~0.3). That is at the level of the minimizer scatter, not a conflict.
- Gemini's identity checked: ln(T/R_H) = −(3/2)(N − N_cross), N_cross = (1/3) ln Ω_m, so w_rat = −1 + 2a*² tanh((3/2)(N − N_cross)): a kink in e-fold time with fixed epoch and width (ΔN = 2/3).
- **Decisive next test:** Planck PR4 (CamSpec NPIPE) + ACT DR6 / PR4 joint lensing + Planck 2018 low-ℓ TT/EE, with ΛCDM, PPF depth law (Δ = 0.3 and 0.5), braided (c = 0.40, Δ = 0.3), and optionally the rational law.

### 26 Nov 2026: Planck PR4 + ACT DR6 setup (`vortex_pr4act.py` → `planck_runs/pr4act/`)

- **Installed (user approved):**
  - planck_NPIPE_highl_CamSpec (85 MB download, 487 MB unpacked, from CobayaSampler/planck_native_data);
  - act_dr6_lenslike 1.2.1 from PyPI (it also pulled pytest, iniconfig, pluggy and Pygments), with its data from NASA LAMBDA (361 MB download, 2.7 GB unpacked).
- **Likelihood set:** Planck 2018 low-ℓ TT and EE, CamSpec NPIPE TTTEEE (adds 8 nuisance parameters), ACT DR6 + Planck PR4 joint lensing (actplanck_baseline, lens_only = False), DESI DR2, DES-Dovekie. HMcode non-linear (Cobaya's CLASS default, as in all v2 runs). About 3.5–4.2 s per evaluation.
- **New research options, default off:**
  - CLASS `vtx_form = 1`, the rational law: matches the analytic ρ_DE to 2×10⁻⁷; the default build still gives 2650.546 at the published Dovekie best fit.
  - hi_class `depth_form_smg = 1`: the same rational law; H(z) identical to CLASS.
- **hi_class vs CLASS pipeline offset:**
  - Planck 2018 set (ΛCDM best fit, hi_class with α_K only, which is physically ΛCDM): 2663.019 vs 2663.023 (−0.004). **All earlier braided-vs-PPF comparisons are unaffected.**
  - PR4 + ACT set at an identical point: +1.18 (CamSpec +1.35, ACT lensing −0.17, low-ℓ TT −0.01), presumably from the older CLASS base of hi_class and CamSpec's sensitivity. Corrected by fitting ΛCDM in both codes (`lcdm`, `hilcdm`).
- Running: 7 minimizations (lcdm, hilcdm, ppf3, ppf03, braid03 [c = 0.40, Δ = 0.3], ratppf, ratbraid [c = 0.35]).
- **Offset constancy check (Gemini's suggestion):** hi_class (α_K only, ΛCDM limit) minus CLASS on PR4 + ACT. At the ΛCDM Planck-2018 best fit: total +1.176 (CamSpec +1.354, ACT lensing −0.167, low-ℓ TT −0.011). At the braided c = 0.40, Δ = 0.3 best-fit parameters: total +1.125 (CamSpec +1.386, lensing −0.196, low-ℓ TT −0.057). The offset is stable to ~0.05 and sits in CamSpec (code-version precision), so subtracting the fitted hilcdm − lcdm difference is valid. Gemini's c_min formula for the rational law checked: c = 0.35 stays stable up to a* = 0.474.

## 26 Nov 2026 (late) - A_L-free test: Planck PR4 CamSpec + ACT DR6 x PR4 lensing + DESI DR2 + DES-Dovekie - FIRST PASS (NOT CONVERGED)

vortex_pr4act.py, Cobaya BOBYQA best_of 2, 15-16 sampled parameters, ~4 h with 7 jobs in parallel.
Objective column = chi2 + Gaussian nuisance-prior penalty (A_planck, calTE, calEE), i.e. -2 ln posterior up to a constant.

| model    | chi2     | pen  | chi2+pen | CamSpec  | ACT+PR4 lens | BAO   | SN      | a*^2  | sigma8 |
|----------|----------|------|----------|----------|--------------|-------|---------|-------|--------|
| lcdm     | 12634.28 | 5.57 | 12639.85 | 10546.86 | 19.86        | 14.03 | 1634.45 | -     | 0.805  |
| hilcdm   | 12648.95 | 2.98 | 12651.93 | 10548.96 | 29.31        | 15.78 | 1634.04 | -     | 0.802  |
| ppf3     | 12631.33 | 0.22 | 12631.55 | 10547.40 | 19.59        | 11.72 | 1631.89 | 0.046 | 0.818  |
| ppf03    | 12624.09 | 6.24 | 12630.33 | 10544.57 | 20.97        |  8.80 | 1630.31 | 0.181 | 0.817  |
| braid03  | 12622.20 | 1.13 | 12623.33 | 10544.69 | 19.49        |  8.95 | 1630.35 | 0.125 | 0.818  |
| ratppf   | 12633.61 | 2.01 | 12635.62 | 10553.79 | 21.64        |  8.99 | 1630.26 | 0.083 | 0.803  |
| ratbraid | 12638.79 | 0.44 | 12639.23 | 10552.86 | 20.91        | 11.32 | 1635.37 | 0.000 | 0.807  |

NOT usable as a result yet: the two BOBYQA restarts differ by up to ~12 in chi2 (lcdm 12631.1 vs 12643.3 in -2 ln post;
ppf3 12621.4 vs 12631.7; braid03 12613.2 vs 12632.6), lcdm drifted to A_planck = 1.0057 (+5.3 prior penalty), and
hilcdm is 12 worse than lcdm although the hi_class-CLASS offset at identical points is +1.18 -> the minimizer, not
physics, dominates differences at this level. ppf3 a*^2 = 0.046 is far below the Planck 2018 value 0.108, but is
unreliable for the same reason. Polishing with vortex_pr4act_polish.py (direct Py-BOBYQA, proposal-scaled, two
trust-region stages, OMP 1 thread each); results below when done.

### 27 Nov 2026 - PR4 + ACT, polish round 1 (vortex_pr4act_polish.py, ~210 evals each, ~2 h)

-2 ln posterior (chi2 + Gaussian nuisance penalty); Delta vs LCDM; Planck 2018 (plik-lite + PR3 lensing) Delta in brackets.

| model    | chi2+pen  | Delta vs LCDM | [Planck 2018] | a*^2 (PR4) [P18] | CamSpec  | lens  | BAO   | SN      | sigma8 |
|----------|-----------|---------------|---------------|------------------|----------|-------|-------|---------|--------|
| lcdm     | 12638.24  | 0             | [0]           | -                | 10545.96 | 19.84 | 13.86 | 1634.48 | 0.806  |
| ppf3     | 12626.38  | -11.86        | [-12.47]      | 0.056 [0.114]    | 10543.23 | 19.57 | 10.77 | 1631.63 | 0.819  |
| ppf03    | 12629.25* | -8.99*        | [-12.56]      | 0.181 [0.116]    | 10543.76 | 20.81 |  8.78 | 1630.30 | 0.816  |
| braid03  | 12621.22  | -17.0 (+-1)   | [-15.11]      | 0.126 [0.113]    | 10543.28 | 19.46 |  8.94 | 1630.34 | 0.818  |
| ratppf   | 12633.14  | -5.1          |               | 0.090            | 10551.67 | 21.61 |  8.91 | 1630.09 | 0.803  |
| ratbraid | 12629.81  | -8.4 (+-1)    |               | 0.048            | 10549.40 | 20.20 |  9.48 | 1631.88 | 0.807  |

Checks:
- LCDM from two seeds: 12638.24 and 12638.95 (agree to 0.7), but along a near-flat direction (A_planck 1.0057, penalty 5.3,
  vs A_planck 1.0020, penalty 0.8 with chi2 +5.2). LCDM evaluated at every other model's point (s -> 0) is worse (12647-12714).
  Precision of each polished minimum: ~+-1-2.
- *ppf03 is NOT converged: ppf03 evaluated at the braid03 point gives 12626.41 < its polished 12629.25 -> re-polishing from there.
- hi_class - CLASS offset (hilcdm - lcdm at the same point): +0.57 at the LCDM minimum, -0.80 at the braid03 point (earlier
  +1.18 / +1.13 at the Planck-2018 points) -> braided numbers carry a ~+-1 code systematic.
- Braiding at fixed parameters (same point, braided hi_class minus PPF CLASS): braid03 vs ppf03 -5.2 (ACT+PR4 lensing -3.0,
  low-l TT -1.25, CamSpec -0.9); ratbraid vs ratppf -8.3 (lensing -4.4, CamSpec -2.8, low-l TT -1.1). Larger than the
  code offset. Unlike on Planck 2018 (where the braided gain leaned on the A_L-like smoothing in plik), here it comes
  from the lensing reconstruction itself.

Reading (provisional until round 2):
1. The v2.1 headline survives the A_L-free data: -11.9 vs -12.5 on Planck 2018. But a*^2 drops to 0.056 with the v2 cap 3:
   PR4 high-l penalises the cap-3 law at a*^2 ~ 0.11 (ppf3 evaluated at a*^2 = 0.18 costs +109 in CamSpec), and part of the
   gain (-4.6) is LCDM's A_planck pull being relieved. The gentle cap / braiding keep a*^2 ~ 0.13-0.18.
2. Braided depth law (c = 0.40, cap 0.3) is the best model on A_L-free data too: about -17 vs LCDM.
3. Rational law is clearly weaker (CamSpec ~+6-8 worse than the tanh-cap laws): -5 (PPF) / -8 (braided).
Round 2 (cross-seeded: ppf03 <- braid03, braid03 <- ppf03, ratbraid <- ratppf, lcdm <- braid03) running.

### 27 Nov 2026 - PR4 + ACT, polish round 2 (cross-seeded) and final table

Round 2: ppf03 <- braid03 point: 12625.13 (a*^2 0.126; improves on round 1 by 4.1); braid03 <- ppf03 point: 12633.61
(stuck, 12.4 above the braid03 best); ratbraid <- ratppf point: 12627.99 (improves by 1.8; a*^2 0.090);
lcdm <- braid03 point: 12641.71 (stuck, 3.5 above). Local minima are common (CamSpec + CLASS numerical noise stops BOBYQA
early); each entry below is the best point found, i.e. an upper bound on the true minimum, good to ~+-2.

FINAL (best found; -2 ln posterior relative to LCDM; Planck 2018 plik-lite + PR3 lensing in brackets):

| model                         | Delta      | [Planck 2018] | a*^2  | CamSpec  | ACT+PR4 lens | BAO   | SN      |
|-------------------------------|------------|---------------|-------|----------|--------------|-------|---------|
| LCDM                          | 0          | [0]           | -     | 10545.96 | 19.84        | 13.86 | 1634.48 |
| v2 depth law, cap 3 (PPF)     | -11.9      | [-12.47]      | 0.056 | 10543.23 | 19.57        | 10.77 | 1631.63 |
| depth law, cap 0.3 (PPF)      | -13.1      | [-12.56]      | 0.126 | 10543.62 | 22.04        |  8.94 | 1630.32 |
| braided c=0.40, cap 0.3       | -17.0 (+-1 code) | [-15.11] | 0.126 | 10543.28 | 19.46        |  8.94 | 1630.34 |
| rational law (PPF)            | -5.1       |               | 0.090 | 10551.67 | 21.61        |  8.91 | 1630.09 |
| rational law, braided c=0.35  | -10.3 (+-1 code) |         | 0.090 | 10549.50 | 19.38        |  8.91 | 1630.09 |

Conclusions:
1. A_L-FREE CONFIRMATION: the depth-law preference over LCDM is the same on PR4 + ACT DR6 lensing as on Planck 2018
   (-11.9 / -13.1 vs -12.5 / -12.6). It does not depend on the plik A_L-like lensing excess. One extra parameter:
   Delta chi2 ~ 12-13 -> ~3.5 sigma by Wilks (profile, not a posterior; c and Delta were chosen on Planck 2018 data).
2. The gentle cap (Delta = 0.3) is mildly preferred over cap 3 here (-1.2) and keeps a*^2 = 0.126, close to the Planck
   2018 value 0.11-0.12; the cap-3 law's a*^2 drops to 0.056 (its CamSpec cost rises steeply with a*^2).
3. Braiding: braided minus PPF at the same cap is -3.9 (cap 0.3) and -5.2 (rational) at the best points, -5.2 / -8.3 at
   fixed parameters. The gain sits in the ACT + PR4 lensing reconstruction (19.4 vs 22.0) - the PPF depth law slightly
   over-lenses, braiding brings lensing back to the LCDM level while keeping the background gain. Modest (~2 sigma),
   comparable to the hi_class code offset uncertainty (+-1).
4. The rational law is disfavoured relative to the tanh-cap law by ~8 (PPF) / ~7 (braided), mostly in CamSpec.
   The v2 tanh form with a gentle cap stays the preferred depth-law shape.
Caveats: minimizer precision ~+-2; braided numbers carry the +-1 hi_class offset; no MCMC (posteriors, credible
intervals and the Bayesian evidence are not computed).

### 27 Nov 2026 - Diagnostics on the PR4 + ACT table (Gemini's three checks)

1. Flat-prior constant: NOT present. The polish objective is chi2 + Gaussian penalties on A_planck, calTE, calEE only (no
   -2 ln p for uniform priors; vtx_s is uniform [0, 0.5] and contributes nothing). Pure-likelihood chi2 shown below too.
2. Lensing / hi_class non-linear check (scratchpad lenscheck.py, at the braid03 best point, L = 40...2000):
   - hi_class DOES apply HMcode with the smg sector on: NL/lin of C_L^phiphi at L = 500 / 763 / 1000 is 1.075 / 1.137 / 1.198
     (braided) vs 1.067 / 1.126 / 1.184 (CLASS PPF) and 1.068 / 1.126 / 1.182 (hi_class LCDM) vs 1.066 / 1.124 / 1.181 (CLASS LCDM).
     hi_class LCDM vs CLASS LCDM non-linear C_L^phiphi agree to 0.1-0.5 % for L <= 1000 (2 % at L = 2000, outside ACT baseline).
   - Braiding (c = 0.40) RAISES lensing at fixed parameters: C_L^phiphi x1.06 (L=40), x1.03 (L=100-2000) vs the PPF law; the PPF
     law itself is x1.012 vs LCDM. CORRECTION of my earlier statement ("PPF over-lenses, braiding brings lensing back to LCDM"):
     wrong way round. At the braid03 parameters the lensing data want MORE lensing: ACT+PR4 lensing chi2 = 25.9 (LCDM), 22.5
     (PPF, +1.2 %), 19.5 (braided, +4.5 %). Braiding acts as a lensing-amplitude boost that lets the CMB/BAO-preferred
     cosmology (lower logA 3.037 vs LCDM 3.047) keep the lensing fit; its price is a HIGHER S8 (0.828 vs LCDM 0.811).
3. Full table (best point found per model; "tot" = chi2 + nuisance penalty):

| run          | chi2     | tot      | lowTT | lowEE  | CamSpec  | lens  | BAO   | SN      | a*^2  | w_c     | H0    | logA   | tau    | sigma8 | S8     | Om     | A_planck |
|--------------|----------|----------|-------|--------|----------|-------|-------|---------|-------|---------|-------|--------|--------|--------|--------|--------|----------|
| lcdm         | 12632.95 | 12638.24 | 22.94 | 395.86 | 10545.96 | 19.84 | 13.86 | 1634.48 | -     | 0.11801 | 68.11 | 3.0471 | 0.0533 | 0.8057 | 0.8110 | 0.3040 | 1.0057   |
| lcdm seed 2  | 12638.14 | 12638.95 | 23.17 | 396.40 | 10545.54 | 21.26 | 18.30 | 1633.47 | -     | 0.11863 | 67.69 | 3.0440 | 0.0559 | 0.8068 | 0.8185 | 0.3087 | 1.0020   |
| lcdm seed 3  | 12641.12 | 12641.70 | 23.72 | 396.30 | 10544.52 | 24.31 | 18.85 | 1633.42 | -     | 0.11877 | 67.71 | 3.0383 | 0.0554 | 0.8040 | 0.8160 | 0.3090 | 0.9997   |
| ppf3         | 12625.65 | 12626.38 | 23.77 | 396.68 | 10543.23 | 19.57 | 10.77 | 1631.63 | 0.056 | 0.11957 | 68.01 | 3.0467 | 0.0569 | 0.8191 | 0.8300 | 0.3080 | 1.0012   |
| ppf03        | 12624.78 | 12625.13 | 23.63 | 396.24 | 10543.62 | 22.04 |  8.94 | 1630.32 | 0.126 | 0.11885 | 67.84 | 3.0379 | 0.0552 | 0.8093 | 0.8200 | 0.3080 | 0.9997   |
| braid03      | 12620.58 | 12621.22 | 22.33 | 396.24 | 10543.28 | 19.46 |  8.94 | 1630.34 | 0.126 | 0.11879 | 67.87 | 3.0373 | 0.0553 | 0.8180 | 0.8282 | 0.3076 | 0.9997   |
| ratppf       | 12631.25 | 12633.14 | 22.36 | 396.61 | 10551.67 | 21.61 |  8.91 | 1630.09 | 0.090 | 0.11763 | 67.74 | 3.0451 | 0.0573 | 0.8029 | 0.8114 | 0.3064 | 1.0031   |
| ratbraid     | 12626.07 | 12627.99 | 21.60 | 396.59 | 10549.50 | 19.38 |  8.91 | 1630.09 | 0.090 | 0.11762 | 67.74 | 3.0454 | 0.0574 | 0.8096 | 0.8182 | 0.3064 | 1.0031   |

   - Pure chi2 Delta vs the LCDM best (12632.95): ppf3 -7.3, ppf03 -8.2, braid03 -12.4, ratppf -1.7, ratbraid -6.9. With the
     nuisance priors (standard): -11.9, -13.1, -17.0, -5.1, -10.3. The 4.6-5.3 difference is LCDM's A_planck = 1.0057 pull;
     LCDM can trade it away (seed 2: A_planck 1.0020, penalty 0.8) only by losing ~5 in chi2 (mainly BAO 18.3 vs 13.9).
     So LCDM's best point has a real calibration-vs-BAO tension of ~5; whether it is counted as chi2 or prior is bookkeeping.
   - ppf03 and braid03 now sit at essentially the same cosmology (w_c, H0, logA, tau equal to 1e-3): braiding at fixed
     cosmology = -3.9 (lens -2.6, low-l TT -1.3, CamSpec -0.3), within ~1 of the code offset -> braiding is ~2 sigma at most.
   - S8 rises with every depth-law variant (0.82-0.83 vs 0.811): the depth law does NOT help the weak-lensing S8 tension; the
     braided variant makes it slightly worse.
   - ratppf: CamSpec 10551.7 is ~8 above every other run, with a distinct cosmology (w_c 0.1176, logA 3.045, A_planck 1.003) ->
     looks like a separate basin; cross-seed from the ppf03 point running (with lcdm from two more seeds, ratbraid from braid03).

### 27 Nov 2026 - Cross-seed results (check 3) and CORRECTED final PR4 + ACT table

- ratppf <- ppf03 point: 12626.03 (was 12633.14; a*^2 0.126; CamSpec 10543.46, BAO 9.99, lens 22.23, sigma8 0.803).
- ratbraid <- braid03 point: 12621.85 (was 12627.99; a*^2 0.127; CamSpec 10542.91, lens 19.37, sigma8 0.810).
- lcdm <- ppf03 point: 12641.33 (A_planck 0.9998, BAO 19.2); lcdm <- old ratbraid point: 12642.04 (CamSpec 10551.1).
  LCDM best over 5 seeds stays 12638.24 (others 12638.95, 12641.33, 12641.70, 12642.04): no sign of a lower LCDM basin.
- CamSpec has (at least) two basins: ~10543-10546 (A_planck ~1.000 or 1.006) and ~10549-10552 (A_planck ~1.003,
  logA ~3.045, w_c ~0.1177). The earlier rational-law runs and one LCDM seed sat in the second one.
  -> The "rational law is 7-8 worse" conclusion was an OPTIMIZER ARTEFACT (Gemini was right). Retracted.

CORRECTED FINAL (best of all seeds; chi2 + nuisance penalty; Delta vs LCDM 12638.24; pure-chi2 Delta vs 12632.95 in brackets):

| model                           | tot      | Delta  | [pure chi2] | a*^2  | sigma8 |
|---------------------------------|----------|--------|-------------|-------|--------|
| LCDM                            | 12638.24 | 0      | [0]         | -     | 0.806  |
| v2 tanh law, cap 3 (PPF)        | 12626.38 | -11.9  | [-7.3]      | 0.056 | 0.819  |
| tanh law, cap 0.3 (PPF)         | 12625.13 | -13.1  | [-8.2]      | 0.126 | 0.809  |
| rational law (PPF)              | 12626.03 | -12.2  | [-7.3]      | 0.126 | 0.803  |
| tanh cap 0.3, braided c = 0.40  | 12621.22 | -17.0  | [-12.4]     | 0.126 | 0.818  |
| rational, braided c = 0.35      | 12621.85 | -16.4  | [-11.7]     | 0.127 | 0.810  |

Conclusions (supersede the earlier PR4 + ACT readings):
1. All gentle-high-z laws (tanh cap 0.3 and rational) agree to < 1: the data cannot distinguish the two shapes; both
   land at a*^2 = 0.126, consistent with Planck 2018 (0.11-0.12). The cap-3 v2 law is ~1 worse and wants a*^2 = 0.056.
2. A_L-free preference for the depth law over LCDM: -12 to -13 (one parameter), the same as on Planck 2018.
3. Braiding: -3.9 (tanh) / -4.2 (rational) at the same cosmology, a lensing-amplitude boost (C_L^phiphi +3-6 %), comparable
   to the +-1 hi_class code offset -> ~2 sigma, not decisive. It raises S8 (0.82-0.83 tanh; 0.81 rational).
4. Not yet compared on this data set: w0waCDM (the DESI reference model). Needed before quoting the depth law against it.

### 27 Nov 2026 - Gemini's notes on the corrected table; ISW at the PR4 braided points; w0waCDM set-up

Checked Gemini's claims: v2 cap 3 at a*^2 = 0.056 gives w(0) = -0.961 and w(2) = -1.41 (correct: the steep high-z tail is
what PR4 penalises); rational high-z asymptote -1 - 2a*^2 = -1.254 at a*^2 = 0.127; c_min(0.127) = 0.234 (correct). The
"hidden second parameter" point is fair: Delta = 0.3 was chosen from data (free-Delta compressed fit 0.29); the rational
law has none -> at equal chi2 (within 0.9) the rational law is the more economical one-parameter law.

ISW proxy C_l^{T phi} (scratchpad isw_pr4.py), each model at its own PR4 + ACT best point, l = 2, 5, 10, 20, 30, 50:
- braided rational c = 0.35 / rational PPF: 0.82 0.76 0.71 0.68 0.66 0.66 (vs LCDM: 0.83 0.76 0.70 0.65 0.63 0.62)
- braided tanh D = 0.3 c = 0.40 / PPF D = 0.3: 0.76 0.69 0.63 0.59 0.57 0.57 (vs LCDM: 0.78 0.69 0.62 0.56 0.54 0.52)
- TT(l=2) x0.87 / x0.85; lensing (l = 40-400) x1.028 / x1.033; sigma8 0.810 / 0.818 (LCDM 0.806).
Gemini's 0.65-0.82 for the rational braided case: confirmed. Braiding suppresses the ISW-galaxy signal by ~30-40 % at
l = 10-50; with measured A_ISW ~ 1.0 +- 0.25 that is ~1.5 sigma tension (to be quantified with a real T x galaxy likelihood).

w0waCDM on the same data: model "w0wa" added to vortex_pr4act.py (CLASS CLP fluid + PPF, w0 in [-3, 0], wa in [-3, 2]);
polish script now accepts key=value for parameters missing from the seed. Four seeds, all in or next to the good CamSpec
basin: ppf03 point (w0 -0.82, wa -0.65), LCDM point (same), rational point (-0.75, -0.85), braid03 point (-0.9, -0.4).

### 27 Nov 2026 - w0waCDM on PR4 + ACT DR6 lensing + DESI DR2 + DES-Dovekie (4 seeds; a 5th running)

| seed (w0, wa)                 | tot      | Delta vs LCDM | w0 / wa end      | CamSpec  | lens  | BAO   | SN      | sigma8 |
|-------------------------------|----------|---------------|------------------|----------|-------|-------|---------|--------|
| ppf03 point (-0.82, -0.65)    | 12624.25 | -14.0         | -0.828 / -0.653  | 10543.27 | 21.31 | 10.11 | 1629.30 | 0.809  |
| rational pt (-0.75, -0.85)    | 12624.47 | -13.8         | -0.769 / -0.846  | 10543.12 | 21.11 |  9.72 | 1630.30 | 0.807  |
| LCDM point (-0.82, -0.65)     | 12628.68 | -9.6          | -0.828 / -0.648  | 10544.74 | 19.58 | 11.19 | 1629.39 | 0.809  |
| braid03 pt (-0.90, -0.40)     | 12627.98 | -10.3         | -0.900 / -0.402  | 10544.01 | 22.87 | 10.63 | 1630.36 | 0.808  |

(LCDM-seeded run stayed in LCDM's A_planck = 1.0056 corner, penalty 5.2. w0/wa hardly move in a polish: their steps are
small, so the floor of the w0-wa degeneracy valley is bracketed by seeds rather than found by the optimizer.)

Scorecard (same likelihood stack, best points, chi2 + nuisance penalty):
- w0waCDM (2 params):             -14.0
- tanh depth law, cap 0.3 (1 + tuned Delta): -13.1
- rational depth law (1 param):   -12.2
- v2 tanh, cap 3 (1 param):       -11.9
- braided rational c = 0.35 / braided tanh c = 0.40 (1 param + fixed c): -16.4 / -17.0
Information criteria vs LCDM (N ~ 12,000 data points, ln N ~ 9.4): AIC  rational -10.2, w0wa -10.0 (tie);
BIC  rational -2.8, w0wa +4.8 -> the one-parameter depth law is the economical description; w0waCDM gains 1.8 for one extra
parameter. Note: the depth law's own CPL linearisation at a*^2 = 0.126 is (w0, wa) = (-0.913, -0.378), i.e. the
braid03 seed, where w0waCDM is 4 worse than the depth law itself (12627.98 vs 12626.03): the full depth-law w(z), not its CPL
tangent, is what fits.
- 5th seed (-0.70, -1.05) from the ppf03 point: 12628.34 (Delta -9.9); w0/wa stayed near the start. Valley floor confirmed
  near (-0.80 +- 0.03, -0.75 +- 0.10) at 12624.25: w0waCDM best stays -14.0 vs LCDM. The scorecard above stands.

### 27 Nov 2026 - BIC data count and MCMC plan (after Gemini's notes)

Data points in the PR4 + ACT stack: low-l TT 28 + low-l EE 28 + CamSpec NPIPE TTTEEE 9915 + ACT DR6 + PR4 lensing 19
(10 ACT + 9 Planck bandpowers) + DESI DR2 BAO 13 + DES-Dovekie 1820 SNe = N = 11823, ln N = 9.38.
BIC vs LCDM (k extra params x 9.38): v2 cap 3 -2.5, rational -2.8, w0waCDM +4.8 (rational vs w0waCDM: -7.6).
Robustness to a compressed CamSpec (N ~ 2000, ln N = 7.6): rational -4.6, w0waCDM +1.2 (difference -5.8).
Pre-registered check: the published v2 cap-3 law alone gives -11.9 (AIC -9.9 vs w0waCDM -10.0), so the rational form does
not create the preference; it removes the a*^2 drift (0.056 -> 0.126) and fixes the high-z asymptote without a tuned Delta.
Correction to Gemini: DES-Dovekie has no sampled nuisance (M marginalised analytically); the fast block for Cobaya's
drag is A_planck + 8 CamSpec nuisances.

MCMC plan (not launched; needs the user's go-ahead):
- No MPI on this machine (no mpi4py / mpirun) -> 4 independent Cobaya chains (different seeds), R-1 from getdist offline.
- Chain 1: unbraided rational law (CLASS, vtx_form 1), started tightly around the verified best point (ratppf_from_pppf03...),
  covmat: auto (Cobaya Planck covmats) + drag on the fast nuisance block. Gives a*^2, S8, H0 posteriors and an empirical covmat.
- Chain 2: braided rational, c = 0.35 fixed (hi_class), warm-started from Chain 1's covmat. Pre-registered rule: if Chain 1's
  99 % upper edge of a*^2 exceeds 0.21, switch to c(a*^2) = 1.5 c_min = 9a*^2/(6a*^2 + 2.5) instead (still one parameter).
- Chain 3: LCDM (CLASS) for matched S8/H0 contours and evidence (MCEvidence on all three).
- Estimated cost: ~3 s per CLASS eval at 8 threads, ~6-10 s at 2 threads with 4 chains in parallel; R-1 < 0.01 typically needs
  ~2-4 x 10^4 slow steps per chain -> Chain 1 ~1-3 days; hi_class Chain 2 similar or longer.

### 27 Nov 2026 - Chain 1 (unbraided rational law) LAUNCHED: vortex_pr4act_mcmc.py ratppf 1-4

Set-up (Gemini's checklist applied, plus three problems found and fixed during start-up):
- Prior a*^2 flat in [0, 0.25] (horizon existence a* < 0.5); trapping bound a* <= 0.462 reported as P(a* > 0.462), not imposed.
- 4 independent chains (no MPI), outputs ratppf_1 ... ratppf_4, seeds 1001-1004, OMP 2 threads each, BLAS 1 thread
  (8 cores = 4 performance + 4 efficiency). ref = Gaussian around the verified best point (0.2 x proposal), priors wide.
- FIX 1: giving the CamSpec nuisances only a `ref:` turned them into DERIVED parameters (not sampled). Now the full
  likelihood definitions are copied and only the ref is changed; checked: all 16 parameters sampled.
- FIX 2: Cobaya's speed measurement (4 chains initialising at once, uncached first calls) gave CamSpec 6 s/call and switched
  drag OFF. Unloaded: cosmology step 6.7 s, nuisance-only step 0.04-0.10 s. Speeds now set by hand, measure_speeds off ->
  drag ON (1 slow block of 7 cosmological parameters, 6 interpolating steps over the 9 fast nuisances).
- FIX 3: sampling H0 gave ~4 % acceptance: at fixed omegas chi2 rises by 2.5 for dH0 = 0.1 and by 10 for 0.2 (the theta_s
  ridge). Now 100 theta_s is sampled (CLASS shooting works with the VTX fluid: H0 round trip 67.0618 vs 67.0620) and H0 is
  derived; starting covmat = full PR4 NPIPE Planck covmat (theta_MC -> theta_s) + a*^2 diagonal (sigma 0.03).
  Acceptance now ~13 % before proposal learning (learn_proposal from R-1 < 30).
- Numerical noise of the likelihood: ~0.2-0.3 in chi2 (CamSpec) under 1e-5-1e-4 steps in H0: harmless for MCMC, but it
  explains the BOBYQA stalls.
- Stop: Rminus1_stop 0.02 per chain (internal split); true inter-chain R-1 via vortex_mcmc_status.py (new), which also prints
  a*^2 (68 %, 99 % upper edge), P(a* > 0.462), S8, H0 and the pre-registered braiding trigger (99 % upper edge > 0.21 ->
  dynamic c = 1.5 c_min(a*^2)).
- Cost: ~25 s per step per chain on the loaded machine (drag = 2 slow evaluations per step) -> ~3,000 steps/day/chain;
  convergence realistically in ~4-7 days, not 1-3.

### Chain 1 (ratppf) progress check, 27 Nov 2026 21:36 (5 h 10 min in)
- ~960-1000 steps per chain, 203-232 accepted (acceptance ~22-24 %), ~3.7 steps/min per chain (~16-19 s per step).
- check_every default 40d = 640 accepted per chain: first internal convergence check + proposal learning expected ~9 h from now (~06:30, 28 Nov).
- Inter-chain R-1 of means (30 % burn-in): worst tau_reio 0.28; vtx_s 0.21, H0 0.18, logA 0.23. Chains started in a tight ball and are still spreading out - NOT converged; the a*^2 numbers (mean 0.165, 99 % edge 0.232, trigger currently reading "switch") are not to be used yet.
- Estimate (R-1 ~ 1/N from here to 0.02, plus the 95 %-bound criterion Rminus1_cl_stop 0.2): ~10-15 k steps per chain, i.e. converged roughly 29 Nov afternoon - 1 Dec. Revised down from the 4-7 day launch estimate (measured step time 16-19 s, not 25 s).

### Chain 1 (ratppf) progress check, 28 Nov 2026 09:54 (17 h 30 min in)
- ~3,780-3,970 steps, 980-1,085 accepted per chain; ~3.7 steps/min, ~62 accepted/h per chain. Two learn+convergence checks done (448, 672 accepted); proposal updated each time; acceptance now 26-29 %.
- Cobaya's own per-chain split R-1 (worst eigen-direction): 0.67-1.16 at 672 accepted - far from 0.02.
- Inter-chain R-1, 30 % burn-in: per-parameter worst 0.020 (theta_s), but MULTIVARIATE (max eigenvalue of W^-1 B, 16 sampled params) 0.122 (0.177 with 50 % burn-in). Correction to the 27 Nov note: the per-parameter value is lenient, and the 4 chains start from the same point (under-dispersed), which flatters any inter-chain statistic. vortex_mcmc_status.py now prints the multivariate value.
- Provisional a*^2: mean 0.147, 68 % 0.102-0.193, 99 % edge 0.247 - i.e. the 99 % edge sits at the prior edge 0.25 (5.5 % of the weight in 0.225-0.25). Histogram (0.025 bins): .003 .017 .042 .092 .148 .238 .202 .126 .076 .055. P(a*^2 < 0.02) = 0.003; P(a* > 0.462) = 0.08. Per-chain means 0.135-0.152.
  If this holds, the data do not bound a*^2 below the horizon-existence limit at 99 %, and the pre-registered trigger (99 % edge > 0.21) fires -> braided chain with c = 1.5 c_min(a*^2). Not final.
- S8 = 0.824 +- 0.008, H0 = 67.07 (66.69-67.44), omega_cdm 0.1187.
- Revised estimate: multivariate R-1 0.12-0.18 -> 0.02 at ~1/N needs ~6-9x the current samples: ~25-35 k steps per chain, ~4.5-6.5 days total, i.e. ~2-4 Dec. The 27 Nov estimate (29 Nov - 1 Dec) was based on the lenient per-parameter R-1 and is withdrawn. Plan: stop on the combined 4-chain multivariate R-1 < 0.02 plus stable a*^2 99 % edge, not on each chain's own split criterion (which is stricter).

### Chain 1 (ratppf) progress check, 28 Nov 2026 13:15 (20 h 50 min in) - chain 4 crash, watchdog
- Chain 4 died at 12:24 (last sample 12:22, 4,476 steps / 1,230 accepted): SIGSEGV inside CLASS,
  hyperspherical_Hermite4_interpolation_vector_Phi <- transfer_bessel_interpolate <- transfer_compute_for_each_q
  (crash report Python-2026-11-28-122419.ips). A rare numerical failure at one proposed point (~1 in 18 k evaluations
  so far); the point itself is not recorded. No traceback possible (segfault). Not a bug in the vortex code path as far as
  the stack shows (generic transfer-function Bessel interpolation).
- Fix: vortex_mcmc_watchdog.sh (every 5 min relaunches any chain whose process is gone and whose log shows no finished
  run; Cobaya resumes from the chain file; relaunches logged in planck_runs/mcmc/watchdog_ratppf.txt; stop with
  planck_runs/mcmc/STOP_WATCHDOG). Chain 4 relaunched 13:15, resumed with all 1,230 samples; ~50 min lost.
- Steps per chain 4,476-4,685; accepted 1,160-1,286; acceptance 26-29 %; ~3.6 steps/min per chain.
- Cobaya per-chain split R-1 at 896 accepted: 0.76 / 0.48 / 0.56 / 0.79 (was 0.67-1.16 at 672).
- Combined: multivariate inter-chain R-1 0.080 (was 0.122 at 09:54); per-parameter worst 0.018 (vtx_s).
- Posterior stable since the morning: a*^2 = 0.148 (68 % 0.103-0.194; 99 % edge 0.246, at the prior edge 0.25);
  P(a* > 0.462) = 0.082; S8 = 0.825 +- 0.008; H0 = 67.07 (66.69-67.44); omega_cdm 0.1187. Trigger still reads "switch".
- Estimate: R-1 fell faster than 1/N over the last 3.3 h (still leaving the start transient). At 1/N from here,
  0.08 -> 0.02 needs ~18-19 k steps per chain: ~1 Dec early morning; range 30 Nov - 2 Dec.

### Chain 1 (ratppf) progress check, 28 Nov 2026 18:26 (26 h in)
- All 4 chains running; no new crash since 12:24 (watchdog relaunched chain 4 once, 13:15). ~3.55 steps/min per chain.
- Accepted 1,477-1,597 per chain; acceptance 26.5-29.7 %. Cobaya per-chain split R-1 at 1,120 accepted: 0.42 / 0.36 / 0.41 / 0.19.
- Combined multivariate inter-chain R-1: 0.122 (17.5 h) -> 0.080 (20.8 h) -> 0.057 (26 h); per-parameter worst 0.016 (A_planck).
- Posterior unchanged: a*^2 = 0.148 (68 % 0.104-0.194; 99 % edge 0.246 at the 0.25 prior edge); P(a* > 0.462) = 0.085;
  S8 = 0.825 +- 0.008; H0 = 67.07 (66.69-67.45). Trigger still "switch".
- Estimate: R-1 ~ t^-1.5 over the last 5 h (t^-2.4 before) -> 0.02 between ~52 h (t^-1.5) and ~74 h (1/N), i.e.
  29 Nov evening - 30 Nov evening; allow to 1 Dec for the 95 %-bound stability.

### Chain 1 (ratppf) progress check, 29 Nov 2026 10:25 (42 h in)
- All 4 chains running, no further crash (watchdog relaunch count still 1). Accepted 2,395-2,500 per chain; acceptance 27-29 %.
- Cobaya per-chain split R-1 at 1,792 accepted: 0.23 / 0.24 / 0.19 / 0.21 (per-chain criterion will take much longer; the stop is on the combined chains, as planned).
- Combined multivariate inter-chain R-1: 0.122 (17.5 h) -> 0.080 (20.8 h) -> 0.057 (26 h) -> 0.028 (42 h). Per-parameter worst 0.009.
- Bounds: per-chain 2.5 % / 97.5 % quantiles agree to 0.09-0.19 sigma (worst n_s) - below the 0.2 Rminus1_cl criterion.
  a*^2 95 % range per chain: lower 0.051-0.061, upper 0.233-0.236; 99 % upper edge per chain 0.2405-0.2464.
- Posterior: a*^2 = 0.150 (68 % 0.104-0.197; 99 % edge 0.243); P(a* > 0.462) = 0.091; S8 = 0.825 +- 0.008;
  H0 = 67.06 (66.67-67.44); omega_cdm 0.1187.
- Trigger: the 99 % edge exceeds 0.21 in every one of the 4 chains individually (0.24-0.25) -> the switch to
  c = 1.5 c_min(a*^2) for the braided chain is robust to the remaining sampling noise. Formal call at convergence.
- Estimate: R-1 ~ t^-1.5 (26 -> 42 h) -> 0.02 at ~53 h (29 Nov ~21:00); at 1/N ~59 h (30 Nov ~03:30).

### Chain 1 (ratppf) progress check, 29 Nov 2026 16:05 (47.7 h in) - convergence plateau, estimate corrected
- All 4 chains running, no further crash. Accepted 2,688-2,817 per chain (~10 k weight per chain).
- Combined multivariate R-1 (30 % burn): 0.036 (10:25 value 0.028 was a noisy dip - with 4 chains the between-chain
  covariance has 3 dof, so the max-eigenvalue statistic scatters by tens of %).
- Stricter variants now: 8 half-chains 0.059; 16 quarter-chains 0.086; 50 % burn-in 4-chain 0.066.
  50 %-burn 4-chain value vs chain length (weight/chain 5.1k, 6.0k, 7.1k, 8.1k, 9.0k, 10.1k): 0.101, 0.074, 0.052, 0.065,
  0.077, 0.066 - flat within noise for the last ~20 h. Worst eigen-direction: CamSpec foreground amplitudes
  (amp_143, amp_217, amp_143x217, n_143x217).
- By block (50 % burn): cosmology (7 incl. a*^2) 0.032; foregrounds (6) 0.029; calibrations (3) 0.017. Cosmology with
  8 half-chains 0.062.
- Per-parameter R-1 all <= 0.01; per-chain 95 % bounds agree within 0.2 sigma (10:25 check). Posterior unchanged:
  a*^2 = 0.150 (68 % 0.104-0.198; 99 % edge 0.2425); P(a* > 0.462) = 0.091; S8 = 0.825 +- 0.008; H0 = 67.05 (66.66-67.45).
- Status: the physics numbers (means, 68/95 % ranges, the a*^2 99 % edge in every chain > 0.21) are stable; the strict
  16-D 0.02 criterion is NOT met and is not falling fast. At ~1/N from a smoothed 0.06, 0.02 needs ~3x the samples:
  ~140 h total, ~3 Dec evening. The 29 Nov 10:25 estimate (tonight / early 30 Nov) is withdrawn.

### Chain 1 (ratppf) progress check, 30 Nov 2026 07:38 (63 h in)
- Chain 2 stopped silently at ~17:20, 29 Nov (last sample 17:20, 2,793 accepted): no traceback, no crash report, no
  JetsamEvent at that time - cause undetermined. Watchdog relaunched it at 17:22; it resumed with all 2,793 samples.
  Relaunches so far: chain 4 (28 Nov 13:15, CLASS segfault), chain 2 (29 Nov 17:22, unknown).
- Accepted 3,495-3,629 per chain; ~13.1 k weight per chain.
- Convergence: per-parameter worst 0.012 (amp_143); multivariate 16-D (30 % burn) 0.026; strict (50 % burn) 16-D
  0.046 (was 0.066 at 10.1 k weight), cosmology block (7 incl. a*^2) 0.021, cosmology with 8 half-chains 0.047.
  95 % bounds (50 % burn), spread across chains / sigma: a*^2 0.08, H0 0.14, sigma8 0.22, n_s 0.29.
- Posterior: a*^2 = 0.151 (68 % 0.108-0.195; 95 % 0.063-0.232 range of per-chain lower/upper; 99 % edge 0.240, per chain
  0.238-0.243); P(a* > 0.462) = 0.080; S8 = 0.825 +- 0.008; H0 = 67.05 (66.67-67.43); omega_cdm 0.1187. Trigger: switch.
- Estimate: strict 16-D criterion at ~1/N from 0.046 -> 0.02 needs ~2.3x the samples: ~3 Dec evening (unchanged).
  The cosmology block is at the 0.02 level now.

### Chain 1 (ratppf) progress check, 30 Nov 2026 16:02 (71.6 h in)
- All 4 chains running; no new stop since 29 Nov 17:22. Accepted 4,051-4,133 per chain; ~15.0 k weight per chain.
- Cobaya per-chain split R-1 at 3,136 accepted: 0.082 / 0.110 / 0.079 / 0.080 (was 0.10-0.18 at 2,688).
- Strict (50 % burn): 16-D 0.035 (0.046 at 07:38); cosmology block 0.017; 8 half-chains cosmology 0.030, 16-D 0.058.
  30 % burn 16-D 0.023. Per-parameter worst 0.009 (amp_143). 95 % bounds spread/sigma: a*^2 0.09, H0 0.11, n_s 0.18, sigma8 0.22.
- Posterior: a*^2 = 0.152 (68 % 0.109-0.196; 99 % edge 0.240, per chain 0.236-0.244); P(a* > 0.462) = 0.083;
  S8 = 0.825 +- 0.008; H0 = 67.04 (66.66-67.42). Trigger: switch.
- Estimate: 16-D strict fell faster than 1/N (0.046 -> 0.035 for +14 % samples); at 1/N from here 0.02 needs ~1.75x
  the samples (~+11 k weight per chain at ~225 / h) -> ~2 Dec evening, possibly earlier.

### Chain 1 (ratppf) check, 30 Nov 2026 18:30 (74 h in) - second CLASS segfault (chain 2)
- Chain 2 died 16:30 (last sample 16:30:05, 4,157 accepted): SIGSEGV in CLASS, a different place from 28 Nov:
  array_spline_table_lines <- background_solve <- background_init <- input_try_unknown_parameters <- input_find_root
  <- input_shooting, i.e. inside the 100*theta_s -> H0 shooting (a trial H0 gives a background table the spline
  overruns). Crash report Python-2026-11-30-163031.ips. Watchdog relaunched 16:34; resumed with all 4,157 samples.
- Stops so far (74 h x 4 chains, ~70 k likelihood calls): 2 CLASS segfaults (transfer Bessel interpolation; theta_s
  shooting/background spline) + 1 silent stop (29 Nov). Each loses only the current, not-yet-written point (its
  accumulated weight) and ~4 min - negligible against ~15 k weight per chain. The crashing points are not recorded, so
  a possible link to a parameter region (e.g. a*^2 near 0.25) cannot be checked; worth guarding in chain 2
  (log each proposal before computing, or run CLASS shooting with tighter input checks).
- Convergence: strict (50 % burn) 16-D 0.032, cosmology 0.013; 30 % burn 16-D 0.022. ~15.5 k weight per chain.
- Posterior unchanged: a*^2 = 0.151 (68 % 0.108-0.196; 99 % edge 0.241); P(a* > 0.462) = 0.083; S8 = 0.825 +- 0.008; H0 = 67.05.

### Chain 1 (ratppf) check, 1 Dec 2026 11:01 (90.6 h in) - third CLASS segfault; strict R-1 plateau
- Chain 1 died 06:40 (last sample 06:39, 5,120 accepted): SIGSEGV in CLASS fourier_init (the nonlinear / HMcode module),
  called directly from Class.compute. Crash report Python-2026-12-01-064003.ips. Watchdog relaunched 06:40:47, resumed
  with all 5,120 samples.
- Pattern: 3 segfaults in 3 DIFFERENT CLASS modules (transfer Bessel interpolation 28 Nov; background spline inside the
  theta_s shooting 30 Nov; fourier_init 1 Dec) + 1 silent stop. Random locations are the signature of heap corruption
  earlier in the run rather than one bad parameter point - possibly an out-of-bounds write in the local research code
  path (vtx PPF / vtx_form = 1) or in this CLASS build. If so, rare silently-wrong evaluations cannot be excluded.
  Proposed check (needs free cores): build classy with AddressSanitizer and evaluate a few hundred posterior draws
  (incl. a*^2 near 0.25 and extreme theta_s) at 1 thread.
- Accepted 5,274-5,432 per chain; ~19.4 k weight per chain.
- Strict (50 % burn) 16-D R-1 vs weight per chain: 9.8k 0.069, 10.8k 0.056, 11.8k 0.052, 12.8k 0.046, 13.7k 0.042,
  14.7k 0.037, 15.6k 0.032, 16.6k 0.050, 17.6k 0.047, 18.5k 0.044, 19.4k 0.045 - plateau ~0.045 for the last ~4 k weight
  (~20 h). Foreground block 0.026; cosmology block 0.017; cosmology 8 half-chains 0.022. 30 % burn 16-D 0.033.
  95 % bounds spread/sigma: a*^2 0.07, H0 0.10, sigma8 0.10, n_s 0.20.
- Posterior unchanged for 3 days: a*^2 = 0.152 (68 % 0.109-0.196; 99 % edge 0.240, per chain 0.236-0.244);
  P(a* > 0.462) = 0.084; S8 = 0.825 +- 0.008; H0 = 67.04 (66.67-67.42); omega_cdm 0.1187. Trigger: switch.
- The 2 Dec estimate is withdrawn: with 4 chains the 16-D max-eigenvalue statistic is noise-limited around 0.03-0.05;
  at 1/N, a robust 0.02 needs ~2x more samples (~5-6 Dec). The cosmology block is converged.

## Chain 1 (ratppf) STOPPED and audited, 1 Dec 2026
Stopped 11:28 on the user's decision (Gemini's argument: cosmology block converged; grinding the CamSpec foreground
nuisances from 0.045 to 0.02 for another 4-5 days while CLASS segfaults is poor value). Watchdog stopped first, then
SIGTERM (SIGINT is ignored by background jobs of a non-interactive shell); every chain file ends on a complete line.
Final: 5,430 / 5,454 / 5,332 / 5,288 accepted; ~94 h. Analysis script: vortex_mcmc_final.py (50 % burn-in).

### Convergence breakdown (50 % burn-in)
- Per-parameter R-1: all <= 0.011 (worst n_s 0.0105, n_143 0.0073, amp_143x217 0.0073, calTE 0.0065; vtx_s 0.0029).
- Multivariate: all 16 sampled 0.043, worst direction n_143x217 -1.00, amp_143x217 -0.82, tau +0.57, n_217 +0.53,
  logA -0.52 (CamSpec 143x217 foreground, mixed with tau/A_s). Cosmology (7) 0.016; foregrounds (6) 0.026;
  calibrations (3) 0.007.
- Per-chain mean chi2 CamSpec: 10554.96 / 10555.01 / 10554.50 / 10555.38 (max-min 0.88, consistent with sampling
  noise of the chain means; the secondary CamSpec valley would be ~+6). Total chi2 spread 0.98; no chain drifted.

### Final posteriors (4 chains combined, 10,752 rows, ~38.5 k weight)
| | mean | 68 % | 95 % |
|---|---|---|---|
| a*^2 | 0.1515 | 0.109 - 0.194 | 0.069 - 0.232 (99 % upper 0.2395) |
| a* | 0.385 | 0.330 - 0.440 | 0.263 - 0.481 |
| H0 | 67.05 | 66.68 - 67.42 | 66.31 - 67.80 |
| Omega_m | 0.3151 | 0.3103 - 0.3195 | 0.3059 - 0.3241 |
| S8 | 0.8246 | 0.8164 - 0.8326 | 0.8091 - 0.8397 |
| sigma8 | 0.8047 | 0.7995 - 0.8096 | |
| omega_cdm | 0.11870 | 0.11803 - 0.11936 | |
| n_s | 0.9661 | 0.9628 - 0.9694 | |
| tau | 0.0558 | 0.0489 - 0.0628 | |
P(a*^2 < 0.01) = 0; P(a*^2 < 0.02) = 0.0007; P(a*^2 < 0.05) = 0.0085; min a*^2 sampled 0.0134.
P(a* > 0.462) = 0.0795 (92 % inside the trapping bound). P(a*^2 > 0.2244) = 0.043: a fixed c = 0.35 (stability wall at
a*^2 = 0.2244) would have cut 4 % of the posterior -> the pre-registered trigger fires: chain 2 uses
c(a*^2) = 9 a*^2/(6 a*^2 + 2.5) (0.401 at the posterior mean, 0.5625 at the prior edge 0.25).
Significance wording (correcting Gemini's "3.5 sigma, matching the profile one-for-one"): the posterior mean / sd
= 3.5 and the left tail is Gaussian-consistent (P(<0.05) = 0.85 % vs 0.94 % Gaussian), and the profile
Delta(chi2 + nuisance-prior penalty) = 12.2 also gives 3.5 sigma - but on chi2 alone the profile gain is 7.3 (2.7 sigma):
LCDM's best fit pays 5.3 in the A_planck / calTE / calEE Gaussian priors. Legitimate (Planck's own priors), but must
be stated. a*^2 = 0 sits on the prior boundary, so "sigma" is heuristic.
Saved: planck_runs/mcmc/ratppf_final.covmat (16 sampled params; seed for chain 2/3), ratppf_final_samples.txt.

### Sanitizer audit of the CLASS build (the 3 segfaults in 3 modules)
Separate copy of the installed source (class_ide/class_public-3.4.2, identical to the site-packages classy source;
vortex code paths: VTX fluid w(a), dw/da, numerical integral_fld, plus IDE code inactive at ide_Gamma = 0) built in
the scratchpad; harness main/asan_loop.c runs input -> background -> thermo -> perturbations -> primordial -> fourier
-> transfer -> harmonic -> lensing -> free in ONE process over many .ini files, with classy-style partial cleanup on a
failed module. Points (vortex_san_points.py, the exact CLASS input dict captured from Cobaya's classy wrapper): 250
posterior draws, 100 proposal-like jumps (1-3 x the Cobaya proposal scale), 30 boundary points (a*^2 = 0.0005-0.25 x
extreme corners; 100 theta_s at 1.0305 / 1.0595, i.e. the shooting near the prior edges).
- ASan + UBSan (-O1 -g -fsanitize=address,undefined, OMP 2, 4 jobs): 380 / 380 points through lensing, 0 failures,
  0 AddressSanitizer reports. UBSan: only stock-CLASS idioms - misaligned double* in tools/evolver_ndf15.c (pointer
  arrays carved from one malloc) and null-pointer arithmetic in tools/parser.c:447/480; nothing in the vortex code.
- TSan (-fsanitize=thread, OMP 2, 42 points incl. the boundary points): 42 / 42 ok, 0 data races.
- Interpretation: no systematic memory error or race. A rare point-specific bug is NOT excluded: the chains crashed
  ~3 times in ~70 k calls, so a point-triggered bug would show ~0.02 times in 380 points. (MSan for uninitialised
  reads is not available on macOS.) Remaining candidates: a rare input, the -O3 build (UB that only bites optimised
  code, e.g. the misaligned accesses), or the classy wrapper. Mitigation for chain 2: watchdog + log every proposal
  before computing it, so a crash point can be replayed under ASan.

### Replay validation of Chain 1 (vortex_mcmc_replay.py, 200 thinned samples, fresh processes, same build)
- 199 / 200 recomputed: d(-lnpost) mean +0.013, sd 0.147, max |0.377|; all of it in CamSpec (d chi2 sd 0.29, max
  0.75; every other likelihood <= 0.013). = the known CamSpec numerical noise (0.2-0.3 in chi2). No systematic offset,
  no outliers beyond the noise envelope (largest of 199 ~ 2.6 sigma of the noise). Chain 1 is validated as-is.
- 1 / 200 (row 2644, a*^2 = 0.210): CLASS's 100 theta_s -> H0 root finder returns h = nan at exactly
  100 theta_s = 1.0418489 (the 8-digit value written in the chain file) but converges at +-1e-7 (H0 = 66.6066, the
  logged value). An isolated root-finder failure at an exact input; the chain's unrounded value converged. Benign
  (an error, rejected by Cobaya - not a segfault).

### Dynamic-c grid in hi_class (vortex_hiclass_dync_grid.py; chain-1 posterior-mean cosmology, ratbraid settings,
stability tests on, chain outputs)
a*^2 = 0.001 ... 0.25 (16 values, incl. 0.224 and the prior edge): all ok. Braided vs unbraided rational law:
| a*^2 | c | sigma8 braid / PPF | C_pp(L=100) ratio | TT l=2-30 ratio |
| 0.010 | 0.035 | 0.8063 / 0.8055 | 1.0044 | 0.9972 |
| 0.126 | 0.348 | 0.8123 / 0.8050 | 1.0344 | 0.9665 |
| 0.152 | 0.401 | 0.8130 / 0.8046 | 1.0391 | 0.9620 |
| 0.250 | 0.5625 | 0.8140 / 0.8030 | 1.0529 | 0.9505 |
Smooth in a*^2; braiding switches off cleanly as a*^2 -> 0.

### Thread benchmark (4 concurrent processes on the 4P + 4E M1; same points)
- CLASS (vtx_form = 1, full chain outputs): OMP 2: 9.8 s/point; OMP 1: 16.3 s/point.
- hi_class braided, dynamic c: OMP 2: 16.0 s/point; OMP 1: 22.7 s/point.
-> keep OMP_NUM_THREADS = 2 (Gemini's OMP 1 / P-cores-only suggestion is slower here). hi_class costs only ~1.6x CLASS.

### Status / next
Chain 1 done and validated. Chain 2 (braided rational, hi_class, dynamic c, seeded with ratppf_final.covmat) needs:
vortex_pr4act_mcmc.py support for ratbraid with theta_s sampling (check hi_class's 100*theta_s shooting with smg),
the dynamic c(vtx_s) translation in the hi_class bridge, per-proposal logging, the watchdog. Awaiting go-ahead.

## Chain 2 (ratbraid, dynamic braiding) LAUNCHED, 1 Dec 2026 ~16:30

Pre-registered trigger fired (Chain 1: 99 % upper edge of a*^2 = 0.240 > 0.21), so Chain 2 samples the braided
rational law in hi_class (depth_form_smg = 1, pure G3, alpha_B = c Omega_DE) with the DYNAMIC braiding
c(a*^2) = 1.5 c_min = 9 a*^2 / (6 a*^2 + 2.5), not c = 0.35 fixed. Same likelihood stack, priors (a*^2 in [0, 0.25])
and sampler settings as Chain 1 (drag, Rminus1_stop 0.02, 4 independent chains, OMP 2 each).

Pre-launch checks:
- hi_class theta_s shooting with smg braiding works: at a*^2 = 0.001 / 0.152 / 0.25, 100 theta_s from an H0 = 67.046 run
  returns H0 = 67.0459 (all three); the prior edges 1.0305 / 1.0595 converge (H0 63.4-64.0 / 71.6-73.7). ~8.7 s/point
  unloaded. So Chain 2 samples 100 theta_s with H0 derived, like Chain 1.
- dynamic-c grid a*^2 = 0.001-0.25 all ok (Chain 1 audit section).
- End-to-end: an accidental 10-min test chain (harness bug: the run() patch did not apply) ran the full Cobaya model,
  accepted 17 points at -log post 6301.6-6307.8 (Chain 1 samples ~6306), no errors. Its files were moved out of
  planck_runs/mcmc (scratchpad) so the real chain 1 did not resume from them.

Changes (lessons from Chain 1):
- vortex_hiclass_cobaya.py bridge: braid_c = "dynamic" -> 9 s/(6 s + 2.5) from the same call's vtx_s (Cobaya passes
  sampled params + extra_args in one set() call). Optional VORTEX_PROPOSAL_LOG: every input is appended + fsync'ed
  BEFORE the computation -> planck_runs/mcmc/proposals_ratbraid_<k>.txt; after a segfault the last line is the crash
  point, to replay under the ASan build.
- vortex_pr4act_mcmc.py (Chain 1 version kept in the session scratchpad): ratbraid gets theta_s sampling, dynamic c, the
  Chain 1 posterior covmat (ratppf_final.covmat, same 16 parameters), classy speed 0.1, and DISPERSED starts: chain k
  starts at a Chain 1 posterior sample with a*^2 near the 10/37/63/90 % quantile:
    k=1 a*^2 0.098 tau 0.062 | k=2 0.137 tau 0.056 | k=3 0.169 tau 0.042 | k=4 0.210 tau 0.062  (theta_s 1.0416-1.0418)
  Chain 1 started all chains at one point, which made the inter-chain R-1 slow; dispersed starts make the inter-chain
  test meaningful from the start (expect high R-1 early).
- Watchdog restarted for ratbraid (STOP_WATCHDOG removed).

Expected cost: hi_class ~16 s/point with 4 chains vs CLASS ~10 s -> roughly 1.6x Chain 1's ~94 h if mixing is similar,
i.e. ~6 days; the better covmat may shorten burn-in. Known harmless message at process exit:
"'_HiClassBridge' object has no attribute 'empty'" (hiclassy destructor).

### Chain 2 progress check, 2 Dec 2026 11:58 (19.5 h)

- All 4 chains running, no crash, no relaunch. 641 / 700 / 650 / 640 accepted, ~2,400 steps each (acceptance 27-30 %).
- Logged braid_c equals 9 s/(6 s + 2.5) exactly in all ~8,900 proposals (a*^2 from 5e-5 to 0.2498).
- Multivariate inter-chain R-1 = 0.176 (target 0.02); worst single parameter n_143 0.044, vtx_s 0.022. Not converged.
- PRELIMINARY: a*^2 = 0.1445 (68 %: 0.104-0.188; 99 % upper 0.231), P(a* > 0.462) = 0.034, H0 = 67.14,
  S8 = 0.8255 +- 0.0075, sigma8 = 0.8071. Chain 1 final: a*^2 = 0.1515, H0 = 67.05, S8 = 0.8246.
- Speed: median 31 s/step vs 17.5 for Chain 1 (1.8x). ~33 accepted/h/chain -> Chain 1's ~5,400 accepted per chain around
  8 Dec. That is a sample-count target, not a convergence forecast.
- Memory: ~3.2-3.8 GB footprint per chain (~14 GB on an 8 GB machine, swap ~9 GB, heavy compression). NOT a leak: a fresh
  process has 3.4-3.5 GB; hi_class and CLASS alone stay at ~580 MB over 12 evaluations.
- Resume tested on a COPY of chain 1 in the scratchpad: loads the 643 points and continues, so the watchdog path works.
- CORRECTION to the launch entry: a shared start does not make the inter-chain R-1 "slow"; it makes it optimistic early on
  (under-dispersed). Dispersed starts make the test more honest, not faster. That chain 1's plateau came from the shared
  start was never shown.
- "'_HiClassBridge' object has no attribute 'empty'": empty() exists, an explicit call and del both work, and a plain exit
  with a live instance does not reproduce it. Seen only in the check-mode sys.exit(), so probably interpreter teardown;
  the cause is NOT established (the launch entry's "harmless destructor" was an assumption).

### Chain 2 progress check, 2 Dec 2026 18:49 (26.4 h)

- All 4 chains running since launch, no crash, no relaunch. 894 / 970 / 912 / 884 accepted, ~3,260 steps each.
- Multivariate inter-chain R-1 = 0.098 (0.176 at 11:58; target 0.02). Worst single parameter n_143 0.052; vtx_s 0.002.
- PRELIMINARY: a*^2 = 0.1453 (68 %: 0.106-0.187; 99 % upper 0.234), P(a* > 0.462) = 0.040, H0 = 67.14,
  S8 = 0.8261 +- 0.0077. Per-chain mean CamSpec chi2 (50 % burn) 10554.18 / 53.57 / 54.13 / 54.77: no valley drift.
- Speed, last 6 h: ~27.6 s/step, ~38 accepted/h/chain -> ~5,400 accepted per chain around 7 Dec evening.
- Memory footprints unchanged (3.2-3.7 GB), swap 5.6 GB (8.7 GB at midday), disk 28 GB free.

### Chain 2 progress check, 3 Dec 2026 11:19 (42.9 h)

- All 4 chains running since launch, no crash, no relaunch. 1456 / 1573 / 1487 / 1465 accepted, ~5,400 steps each.
- Multivariate inter-chain R-1 = 0.086 (0.176 -> 0.098 -> 0.086; target 0.02). Worst single parameter n_143x217 0.044;
  vtx_s 0.010.
- PRELIMINARY: a*^2 = 0.1493 (68 %: 0.108-0.191; 99 % upper 0.237), P(a* > 0.462) = 0.058, H0 = 67.16,
  S8 = 0.8251 +- 0.0076. Per-chain mean CamSpec chi2 (50 % burn) 10553.51 / 54.27 / 54.23 / 53.65: no valley drift.
- Speed ~28.2 s/step, ~35 accepted/h/chain -> ~5,400 accepted per chain around the night of 7-8 Dec.
- Memory footprints unchanged (3.1-3.8 GB), swap 5.0 GB, disk 27 GB free.

### Chain 2 progress check, 4 Dec 2026 19:59 (75.5 h)

- All 4 chains running since launch, no crash, no relaunch. 2787 / 2858 / 2829 / 2770 accepted, ~10,060 steps each.
- Multivariate inter-chain R-1 (16 params): 0.031 with the status script's 30 % burn-in (0.086 on 3 Dec); 0.053 with
  the 50 % burn-in of vortex_mcmc_final.py (the convention used for Chain 1's final numbers). Blocks (50 %): cosmology
  0.035, foregrounds 0.041, calibrations 0.003. Worst direction: amp_143x217 / logA / tau_reio / amp_143, the same
  CamSpec-foreground-amplitude direction that limited Chain 1. Per-parameter R-1 all <= 0.010.
- PRELIMINARY: a*^2 = 0.1502 (68 %: 0.110-0.190; 99 % upper 0.239), P(a* > 0.462) = 0.058, H0 = 67.17,
  S8 = 0.8248 +- 0.0077. Per-chain mean a*^2 (50 % burn) 0.1509 / 0.1491 / 0.1504 / 0.1511; CamSpec chi2
  10553.70 / 53.72 / 54.03 / 54.05: chains agree, no valley drift.
- Speed, last 12 h: ~25.5 s/step, ~41 accepted/h/chain (faster since the long-running Safari web process is gone)
  -> ~5,400 accepted per chain around 7 Dec late morning.
- Memory unchanged (3.2-3.5 GB per chain), swap 5.7 GB, disk 28 GB free.

### Chain 2 progress check, 5 Dec 2026 20:40 (100.2 h)

- All 4 chains running since launch, no crash, no relaunch. 3876 / 3952 / 3965 / 3936 accepted, ~13,980 steps each.
- Multivariate inter-chain R-1 (16 params, 50 % burn-in) = 0.0244 (0.053 on 4 Dec; 30 % burn-in 0.024). Blocks: cosmology
  0.009, foregrounds 0.018, calibrations 0.005. Worst direction now tau_reio / logA (with A_planck, n_143x217).
  Per-parameter R-1 all <= 0.011 (vtx_s 0.0005). Chain 1 never got below ~0.043 on this measure.
  Cobaya's own within-chain R-1 (progress files) is 0.09-0.19, so the chains will NOT stop themselves soon.
- PRELIMINARY (50 % burn): a*^2 = 0.1483 (68 %: 0.108-0.187; 95 %: 0.070-0.225; 99 % upper 0.236),
  P(a*^2 < 0.02) = 0.0001, P(a*^2 < 0.05) = 0.0040, P(a* > 0.462) = 0.049, P(a*^2 > 0.224) = 0.026;
  H0 = 67.17 (66.81-67.51), S8 = 0.8250 (0.817-0.833), sigma8 = 0.8071, Omega_m = 0.3135, tau = 0.0516, n_s = 0.9665.
  Per-chain mean a*^2 0.1486 / 0.1479 / 0.1494 / 0.1473; CamSpec chi2 10553.65 / 54.05 / 54.67 / 54.24.
  vs Chain 1 final: a*^2 0.1515, H0 67.05, S8 0.8246, tau 0.0558 -> braiding (dynamic c) shifts tau down by ~0.6 sigma,
  everything else well inside 1 sigma.
- Speed, last 12 h: ~21.7 s/step, ~48 accepted/h/chain -> ~5,400 accepted per chain ~7 Dec early morning.
- Memory unchanged (3.2-3.5 GB per chain), swap 6.9 GB. Disk free 21 GB (28 GB on 4 Dec): not from the chains
  (planck_runs/mcmc is 65 MB in total).
- planck_runs/mcmc/ratbraid_final.covmat / _final_samples.txt are an INTERIM snapshot (rewritten at every final-script run).
- Stopping rule needs a decision: the sampler's own criterion will not trigger soon; proposal = stop when the 50 %-burn
  multivariate inter-chain R-1 < 0.02 at two checks >= 12 h apart.

### Chain 2 progress check, 6 Dec 2026 22:40 (126.2 h)

- All 4 chains running since launch, no crash, no relaunch. 4947 / 4962 / 4987 / 5000 accepted, ~17,730 steps each.
- Multivariate inter-chain R-1 (16 params): 50 % burn-in 0.0233 (0.0244 on 5 Dec: nearly flat); 30 % burn-in 0.017
  (below 0.02 for the first time). Blocks (50 %): cosmology 0.012, foregrounds 0.010, calibrations 0.008. Worst
  direction amp_143x217 / tau / logA / amp_217. Per-parameter R-1 all <= 0.008; Cobaya's within-chain R-1 0.06-0.14.
- PRELIMINARY (50 % burn): a*^2 = 0.1483 (68 %: 0.108-0.188; 95 %: 0.070-0.225; 99 % upper 0.236),
  P(a*^2 < 0.05) = 0.0037, P(a* > 0.462) = 0.053, P(a*^2 > 0.224) = 0.027; H0 = 67.16, S8 = 0.8253, tau = 0.0519,
  sigma8 = 0.8073, Omega_m = 0.3135. Essentially unchanged since 5 Dec.
  Per-chain a*^2 0.1490 / 0.1478 / 0.1502 / 0.1461; tau 0.0523 / 0.0517 / 0.0518 / 0.0518.
- Speed, last 12 h: ~24.8 s/step, ~40 accepted/h/chain -> 5,400 accepted per chain ~7 Dec 09:00-12:00.
- RISK: disk free 15.7 GB (21 GB on 5 Dec, 28 GB on 4 Dec); no large new user files. macOS 27.2.1 (3.3 GB, restart)
  is pending with AutomaticallyInstallMacOSUpdates = 1 and an MSUPrepareUpdate snapshot present. An automatic restart
  would stop the chains AND the watchdog; Cobaya resume works (tested 2 Dec), but a manual relaunch would be needed.
  Settings not changed (the user's call).
- Stopping rule still undecided (proposal on 5 Dec: 50 %-burn multivariate R-1 < 0.02 at two checks >= 12 h apart).

### Chain 2 progress check, 7 Dec 2026 12:09 (139.7 h) + noise floor of the convergence test

- All 4 chains running since launch, no crash, no relaunch. 5511 / 5501 / 5490 / 5535 accepted (past Chain 1's final
  ~5,400), ~19,680 steps each.
- Multivariate inter-chain R-1 (16 params): 50 % burn-in 0.0298 (0.0233 on 6 Dec); 30 % burn-in 0.020. Blocks (50 %):
  cosmology 0.014, foregrounds 0.014, calibrations 0.011. Per-parameter R-1 all <= 0.007.
- Posterior (50 % burn) unchanged for 3 days: a*^2 = 0.1487 (68 %: 0.110-0.188; 95 %: 0.071-0.225; 99 % upper 0.236),
  P(a*^2 < 0.05) = 0.0032, P(a* > 0.462) = 0.054, P(a*^2 > 0.224) = 0.028; H0 = 67.16, S8 = 0.8252, tau = 0.0519,
  sigma8 = 0.8073, Omega_m = 0.3135.
- Risks unchanged: macOS 27.2.1 still pending with automatic install on; disk free 16 GB.

NOISE FLOOR (new script vortex_mcmc_rfloor.py): with 4 chains B has 3 dof, so max eig(W^-1 B) > 0 even for perfect
mixing, ~ max eig(Wishart_d(3)/3) / n_eff. n_eff from integrated autocorrelation times (weights expanded, 50 % burn,
Sokal window 5); then 2000 simulations of 4 perfectly mixed Gaussian chains, R-1 computed as in vortex_mcmc_final.py.
  Chain 2: IAT median ~35 steps (max 51-120: vtx_s, amp_217, n_143x217) -> n_eff median ~283 per chain.
     perfect mixing, d = 16: R-1 median 0.029 (68 %: 0.022-0.036; P(< 0.02) = 0.08)   observed 0.030
     perfect mixing, d = 7:  R-1 median 0.015 (68 %: 0.010-0.021)                       observed cosmology 0.014
  Chain 1: IAT median ~42 -> n_eff median ~232.
     perfect mixing, d = 16: R-1 median 0.035 (68 %: 0.028-0.045; P(< 0.02) = 0.01)   observed final 0.043
     perfect mixing, d = 7:  R-1 median 0.018 (68 %: 0.012-0.025)                       observed cosmology 0.016
=> Both chains are CONSISTENT WITH PERFECT MIXING at their sample size. The 16-parameter 0.02 target was not reachable
   at ~5,400 accepted per chain with 4 chains (it needs n_eff ~400, i.e. ~1.5x more samples). The "plateau" of Chain 1
   at 0.043 was (mostly) the noise floor of the test, not unconverged chains: this CORRECTS the earlier reading of
   Chain 1 as not converged. Caveats: Gaussian approximation, IAT estimates noisy (factor ~1.5 between parameters);
   the test cannot exclude a slow mode the chains never visited (dispersed starts in Chain 2 make that less likely).
   A better target for 4 chains is "observed R-1 within the 68-95 % range of the perfect-mixing floor".

## Chain 2 (ratbraid, dynamic c) STOPPED and finalized, 7 Dec 2026 12:37

Stopped after 142 h (decision from the 7 Dec check: observed R-1 equals the perfect-mixing noise floor). Final counts
5532 / 5520 / 5509 / 5545 accepted, 78,971 steps in total, ZERO crashes in hi_class (Chain 1 in CLASS had 3 segfaults
+ 1 silent stop). Watchdog stopped (STOP_WATCHDOG in place). Reports: planck_runs/mcmc/final_ratbraid_report.txt,
final_ratppf_report.txt (re-run), chain12_compare.txt; ratbraid_final.covmat / _final_samples.txt are now FINAL.

Final convergence (50 % burn): multivariate R-1 0.029 (floor for perfect mixing at n_eff ~283: 0.029, 68 % 0.022-0.036),
cosmology 0.013, foregrounds 0.013, calibrations 0.010; per-parameter <= 0.0074. Per-chain mean CamSpec chi2
10553.84 / 53.91 / 54.51 / 54.23 (spread 0.67): no valley splitting. Best sample -lnpost 6297.18 at a*^2 = 0.151
(Chain 1: 6300.17 at 0.115; different codes, see offset below).

| (mean +- sd)  | Chain 1 (CLASS PPF)  | Chain 2 (hi_class, braided) | shift / sd1 |
|---------------|----------------------|-----------------------------|-------------|
| a*^2          | 0.1515 +- 0.0419     | 0.1486 +- 0.0390 (68 % 0.109-0.188, 95 % 0.071-0.225, 99 % < 0.236) | -0.07 |
| c (derived)   | -                    | 0.389 +- 0.078              |             |
| ln(1e10 A_s)  | 3.0443 +- 0.0128     | 3.0330 +- 0.0125            | -0.88       |
| tau           | 0.0558 +- 0.0070     | 0.0519 +- 0.0067            | -0.56       |
| lnA - 2 tau   | 2.9327 +- 0.0046     | 2.9293 +- 0.0046            | -0.76       |
| n_s           | 0.9661 +- 0.0033     | 0.9665 +- 0.0033            | +0.13       |
| omega_cdm     | 0.11870 +- 0.00066   | 0.11846 +- 0.00063          | -0.37       |
| H0            | 67.05 +- 0.38        | 67.16 +- 0.34               | +0.31       |
| Omega_m       | 0.3151 +- 0.0047     | 0.3135 +- 0.0042            | -0.34       |
| sigma8        | 0.8047 +- 0.0052     | 0.8073 +- 0.0049            | +0.50       |
| S8            | 0.8246 +- 0.0080     | 0.8252 +- 0.0077            | +0.08       |
Chain 2 probabilities: P(a*^2 < 0.05) = 0.0032 (Chain 1 0.0085), P(a* > 0.462) = 0.054 (0.080),
P(a*^2 > 0.224) = 0.027 (0.043); min a*^2 sampled 0.0138.

sigma8 decomposition (vortex_chain12_compare.py, theory at the posterior means): CLASS PPF at Chain 1 mean 0.80468 ->
CLASS PPF at Chain 2 mean 0.79925 (parameter shift -0.68 %) -> hi_class braided at Chain 2 mean 0.80744 (braiding at
fixed parameters +1.02 %); net +0.34 %. So the posterior absorbs ~2/3 of the braided growth boost, through LOWER A_s
(ln A_s -0.011, more than 2 Delta tau = -0.008: A_s e^{-2 tau} itself drops 0.35 %) and lower Omega_m; S8 moves +0.08 sd.
hi_class's sigma8 does respond to braiding (+1.02 % at fixed parameters), i.e. it comes from the braided P(k).
Notes on Gemini's reading: confirmed in substance; "sharper preference over LCDM" does NOT follow from a smaller
P(a*^2 < 0.05) (that needs the evidence / profile), and 0.240 -> 0.236 for the 99 % edge is within MC noise.

### hi_class - CLASS offset in LCDM, calibrated over the posterior (vortex_hiclass_offset_lcdm.py)
50 LCDM points drawn from N(LCDM best fit, lcdm_start.covmat), full Chain 3 Cobaya model with CLASS vs the same with
hi_class in its LCDM limit (hilcdm). Delta chi2 (hi - CLASS): mean -0.404 +- 0.068 (s.e.), sd 0.48 per point
(CamSpec -0.25 +- 0.06, sd 0.45 ~ two CamSpec evaluations with 0.29 noise each; ACT lensing -0.10; low-l TT -0.055;
BAO/SN 0). => Delta ln L = +0.20 +- 0.03 to SUBTRACT from Chain 2's ln L before comparing with Chain 3. The earlier
single-point offsets (+1.18, +1.13, +0.57, -0.80) were dominated by point-to-point CamSpec noise. Assumes the code
offset is the same for the braided model (not testable directly: no braiding-free hi_class version of the PPF law).
Summary file: planck_runs/mcmc/offset_lcdm_summary.txt.

### ISW over the Chain 2 posterior (vortex_isw_posterior.py, 100 weighted draws)
Proxy C_l^{T phi}, l = 2-100, template amplitude with Knox weights; reference CLASS LCDM at the LCDM best fit.
  A_braid / LCDM:          0.614 (68 %: 0.535-0.692; 95 %: 0.433-0.765)
  A_braid / PPF (same p.): 0.650 (68 %: 0.573-0.729; 95 %: 0.480-0.786)   bands l=2-10: 0.78, 11-30: 0.66, 31-100: 0.59
  A_PPF / LCDM:            0.946 (0.924-0.966)
  sign positive at every l = 2-100 in all 100 draws; corr(A, a*^2) = -0.98 (larger a*^2 -> larger c -> more suppression).
=> The dynamic-c braided law keeps the ISW sign but suppresses the ISW-lensing amplitude by ~40 %. Galaxy-ISW
cross-correlation measurements find amplitudes consistent with LCDM at ~20-25 % precision (literature values to be
checked before quoting), so this is a ~1.5-2 sigma tension, NOT an exclusion. Caveats: C^{T phi} is a proxy (lensing
kernel z ~ 2; galaxy samples at z < 1, where the dark energy and braiding matter more, so the true galaxy-ISW
suppression could be LARGER). A real T x galaxy computation (number-count C_l with a DES/DESI-like n(z)) is the next test.

### Chain 3 (LCDM, CLASS) prepared, NOT launched
- planck_runs/mcmc/lcdm_start.covmat (vortex_lcdm_covmat.py): Chain 1 covmat conditioned on a*^2 (Schur complement).
  Only slightly narrower than the marginal (omega_cdm sd ratio 0.935, others >= 0.98), so the distinction barely matters.
- vortex_pr4act_mcmc.py: lcdm uses that covmat and dispersed starts, N(best fit, 4 x covmat) (2 sigma), seed 3000 + k.
  Check mode OK: 15 sampled params; starts tau = 0.063 / 0.061 / 0.023 / 0.083, logA 2.99-3.10.
  Chain 2 version of the script saved as planck_runs/mcmc/vortex_pr4act_mcmc.chain2.py.
- The launch (4 chains + watchdog) was held: the permission check blocked starting multi-day background jobs without
  the user's explicit go-ahead.

## Chain 3 (LCDM, CLASS) launched + galaxy-ISW (T x g) over the Chain 2 posterior, 7 Dec 2026

### Chain 3 launch
- User go-ahead given 7 Dec. 4 chains + watchdog started ~15:00 (STOP_WATCHDOG removed). Starts are dispersed (2 sigma,
  tau 0.023-0.083). By 15:22: 46-52 steps per chain, acceptance ~0.28, no errors in the logs.
- Check due at ~500 accepted per chain: are the per-chain mean CamSpec chi^2 values equal (no secondary-valley
  trapping of the tau = 0.023 chain)?

### Galaxy-ISW, T x g (vortex_isw_tg_posterior.py)
- CLASS/hi_class compute no C_l^{Td}: source/harmonic.c forces has_td = FALSE, and classy density_cl never returns 'td'.
  So it is computed here in Limber from the codes' own linear transfer functions: synchronous delta_m and
  gauge-invariant phi + psi. These are full hi_class perturbations, not quasi-static.
  - C^Tg = int dz W b / chi^2 P_R T_dm (-H d_z T_W).
  - Gaussian windows at z = 0.1 / 0.3 / 0.5 / 0.7 / 1.0 (widths 0.05 / 0.1 / 0.1 / 0.12 / 0.3), b = 1, l = 2-100.
  - Template weights (2l+1) / (C^TT C^gg).
  - Same 100 seed-77 draws as the C_l^Tphi run.
- Results: planck_runs/mcmc/isw_tg_ratbraid_summary.txt. A_bnorm is the bias-normalized amplitude a survey would report
  after fitting b from its own C^gg under a LCDM fiducial.

  | window z | A_raw braid/LCDM (68 %) | A_bnorm braid/LCDM (68 %) | braid/PPF same params |
  |---|---|---|---|
  | 0.1 | 0.987 (0.973-1.000) | 0.977 (0.968-0.986) | 0.980 |
  | 0.3 | 0.941 (0.922-0.956) | 0.928 (0.912-0.943) | 0.911 |
  | 0.5 | 0.846 (0.808-0.884) | 0.834 (0.797-0.872) | 0.809 |
  | 0.7 | 0.717 (0.647-0.786) | 0.708 (0.635-0.781) | 0.690 |
  | 1.0 | 0.608 (0.513-0.700) | 0.603 (0.509-0.695) | 0.601 |

  - The sign is positive in all 100 draws, in all bins.
  - The l >= 10 band agrees within 0.02, so the result is not driven by Limber at l < 10.
  - Bias normalization changes A by <= 0.013 (growth boost ~1 %).
- **Correction to my own earlier caveat.** I had written that low-z galaxy-ISW suppression "could be larger" than the
  C^Tphi proxy's. It is the opposite. The k = 0.02/Mpc diagnostic gives the braided/unbraided potential decay rate
  d_z(phi+psi):
  - 0.97 at z = 0.1, 0.79 at z = 0.5, 0.47 at z = 1, 0.10 at z = 2.
  - So braiding mainly slows the potential decay at z >~ 0.7, where LCDM decay is small anyway. At z -> 0 the rates
    converge: Sigma's growth flattens as Omega_DE saturates.
  - The C^Tphi proxy weights z ~ 1-2, hence its 0.61. Low-z galaxy samples see 0.85-0.98.
- **Literature comparison** (values from search summaries; not yet read from the papers' tables):
  - Legacy Survey x Planck: A = 0.98 +- 0.35 (Hang et al. 2021).
  - unWISE samples: 0.7-1.0, errors +-0.34-0.52 (arXiv:2110.13959).
  - RACS: 0.94 +0.42/-0.41 (arXiv:2204.13436).
  - Planck 2015 XXI combined: ~4 sigma detection, i.e. sigma(A) ~ 0.25 (my inference). Most of the S/N there comes
    from NVSS (z ~ 1) and Planck lensing.
  - Prediction vs data: z ~ 0.3-0.5 samples predict 0.83-0.93, vs 0.98 +- 0.35: < 0.5 sigma. An NVSS-like z ~ 1 sample
    predicts 0.60 +- 0.10, vs sigma ~ 0.4: ~1 sigma.
  - **Verdict: no meaningful galaxy-ISW tension at current precision.** My earlier "~1.5-2 sigma" (from the C^Tphi proxy
    vs sigma ~ 0.2-0.25) overstated it and is withdrawn.
- **What would test it:** the signature is the redshift trend. A(z) falls from ~0.98 (z = 0.1) to ~0.6 (z = 1),
  falling faster at larger a*^2 (corr -0.99 at z >= 0.7). LCDM is flat at 1. Tomographic ISW with DESI LRG/QSO or
  Euclid x CMB at z = 0.7-1.5, with sigma(A) ~ 0.1 per bin, could separate them at ~3-4 sigma. ISW-lensing C^Tphi at
  0.61 (sigma ~ 0.15-0.2 from Planck/ACT/SO) is the other lever.
- Caveats:
  - Limber is used throughout, though the l >= 10 check agrees.
  - Gaussian windows, constant bias, no magnification or RSD.
  - Synchronous-gauge delta_m: gauge corrections ~(aH/k)^2 at l = 2.
  - The literature errors are from summaries.

### Galaxy-ISW follow-up: background vs braiding split, and the unWISE tomographic comparison (7 Dec 2026)
- **Script extended:** vortex_isw_tg_posterior.py now takes [ratbraid|ratppf] [std|unwise].
  - "unwise" = Gaussian stand-ins for the Blue / Green / Red samples: z = 0.6 / 1.1 / 1.5, widths 0.25 / 0.35 / 0.45.
    These are not the measured dN/dz.
  - Summary: planck_runs/mcmc/isw_tg_split_summary.txt.
- **Background vs braiding split.** Chain 1 (unbraided rational law, CLASS PPF), 100 draws, bias-normalized A / LCDM:
  - z = 0.1 / 0.3 / 0.5 / 0.7 / 1.0 / 1.1 / 1.5: 1.012 / 1.032 / 1.042 / 1.035 / 1.010 / 1.001 / 0.958.
  - So the unbraided background slightly *raises* galaxy-ISW at z <= 1 (+1 to +4 %), and lowers it only at z ~ 1.5
    (-4 %).
  - The whole 0.98 -> 0.60 slope is braiding. Same-parameter braid/PPF: 0.97 / 0.91 / 0.81 / 0.69 / 0.60 / 0.58 / 0.47.
  - Gemini's reading was that "the phantom branch (w < -1 above z ~ 0.48) and braiding stack" to suppress ISW. It is
    wrong on two counts:
    - the crossing is at z = 0.30 (Omega_m-locked, Test 2);
    - the phantom background works the other way at z <= 1.
  - Gemini's QS kernel d ln(Phi+Psi)/d ln a ~ f - 1 + d ln Sigma / d ln a is the right picture. The braiding term
    d ln Sigma / d ln a is what offsets the decay at z > 0.7.
- **Chain 2, unWISE-like windows,** bias-normalized braid / LCDM, mean (68 %):
  - z = 0.6: 0.800 (0.754-0.846).
  - z = 1.1: 0.578 (0.480-0.674).
  - z = 1.5: 0.446 (0.325-0.567).
  - corr with a*^2: -0.97 / -0.99 / -1.00.
  - Sign: positive in 99/100 draws. One draw (a*^2 = 0.246, the 99th-percentile tail) has mixed-sign C^Tg in some
    bin/l, with A(z = 1.5) = 0.12: the potential stops decaying there.
- **unWISE measurements,** verified verbatim from arXiv:2110.13959v2 Sec. 5.1 / Table 2 (Krolewski & Ferraro, JCAP):
  - Blue 0.73 +- 0.34, Green 1.00 +- 0.39, Red 1.14 +- 0.52; combined 0.96 +- 0.30 (3.2 sigma).
  - Fiducial: Planck 2018 ML LCDM, Omega_m = 0.3096.
  - Magnification is modelled: "15-20 % of the g Phi-dot term" for Green and Red; s = 0.455 / 0.648 / 0.842.
  - chi^2 against the three samples (diagonal errors, ignoring inter-sample correlation):
    LCDM 0.70, Chain 1 PPF 0.91, Chain 2 braided 2.99.
  - Delta chi^2 ~ +2.3 against the braided posterior mean, about 1.5 sigma. It is driven by Green (1.1 sigma) and
    Red (1.3 sigma); Blue fits braided slightly better than LCDM.
- **Revised verdict.**
  - Low-z samples (2MASS / WISE / Legacy-like, z <= 0.5): no tension (< 0.5 sigma).
  - unWISE Green / Red (z ~ 1.1-1.5): a mild ~1.5 sigma preference for LCDM over the braided prediction.
  - So galaxy-ISW is not a non-issue. The tension sits in the tomographic high-z bins, which is where the model makes
    its prediction. The earlier withdrawal of the "1.5-2 sigma" (proxy-based) is replaced by this ~1.5 sigma from the
    actual unWISE z > 1 samples, after the caveats below.
- **Caveats** (these could move it by a few tenths of sigma):
  - Gaussian windows instead of the unWISE dN/dz.
  - No magnification term: 15-20 % of the unWISE signal at Green / Red. It is Weyl-potential-weighted, so it is
    suppressed like C^Tphi (~0.5-0.6), and including it would barely change the ratio.
  - The three samples overlap in z, so their errors are correlated and the diagonal chi^2 overcounts.
  - Template-shape differences: with braiding, A(l) is not flat.
  - Not yet compared: Planck 2015 NVSS (z ~ 1) and the DESI/Legacy tomographic results.
- **Next:**
  - (a) Use the unWISE public dN/dz and s values, with a magnification term, if a public cross-spectrum likelihood
    exists (needs a download, so ask first).
  - (b) Feed the A(z) curve into the MCEvidence step as a separate data point. Do not fold it into the chains.
- **Chain 3 incident.**
  - What happened: lcdm chain 2 died silently (no traceback) at ~15:26-15:29, while 4 extra T x g processes were
    running alongside the 4 chains on the 8 GB machine.
  - Likely cause: memory-pressure kill (not confirmed).
  - The watchdog relaunched it at 15:29 and Cobaya resumed from its saved sample. Its progress counter restarted, but
    the samples are kept.
  - Rule from now on: no extra jobs beyond 1 light process while Chain 3 runs.

### CORRECTION (7 Dec 2026): the phantom-crossing redshift of the law in the chains is z ~ 0.47, not 0.30
- **My error.** In the previous entry I "corrected" Gemini's z_cross ~ 0.48 to 0.30. Gemini then conceded. Both steps
  were wrong.
  - z_cross = (1 - Omega_m)/(2 + Omega_m) ~ 0.30 is the **v1 linear law**, w = -1 + (1-Om)a*^2 - 3a*^2 z/(1+z).
  - The v2 depth law and the rational law (CLASS vtx_form = 1, hi_class depth_form_smg = 1, i.e. Chains 1-3) cross at
    u = Omega_m(1+z)^3 = 1, so z_cross = Omega_m^{-1/3} - 1: 0.47 at Omega_m = 0.3135 (Chain 2), 0.48 at 0.3088.
  - The v2 paper states 0.48 correctly. Test 2 near the top of this file and the "phantom phase at z > 0.30" no-go note
    are v1-era statements. Read them as v1.
- **CLASS check** (rational law, a*^2 = 0.15, Omega_m = 0.319): w = -0.845 / -0.947 / -1.011 / -1.131 / -1.200 at
  z = 0 / 0.3 / 0.5 / 1.0 / 1.5.
  - rho_DE / rho_DE0 = 1.000 / 1.087 / 1.097 (max near z ~ 0.47) / 1.030 / 0.921. It falls below today's value at
    z ~ 1.15.
  - So the qualitative explanation of Chain 1's galaxy-ISW pattern holds, with the crossing placed at z ~ 0.47:
    - more DE than today at z < 1.15 means slightly faster potential decay, +1 to +4 %;
    - less DE by z ~ 1.5 means -4 %.
- **Other points from the pasted analysis:**
  - The mixed-sign draw (a*^2 = 0.246, c = 0.557) is one posterior draw near the 99th percentile. It is not "the upper
    edge of the prior": the prior extends further.
  - "99 % of the posterior strictly positive" is 99/100 draws, i.e. ~1 +- 1 % mixed.
  - Correlated Green/Red errors: positive correlation with same-sign residuals does lower chi^2. The direction is right,
    but the size ("a couple tenths of sigma") is unverified.
  - The two-tier framing (Chain 1 flagship, Chain 2 covariant) misses one point. In single-field G3 the rational law's
    w = -1 crossing is stable only for c >= c_min = 6a*^2/(6a*^2 + 2.5). Chain 1 (PPF) is a phenomenological closure
    with no stable covariant realization in this class. Its "zero ISW tension" belongs to PPF, not to a theory.
    Hence the c_min run below: the least ISW suppression any stable G3 version of the law can give.

### Galaxy-ISW at the minimal stable braiding, c = c_min(a*^2) (7 Dec 2026)
- **Setup.**
  - Script: vortex_isw_tg_posterior.py, with BRAID_CFAC=1.0 (c = c_min = 6a*^2/(6a*^2 + 2.5)). The chain used 1.5.
  - The same 100 Chain 2 draws, so the parameters are those of the 1.5 c_min posterior. A c_min chain would shift them
    somewhat.
  - Summary: planck_runs/mcmc/isw_tg_cmin_summary.txt.
- **Reproducibility.** The part-0 file overwritten by a one-draw test was regenerated. The 1.5 c_min unWISE
  statistics came back identical to the earlier summary (0.800 / 0.578 / 0.446).
- **Results.** Bias-normalized braid / LCDM, mean (68 %):

  | window z | c = c_min | c = 1.5 c_min (Chain 2) |
  |---|---|---|
  | 0.1 | 1.028 (0.983-1.073) | 0.977 |
  | 0.3 | 1.029 (1.013-1.042) | 0.928 |
  | 0.5 | 1.021 (0.988-1.062) | 0.834 |
  | 0.6 (Blue) | 0.990 (0.977-1.004) | 0.800 |
  | 0.7 | 0.957 (0.925-0.999) | 0.708 |
  | 1.0 | 0.874 (0.843-0.908) | 0.603 |
  | 1.1 (Green) | 0.846 (0.805-0.887) | 0.578 |
  | 1.5 (Red) | 0.694 (0.608-0.777) | 0.446 |

  - Sign: positive in all 100 draws.
  - unWISE diagonal chi^2: c_min 1.48, vs LCDM 0.70, PPF 0.91, 1.5 c_min 2.99.
- **Reading.**
  - The ISW tension is set mostly by the braiding amplitude, which is a choice: 1.5 c_min was the pre-registered
    margin, not data-driven.
  - At the stability edge, the unWISE Delta chi^2 vs LCDM drops from +2.3 (~1.5 sigma) to +0.8 (~0.9 sigma).
  - The tomographic signature survives, weaker: 0.85 at z = 1.1 and 0.69 at z = 1.5, vs a flat 1.
  - The lensing gain (ratbraid vs ratppf: lensing -4.4 at 1.5 c_min) presumably shrinks with c too. Lensing and ISW
    pull c in opposite directions.
  - Caution: the z = 0.1 bin at c_min has an unusually wide spread (0.98-1.07). Near c_min the scalar sound speed
    approaches 0 at some epoch, so large-scale perturbations may be numerically delicate (earlier note: low-l TT worse
    at the stability edge). Taking c ~ c_min + margin is physically safer.
- **Proposed next chain (after Chain 3, needs the user's go-ahead):** braided with c free in [c_min, ~2 c_min] (one
  extra parameter), so the data choose between the lensing gain and the ISW cost. Then fold the unWISE A(z) in as a
  post-hoc importance weight, not inside the chain.

## beta scan: CMB lensing vs galaxy-ISW across the braiding margin (2026-12-07)

- **Setup.**
  - beta = c / c_min, scanned over {1.0, 1.05, 1.15, 1.25, 1.5}, plus PPF.
  - 25 thinned Chain 2 draws (rng 77, idx[0:100:4]), with all cosmological parameters held at the Chain 2 values.
  - All beta files are row-matched by draw id.
  - Code: vortex_beta_scan.py (lensing) and vortex_isw_tg_posterior.py (with BRAID_CFAC).
  - vortex_hiclass_cobaya.py now accepts braid_c = "dynamic:<beta>". Plain "dynamic" is unchanged (1.5); the
    Chain 2 version is backed up as planck_runs/mcmc/vortex_hiclass_cobaya.chain2.py.
  - Output: planck_runs/mcmc/beta_scan_lensing.txt and beta_scan_summary.txt.
- **Results (mean over the 25 draws).**

  | model | lensing chi^2 (sd) | Delta lens vs beta=1.5 | unWISE A_bn z=0.6 / 1.1 / 1.5 | unWISE chi^2 |
  |---|---|---|---|---|
  | LCDM | - | - | 1 / 1 / 1 | 0.70 |
  | PPF | 22.61 (2.59) | +2.72 | 1.029 / 1.000 / 0.960 | 0.89 |
  | beta = 1.0 | 20.75 (1.47) | +0.85 | 0.993 / 0.848 / 0.696 | 1.48 |
  | beta = 1.05 | 19.95 (0.80) | +0.06 | 0.972 / 0.800 / 0.629 | 1.74 |
  | beta = 1.15 | 19.88 (0.76) | -0.01 | 0.931 / 0.730 / 0.565 | 2.05 |
  | beta = 1.25 | 19.88 (0.77) | -0.02 | 0.893 / 0.680 / 0.526 | 2.30 |
  | beta = 1.5 | 19.89 (0.77) | 0 | 0.802 / 0.580 / 0.448 | 2.97 |

  - The T x g sign is positive in all bins for all 25 draws at every beta.
  - Braided - PPF differences include the hi_class - CLASS code offset (about -0.17 to -0.20).
- **Reading.**
  - **CMB lensing saturates.** The full lensing gain over PPF (about -2.7 on these draws) is already there at
    beta = 1.05. From 1.05 to 1.5 it is flat to 0.1. So the earlier note "lensing and ISW pull c in opposite
    directions" is WRONG above beta ~ 1.05. The lensing gain comes from the braided perturbation sector itself,
    not from the braiding amplitude.
  - **ISW is monotonic in beta.** The unWISE chi^2 rises smoothly: 1.74 at 1.05, 2.97 at 1.5. With lensing flat,
    there is no trade-off between 1.05 and 1.5. Lensing + unWISE together prefer the lowest stable margin by about
    Delta chi^2 ~ 1.2 (beta 1.05 vs 1.5). That is a weak preference: 3 unWISE points, diagonal errors.
  - **beta = 1.0 is anomalous.** Lensing is worse by +0.85 on average, with a sd of 1.47 vs 0.77 elsewhere. The
    per-draw scatter goes both ways (worst draw +3.6) and is uncorrelated with a*^2 (r = +0.10). This looks like
    numerical delicacy, not physics: at beta = 1, min c_s^2 is about 0.001 at z ~ 23. At beta = 1.05
    (min c_s^2 ~ 0.046) the scatter is gone.
  - **The low-z noise.** The earlier std-bin z = 0.1 spread at c_min was not re-tested here: the unWISE bins start
    at z = 0.6. The lensing-scatter test above is the evidence that beta >= 1.05 is numerically clean.
  - **Caveat.** The draws are Chain 2 (beta = 1.5) posterior points. Parameters were not re-optimized at each
    beta, and the PPF row uses Chain 2 parameters, not its own posterior. Re-optimizing could only lower the
    chi^2 at the other beta values.
- **Corrections to the pasted outside review (logged honestly).**
  - "c_s^2 grazes zero near the phantom crossing" is wrong. The c_s^2 minimum is in the matter era, z ~ 19-23.
    At z = 0.47 c_s^2 is about 0.45, even at beta = 1.
  - "Any stable G3 has an ISW floor" holds only within the alpha_B proportional to Omega_DE family scanned here,
    not for all G3 or Horndeski.
  - The unWISE chi^2 going from 2.97 to 1.48 is a modest shift on 3 points (about 1.5 sigma down to about
    0.9 sigma vs LCDM). It does not "prove" anything.
- **Implication for v3 framing.**
  - The covariant (braided) model can take beta ~ 1.05-1.15 with no loss of its lensing advantage.
  - The minimum falsifiable signature is A(z = 1.5) ~ 0.6-0.7 and A(z = 1.1) ~ 0.8 relative to LCDM.
  - A c-free chain is now less urgent, because lensing is flat in beta. A fixed beta = 1.1 chain (or c free in
    [1.03, 1.5] c_min) would be enough. Either needs the user's go-ahead after Chain 3.

## Chain 3 (LCDM) checkpoint, 8 Dec 2026 08:45 - basin check passed; first like-for-like LCDM comparison

- **Progress.** 1069-1122 accepted per chain (~3850 steps; chain 2 shows fewer steps because it restarted).
  - The watchdog relaunched chain 2 a second time at 01:55:34. There was no traceback in the log: the last sample was
    at 01:50 and the process vanished. It is probably the same silent death as on 7 Dec (memory pressure, 8 GB machine,
    ~70 MB free). The chain resumed from its own samples with no loss.
- **Cobaya's own R-1 is not the convergence measure here.** Its convergence-of-means numbers are 0.21 / 0.53 / 0.61 /
  0.47 at 768 accepted. Each chain is an independent run (no MPI), so Cobaya computes R-1 from chunks of a single
  chain, and burn-in is included (burn_in: 0; chain 1 started at tau = 0.024). It will stop at Rminus1_stop 0.02.
- **Cross-chain Gelman-Rubin** (weighted, last 70 % of each chain): R-1 of the means is 0.001 for H0 and omega_cdm,
  0.004 for tau, 0.008-0.009 for omega_b, n_s and logA, and 0.023 / 0.026 for CamSpec chi^2 / total chi^2. All four
  chains sit in one basin.
- **Basin check (Gemini's ~500-accepted test).**
  - Per-chain mean CamSpec chi^2: 10555.8 / 10557.7 / 10557.0 / 10556.4, a spread of 1.9. That is consistent with
    sampling; the Chain 1 spread was 0.9.
  - tau: 0.0598 / 0.0594 / 0.0595 / 0.0604. The tau = 0.024 start (chain 1) fully left the low-tau region, and its
    mean CamSpec is now the lowest of the four.
  - H0 = 68.08 for every chain.
- **First like-for-like chi^2 comparison** (same likelihoods, same sampler; Chain 3 is preliminary):

  | model | mean chi^2 | chain-min chi^2 | Delta mean vs LCDM | Delta min vs LCDM |
  |---|---|---|---|---|
  | LCDM (Chain 3, last 70 %) | 12647.34 | 12634.90 | 0 | 0 |
  | rational PPF (Chain 1) | 12636.21 | 12622.86 | -11.1 | -12.0 |
  | rational braided (Chain 2, beta = 1.5) | 12632.50 | 12618.98 | -14.8 | -15.9 |

  - Polished LCDM minimum (27 Nov) is chi^2 = 12632.95, 2.0 below the Chain 3 chain minimum. Against it the
    chain-min Deltas are -10.1 (PPF) and -14.0 (braided).
  - mean - min = 12.4 / 13.4 / 13.5: the extra vtx_s parameter adds about 1, as expected.
  - Braided numbers carry the hi_class - CLASS offset (about -0.2).
  - Per-likelihood means, LCDM -> PPF -> braided:
    - CamSpec 10556.7 -> 10555.0 -> 10554.1
    - lensing 21.11 -> 20.59 -> 19.97
    - DESI BAO 14.09 -> 9.46 -> 9.30
    - DES-Dovekie SN 1634.6 -> 1631.0 -> 1630.8
    - low-l TT 22.8 / 23.1 / 21.8; low-l EE 398.1 / 397.1 / 396.5
- **Reading.**
  - The rational law's preference is about 11-12 in chi^2 for one extra parameter, which would be about 3.3-3.5 sigma
    by Wilks.
  - This is much larger than the 27 Nov polished table (rational PPF -5.1, braided -10.3). Those polished entries were
    upper bounds from a stuck minimizer, as flagged at the time. The MCMC supersedes them.
  - The rational law is therefore not disfavoured against the tanh-cap law by about 8, as concluded on 27 Nov. That
    conclusion rested on the stuck rational polish. It needs revisiting with the MCMC numbers; the tanh-cap law has no
    chain yet.
  - The gain is spread across BAO (-4.6), SN (-3.6), CamSpec (-1.7) and lensing (-0.5). It is not a single-dataset
    effect.
- **Pending.**
  - Let Chain 3 reach Rminus1_stop, or stop it at a cross-chain R-1 < 0.01 with enough samples.
  - Then run MCEvidence for Chains 1, 2 and 3 (with the +0.20 +- 0.03 offset), plus a replay validation like Chain 1's.

### Corrections to the 8 Dec checkpoint (after Gemini's review) + stop plan for Chain 3

- **hi_class offset size (my error, Gemini right).**
  - The calibrated offset is Delta chi^2 (hi - CLASS) = -0.40 +- 0.07. That is Delta ln L = +0.20 +- 0.03. I wrote
    "about -0.2" in chi^2 in the beta-scan and checkpoint sections; that mixed up chi^2 and ln L.
  - Lensing alone is -0.10. The CamSpec part is -0.25.
  - Offset-corrected braided gaps vs LCDM: -14.4 (mean chi^2) and -15.5 (chain minimum).
  - For the evidence: subtract 0.20 from Chain 2's ln Z (equivalently from ln B vs LCDM).
- **Mean vs minimum.**
  - <chi^2> - chi^2_min = 12.4 / 13.4 / 13.5, so the extra parameter costs about +1 in the mean. Delta<chi^2> = -11.1
    is therefore consistent with Delta chi^2_min ~ -12, as the chain minima show directly (-12.0).
- **Drop the comparison against the polished LCDM point.**
  - The 27 Nov polished LCDM minimum (chi^2 12632.95) sits in the A_planck corner, with a Gaussian-prior penalty of
    5.29. Its low pure chi^2 was bought with prior penalty, so comparing chain chi^2 with it is biased toward LCDM.
  - Use chain-vs-chain numbers only: -12.0 (PPF) and -15.5 (braided, corrected).
- **The "27 Nov rational law -5.1" (my misreading this morning).**
  - -5.1 was the round-2 final table. The w0waCDM scorecard later the same day already re-polished the rational law
    to -12.2 (chi^2 + penalty), next to tanh cap 0.3 at -13.1 and v2 cap 3 at -11.9.
  - So the MCMC CONFIRMS the -12.2 rather than overturning a -5.1. The rational vs tanh-cap gap (0.9) is inside the
    minimizer precision (+-2). "Disfavoured by about 8" was stale already on 27 Nov.
  - For v3: report the MCMC numbers. At most say the tanh-cap law is "comparable at the best-fit level"; no ranking.
- **Low-l accounting.** LCDM -> PPF: low-l TT +0.3 (slightly worse), low-l EE -1.0. Together that is the remaining
  -0.7. Nuisance priors are not in chi^2.
- **w0waCDM context.**
  - Same-stack internal comparison (27 Nov polish, chi^2 + penalty): w0waCDM -14.0 with 2 parameters, rational -12.2
    with 1. BIC: rational -2.8, w0wa +4.8.
  - The outside numbers Gemini quoted (DES-Dovekie lowering DESI+CMB+SN from 4.2 to about 3.2 sigma; w0wa
    ln B = -0.01 +- 0.27) came from an IJERT citation. They are NOT verified here and must not be used without the
    primary paper.
- **Expected evidence (Laplace, before MCEvidence).**
  - sigma(a*^2) = 0.042 (Chain 1) and 0.039 (Chain 2), with a flat prior [0, 0.25]. The Occam term
    ln(sqrt(2 pi) sigma / 0.25) is -0.87 / -0.94.
  - ln B vs LCDM ~ 6.0 - 0.9 ~ +5.1 (PPF) and 7.75 - 0.9 ~ +6.8 (braided, offset-corrected).
  - Caveats:
    - The Occam term scales with the chosen prior width.
    - The posterior reaches toward the upper edge (99 % at 0.240 of 0.25), so the Gaussian approximation is rough.
    - MCEvidence k-NN estimates carry their own noise.
- **Chain 3 stop plan (vortex_mcmc_rfloor.py lcdm, 08:55).**
  - Steps per chain: about 2,520-2,730 after a 50 % burn-in.
  - IAT medians: 23-56. Worst-parameter n_eff: 30-60, all nuisance (A_planck, n_143, amp_217).
  - Perfect-mixing floor at n_eff 45: multivariate R-1 median 0.20 (d = 16). So the chains are still at the stage
    where finite samples dominate.
  - Chain 2 stopped at n_eff ~283, with floor 0.029. Use the same rule: stop when the observed multivariate R-1 sits
    inside the 68 % floor band, at n_eff ~250-300 per chain, and the means have settled.
  - At about 190 steps/h per chain, that is roughly 2 more days. That also gives MCEvidence a sample size comparable
    to Chains 1 and 2. Do NOT stop early on the per-parameter R-1 (0.001-0.009).

### Literature check, nuisance-prior accounting, evidence setup (8 Dec 2026, after Gemini's follow-up)

- **Verified literature** (arXiv abstract pages, read via the web-fetch agent):
  - arXiv:2511.07517 (Popovic et al., DES; v3 27 Mar 2026; MNRAS 2026). DES-Dovekie recalibration. The abstract
    states 3.2 sigma, reduced from 4.2 sigma with DES-SN5YR, for DES-Dovekie + Planck/ACT/SPT CMB + DESI DR2 in flat
    w0waCDM (w0 = -0.803 +- 0.054, wa = -0.72 +- 0.21). The abstract calls this "approximately 5:1" odds; no ln B is
    given.
  - arXiv:2511.10631 (Ong, Yallup & Handley; v3 12 May 2026). Three-probe ln B(w0waCDM vs LCDM) = -0.30 +- 0.19 with
    DES-Dovekie. The abstract says "Planck CMB", NOT CamSpec. DESI DR2 + Planck alone gives -0.57 +- 0.26.
  - arXiv:2603.05472 (Ong, Yallup & Handley, "unimpeded"; v2 15 May 2026). Same -0.30 +- 0.19 with Dovekie, and
    +3.32 +- 0.27 with DES-SN5YR.
  - So Gemini's corrected value (-0.30 +- 0.19) is right. The earlier -0.01 +- 0.27 was wrong.
  - Caveat: their CMB likelihood is not our CamSpec NPIPE + ACT DR6/PR4 lensing stack, so it is context only. Cite
    from the tables, not abstracts, after reading them.
- **Gaussian nuisance priors (A_planck, calTE, calEE).**
  - Check: Cobaya's 2*minuslogprior equals the Gaussian penalty plus the normalization constants to 1e-4. So
    minuslogpost carries properly normalized priors, including the 2 ln(0.25) = -2.77 flat a*^2 term for Chains 1
    and 2.
  - Mean Gaussian penalty: LCDM 2.34, PPF 1.64, braided 1.38. LCDM pays about 0.7-1.0 more.
  - The chain's min-chi^2 points are in high-penalty corners: penalty 5.63 for LCDM and 8.20 for PPF. So pure-chi^2
    chain minima are the wrong statistic.
  - Penalty-inclusive Delta (chi^2 + Gaussian prior) vs LCDM:

    | model | Delta mean | Delta min |
    |---|---|---|
    | PPF | -11.9 | -12.3 |
    | braided (+0.40 offset applied) | -15.4 | -17.9 |

    The braided minimum is a single low-noise point; use the mean-based value.
- **Updated Laplace estimates.**
  - Delta chi^2_min ~ Delta<chi^2+pen> - 1, which gives -12.9 (PPF) and -16.4 (braided).
  - With the Occam terms -0.87 / -0.94: ln B ~ +5.3 to +5.6 (PPF) and +7.3 to +8.0 (braided, offset-corrected).
  - These replace this morning's +5.1 / +6.8, which ignored the nuisance-prior difference. Gemini's prediction of the
    direction was right.
- **MCEvidence setup (to do at the Chain 3 stop).**
  - Feed minuslogpost, which has normalized flat and Gaussian priors. Do not feed the pure chi^2 / loglike. Do not
    subtract an Occam term by hand.
  - Subtract 0.20 from Chain 2's ln Z.
  - Report k = 1-4 and look for agreement. In d = 16, k-NN estimators can be biased, so also report the Laplace
    numbers above as a cross-check.
- **Prior range.**
  - a*^2 in [0, 0.25] is the horizon-existence limit (a* < 0.5), set before the chains ran (line ~1692). It is not
    an arbitrary box.
  - Cutting at the trapping bound (a*^2 <= 0.2134) changes ln B by ln(0.25/0.2134) + ln P(inside) =
    +0.16 + ln(0.92) = +0.08. Gemini's +0.16 ignored the posterior mass cut away.
  - Widening beyond 0.25 has no physical meaning (no horizon), so a "doubling" test (-0.69) is formal only.
  - The Gaussian tail beyond 0.25 holds about 0.9 % of the mass: ln B changes by about -0.01. Negligible.

### Preliminary evidence: Gaussian + own k-NN estimator, split-chain test (8 Dec 2026; Chain 3 not yet stopped)

- **Priors identical.** All three chains share the same 15 sampled parameters and priors (theta_s_100 sampled, H0
  derived, everywhere). Chains 1 and 2 add only vtx_s, flat in [0, 0.25]. So ln Z ratios are well-defined in a
  common parameterization.
- **Trapping-cut shift per chain.** P(a*^2 > 0.2134) = 0.080 (PPF) and 0.054 (braided). The cut changes ln B by
  +0.075 and +0.103, confirming Gemini's +0.10 for Chain 2.
- **Methods.**
  - (a) Multivariate Gaussian evidence from moments, as Gemini suggested:
    lnZ = -<minuslogpost> + (d/2)(1 + ln 2 pi) + (1/2) ln det C.
    Check: 2 Var(minuslogpost) = 15.7 (LCDM, d = 15), 15.5 (PPF, d = 16) and 15.8 (braided, d = 16). That is close to
    the Gaussian expectation d, so the approximation is sound.
  - (b) Own k-NN implementation of the MCEvidence (Heavens et al. 2017) algorithm: vortex_knn_evidence.py.
    - Rows are unique accepted points.
    - For point i, the k-NN radius is where the cumulative weight of OTHER points reaches k, so duplicate rows
      never act as zero-distance neighbours.
    - Distances are in whitened coordinates. The estimate is ln of the weighted mean of Z_i.
    - The official MCEvidence package is not installed (that download needs the user's OK).
- **Results** (50 % burn-in; ln Z values are -6359.x, -6354.x, -6351.x; braided includes the -0.20 offset):

  | ln B vs LCDM | Gaussian | k=1 | k=2 | k=3 | k=4 | split 1+2 / 3+4 (k=3) |
  |---|---|---|---|---|---|---|
  | PPF (Chain 1) | +5.54 | +5.34 | +5.38 | +5.45 | +5.41 | +5.50 / +5.51 |
  | braided, beta = 1.5 (Chain 2) | +7.34 | +7.37 | +7.36 | +7.39 | +7.35 | +7.35 / +7.45 |

  - Split halves of each model use the matching LCDM half.
  - The k-NN ln mean Z agrees with the Gaussian to within 0.3 for every k, and the split-chain scatter is about 0.1.
  - The weighted MEDIAN of ln Z_i is biased low by 2-7 in d = 16, worst at k = 1, as expected for k-NN in high
    dimension. Do not use it.
  - LCDM ln Z is stable across halves: Gaussian -6359.58 / -6359.59.
- **Reading.**
  - ln B ~ +5.4 +- 0.2 (PPF) and +7.4 +- 0.2 (braided, offset-corrected), including the Occam penalty for a*^2.
    Both are "strong" on the Jeffreys/Trotta scale (ln B > 5): odds of about 200:1 and 1600:1.
  - These match the Laplace expectation of +5.3 to 5.6 and +7.3 to 8.0.
  - By contrast, the published ln B for w0waCDM with Dovekie is -0.30 +- 0.19 (Ong, Yallup & Handley). That uses a
    different CMB likelihood, so it is context, not a like-for-like comparison.
- **Caveats.**
  - Chain 3 is preliminary (worst-parameter n_eff 30-60 per chain). Redo at the stop.
  - Braided is at fixed beta = 1.5, pre-registered, not fitted. The beta scan showed lensing flat in beta.
  - The galaxy-ISW (unWISE) data are not in the evidence. On the diagonal chi^2 they would cost about
    (2.97 - 0.70)/2 ~ 1.1 in ln B for braided at beta = 1.5 (about 0.5 at beta = 1.05) and about 0.1 for PPF.
  - If the paper names "MCEvidence", either install the official package (needs approval) or describe this
    re-implementation.
- **At the Chain 3 stop:**
  - Rerun `vortex_knn_evidence.py lcdm` with the full and split chains, and the Gaussian estimate.
  - Run the Chain 3 replay validation.
  - Then the MCMC campaign is complete.

### Evidence method decision + cross-chain k-NN check (8 Dec 2026)

- **Decision (user, via pasted reply).** Keep vortex_knn_evidence.py and do NOT install the official MCEvidence
  package.
  - Wording for v3: "k-nearest-neighbour estimator of Heavens et al. (2017), implemented directly on Cobaya's
    normalized posterior samples, cross-checked against the multivariate Gaussian approximation". Do not say
    "MCEvidence".
  - Citation checked on arXiv: 1704.03472 = Heavens, Fantaye, Mootoovaloo, Eggers, Hosenie, Kroon, Sellentin,
    "Marginal Likelihoods from Monte Carlo Markov Chains". It uses the Mahalanobis metric and argues k = 1 is optimal.
    The Planck application is the companion PRL 119, 101301, arXiv:1704.03467.
  - Whitening: yes, by Cholesky of the weighted sample covariance.
  - Scale wording: ln B > 5 is "strong" (Trotta 2008). Original Jeffreys calls ln B > 4.6 "decisive". Use Trotta.
- **Cross-chain mode added.** Points in chains 1+2 find their k-NN only among chains 3+4, and vice versa, so
  within-chain autocorrelation cannot shrink distances. Output: planck_runs/mcmc/knn_evidence_cross.txt.

  | ln B vs LCDM | k=1 | k=2 | k=3 | k=4 | within-chain range | Gaussian |
  |---|---|---|---|---|---|---|
  | PPF, cross | +5.42 | +5.47 | +5.47 | +5.44 | +5.34 to +5.45 | +5.54 |
  | braided, cross (-0.20 offset) | +7.07 | +7.09 | +7.13 | +7.13 | +7.35 to +7.39 | +7.34 |

  - ln B is robust: PPF agrees to 0.1. Braided cross is about 0.25 lower.
  - The ABSOLUTE cross-mode ln Z is shifted up by about 2: -6357.1 vs -6359.2 for LCDM at k = 1, and similarly for
    the other models. The shift is larger at k = 1, with a mild model dependence: LCDM +2.1, PPF +2.2, braided
    +1.8. So the cross-mode distances are LONGER than within-chain ones, not shorter.
  - The independent Gaussian estimate agrees with the within-chain k-NN to 0.3, and 2 Var(minuslogpost) ~ d, so the
    within-chain mode is the accurate one for absolute ln Z.
  - The upward cross shift is most likely finite overlap between 2-chain halves in 16 dimensions (Chain 3 n_eff is
    still only 30-60 per chain). Re-check at the Chain 3 stop: the shift should shrink as n_eff grows.
- **Working numbers (preliminary).** ln B = +5.4 +- 0.15 (PPF) and +7.25 +- 0.2 (braided, beta = 1.5,
  offset-corrected). These span the Gaussian, within-chain and cross-chain values.
  - Minus the approximate unWISE ISW cost: about +5.3 (PPF) and +6.2 (braided at 1.5; about +6.8 at beta = 1.05).

### Synthetic ground-truth test of the evidence estimators (vortex_knn_synthetic.py, 8 Dec 2026)

- **Setup.**
  - Target: N(0, I_d), exact ln Z = 0. Gemini proposed the test.
  - Cases: d = 15 with 730 unique points per chain (preliminary LCDM-like), and d = 16 with 2690 per chain (Chain
    1/2-like). Control: d = 15 with 2690.
  - Samples: either i.i.d. draws, or 4 Metropolis chains (proposal 2.38/sqrt(d), acceptance 0.25, integer repeat
    weights, 50 % burn) like the real runs.
  - 4 seeds per case. vortex_knn_evidence.py was refactored into evidence(X, w, mlp, lab, chains) for this.
  - Output: planck_runs/mcmc/knn_synthetic_test.txt.

  | case | Gaussian | within k=1..4 | cross k=1..4 |
  |---|---|---|---|
  | d15, 730, iid | -0.02 | +0.58 +0.64 +0.70 +0.75 | +0.69 +0.79 +0.85 +0.90 |
  | d15, 730, MH | -0.14 | +0.13 -0.09 -0.10 -0.07 | +2.66 +2.16 +1.91 +1.78 |
  | d16, 2690, iid | -0.01 | +0.51 +0.57 +0.62 +0.65 | +0.60 +0.67 +0.72 +0.77 |
  | d16, 2690, MH | -0.05 | +0.31 +0.05 -0.01 -0.02 | +2.41 +1.92 +1.68 +1.54 |
  | d15, 2690, MH (control) | -0.04 | +0.67 +0.36 +0.25 +0.19 | +2.23 +1.74 +1.50 +1.36 |

- **What it settles.**
  1. **No N_ref bug.** On i.i.d. draws, cross sits only +0.1 above within; a factor-2 slip would give +0.69. The
     cross mode normalizes by the reference half's weight, as intended.
  2. **High-dimensional k-NN bias.** Even i.i.d. samples overestimate ln Z by +0.5 to +0.9 in 15-16 D.
  3. **The +2 cross shift is reproduced** by MH chains (+1.5 to +2.7), exactly as seen on the real chains. It is
     LARGER than the i.i.d. bias. So it is not just "exposing the finite-sample shift" (Gemini's mechanism 1, only
     partly right).
     - An autocorrelated chain is a clumpy point set. Distances from an outside query point to a clumpy reference
       set are longer than to a uniform one, so cross mode is biased high.
     - Within mode is pulled low by neighbours in the same clump. That pull happens to cancel the i.i.d. bias,
       which is why within mode came out close to the Gaussian.
  4. **The Gaussian estimator is unbiased** on these targets (-0.14 to -0.01). The real posteriors pass the
     Gaussianity check (2 Var(minuslogpost) ~ d), so it is the most trustworthy estimator here.
  5. **Implied ln B bias** (16D Chain 1/2-like minus 15D LCDM-like, MH): within +0.05 to +0.18, cross -0.24,
     Gaussian +0.10.
     - The real braided cross-vs-within gap (-0.25 to -0.30) matches this.
     - Within-mode bias depends on sample size (control: +0.19 to +0.67 at d15, 2690). So matched sizes at the
       Chain 3 stop will not cancel it automatically.
- **Updated working numbers.**
  - The Gaussian ln B is the central value. The k-NN methods set a systematic of about +-0.3.
  - PPF: ln B = +5.5 +- 0.3. Braided (beta = 1.5, offset-corrected): +7.3 +- 0.3. Both preliminary until Chain 3
    stops.
- **For v3 methods text.**
  - Report the Gaussian evidence as primary and the Heavens et al. k-NN (within and cross) as checks.
  - Quote the synthetic-test systematic (+-0.3). Do not lead with k-NN absolute ln Z.

### Gaussian-evidence bias, wall truncation, Savage-Dickey (8 Dec 2026; output planck_runs/mcmc/evidence_bias_checks.txt)

- **Finite-sample (Wishart) bias.**
  - Gemini's formula, bias(ln Z_Gauss) ~ -d(d+1)/(4 N_eff), reproduces the synthetic i.i.d. residuals: -0.021 and
    -0.006 predicted vs -0.02 and -0.01 measured. Confirmed.
  - Its prediction for the real Chain 3 (bias -0.2 to -0.3, so preliminary ln B too high by about 0.2) is checked
    here DIRECTLY instead of through an N_eff guess. Method: half-split extrapolation. A 1/N bias doubles when the
    sample is halved, so bias_full = lnZ(halves) - lnZ(full).
    - LCDM: -0.113. PPF: -0.049. Braided: -0.046.
    - Bias-corrected ln B: PPF +5.48 (raw +5.54); braided +7.27 (raw +7.34, offset applied).
  - So the preliminary ln B is high by about 0.06-0.07, not 0.2. The expected drop when Chain 3 converges is about
    0.06. Correct it now with this extrapolation and recheck at the stop.
- **Wall truncation.**
  - Synthetic N(0, I_16) truncated at x0 < +2.3 sigma (the PPF a*^2 wall sits at +2.30 sd; braided at +2.59).
    Exact ln Z = ln Phi(2.3) = -0.0108.
  - The Gaussian estimator is off by +0.007 to +0.008 (4 seeds, N = 40000). That is well under Gemini's 0.03
    threshold.
- **Savage-Dickey (LCDM is nested at a*^2 = 0).**
  - Small correction to Gemini: there ARE samples near 0. The minimum sampled a*^2 is 0.0008 (PPF) and 0.0024
    (braided). P(a*^2 < 0.02) = 0.12 % (PPF) and 0.014 % (braided), and P(a*^2 < 0.04) = 0.6 % / 0.15 % (including
    burn-in).
  - The point stands: the marginal density at 0 cannot be measured. It lies 3.5 sd (PPF) or 3.8 sd (braided) below
    the mean, in a handful of samples.
  - Gaussian extrapolation of the marginal gives ln B_SD = +5.29 (PPF) and +6.26 (braided).
    - PPF agrees with the full Gaussian evidence (+5.48) to 0.2.
    - Braided is about 1 lower. A 3.8 sd extrapolation is very sensitive to the marginal's tail shape.
    - The code offset does not enter SD: both hypotheses are evaluated inside hi_class.
  - v3 text: "the Savage-Dickey ratio would require the marginal density 3.5-3.8 sigma from the posterior mean, where
    the chains hold ~0.1 % of their weight; we therefore compute marginal likelihoods directly". Quote the
    extrapolated SD only as a consistency check, if at all.
- **Updated working numbers** (Gaussian, half-split bias-corrected; preliminary): ln B = +5.5 +- 0.3 (PPF) and
  +7.3 +- 0.3 (braided, beta = 1.5, offset-corrected). These are unchanged at the quoted precision.
- **Follow-up checks (8 Dec 2026).**
  - Gemini's back-conversion: the determinant-equivalent sample size implied by the measured biases is 531 (LCDM),
    1388 (PPF) and 1478 (braided). Checked.
  - Braided SD gap: the left tail of a*^2 is lighter than Gaussian in braided only. P(a*^2 < 0.02) observed /
    Gaussian-predicted = 1.0 for PPF and about 0.3 for braided.
    - A lighter tail means a lower true density at 0. So the true SD ln B for braided lies ABOVE the extrapolated
      +6.3, toward the full-evidence +7.3. That explains the gap, at least in direction.
    - The physical reason Gemini gave (the braided lensing gain switches on quickly away from a*^2 = 0) is a
      plausible hypothesis, not tested.

## Chain 3 (LCDM) check, 9 Dec 2026 08:55 (~44 h in)

- **Progress.**
  - 2510-2612 accepted per chain (6700-9100 steps).
  - No new deaths since the 8 Dec 01:55 relaunch; 0 errors in the logs. 8 processes plus the watchdog.
  - Load average 17-19, from macOS daemons (mediaanalysisd, siriactionsd); the chains are unaffected.
- **Convergence** (50 % burn; 1255-1307 rows and about 4450-4680 weight per chain).
  - Multivariate inter-chain R-1: 0.066 for all 15 parameters, 0.027 for the 6 cosmological ones.
  - Perfect-mixing floor (vortex_mcmc_rfloor.py): IAT median 28-47 (max 157, amp_143 in chain 2). n_eff median
    100-161 per chain, minimum 30-103.
    - Median n_eff 132: floor 0.063 (68 % 0.049-0.081).
    - Worst-parameter n_eff 72: floor 0.119.
    - d = 7, n_eff 132: floor 0.031.
  - So the observed R-1 already sits ON the perfect-mixing floor. The chains are as mixed as the sample size allows.
  - Cobaya's own single-chain R-1 at 1920 accepted: 0.12 / 0.24 / 0.13 / 0.20 (includes burn-in; not the criterion).
- **Per-chain means.**
  - CamSpec: 10556.9 / 10556.2 / 10556.8 / 10557.2 (spread 1.0).
  - tau: 0.0595-0.0609. H0: 68.02-68.08. omega_cdm: 0.11791-0.11802.
- **Evidence drift.**
  - LCDM Gaussian ln Z (half-split bias-corrected): -6359.378, vs -6359.361 yesterday. Bias now -0.088.
  - ln B: PPF +5.50, braided +7.29 (offset-corrected). Stable to 0.02.
  - The k-NN within-chain LCDM ln Z moved up by 0.25-0.5 as the chain grew, as the synthetic test predicted.
    k-NN ln B is now PPF +4.8 to +5.2 (within) and +5.0 to +5.1 (cross); braided +6.9 to +7.1 (within) and +6.6 to
    +6.8 (cross).
  - So the k-NN spread is 0.3-0.6 below the Gaussian. The k-NN systematic should be quoted as about -0.6/+0.1, not
    +-0.3. The Gaussian stays primary (unbiased in the synthetic test, posteriors near-Gaussian).
- **Stop decision.**
  - R-1 is at its floor, but median n_eff is about 130 per chain vs the target 250-300 (the Chain 2 standard).
  - n_eff grows about 55/day per chain, so the target needs about 2 more days. Keep running.
  - Stopping now would also be defensible on R-1, and the evidence bias is already small (0.09). The extra time
    buys matched sample size and a cleaner k-NN comparison.

## Chain 3 (LCDM) check, 9 Dec 2026 19:35

- Progress: 3105-3238 accepted per chain. Chain 2 died silently a third time (log stops at 10:12, no traceback; memory pressure as before, free pages ~60 MB). Watchdog relaunched it at 10:17:49 and it resumed from its file; cost ~5 min.
- Multivariate inter-chain R-1 (50 % burn, weighted): 0.034 (15 sampled params), 0.019 (6 cosmological). Perfect-mixing floor (vortex_mcmc_rfloor.py, median n_eff 169): 0.049 median, 68 % 0.038-0.062 (d=16); 0.024 (d=7). Both observed values sit at or below the floor: no detectable inter-chain disagreement.
- n_eff per chain (median over params / worst param): chain 1 216/151, chain 2 126/45 (amp_143, IAT 128), chain 3 150/106, chain 4 184/127. Mean median 169, up from ~130 at 08:55 (~+90/day, faster than the 55/day estimated this morning). Chain 2's amp_143 is the slowest direction.
- Per-chain means agree: tau 0.0597-0.0605, H0 68.03-68.09, omega_cdm 0.1179-0.1180, logA 3.052-3.054, <minuslogpost> 6313.57-6313.98.
- Evidence (scratchpad evcheck.py, same estimators as before):
  - LCDM Gaussian ln Z full -6359.463; halves (1+2, 3+4) -6359.488, -6359.544; bias +0.053; corrected -6359.409 (08:55: -6359.378).
  - ln B: PPF +5.53, braided beta=1.5 (offset-corrected) +7.32. Stable to 0.03 over the day.
  - LCDM k-NN within (k=2-4) -6359.10 to -6359.26; cross [1,2]<->[3,4] -6357.76 to -6358.10.
  - k-NN ln B: within PPF +5.06 to +5.18, braided +7.05 to +7.12; cross PPF +5.60 to +5.62, braided +7.24 to +7.30.
  - The cross-chain k-NN has moved up to within 0.1 of the Gaussian as Chain 3 grew (was 0.3-0.6 low), as the synthetic test predicts for a less clumpy reference set. Within-chain k-NN still 0.2-0.5 low. Systematic band now about -0.5/+0.1 around the Gaussian.
- Stop plan unchanged: stop when median n_eff is ~250 per chain. At the current rate that is ~1 day for chains 1/4 and ~1.5 days for chain 2 (around 11 Dec morning).

## Chain 3 (LCDM) check, 10 Dec 2026 10:38

- Progress: 3888-3970 accepted per chain. No deaths since chain 2's relaunch at 10:17 on 9 Dec (watchdog log unchanged). System memory free 31 %.
- Multivariate R-1: 0.031 (15 params), 0.015 (6 cosmological). Perfect-mixing floor at median n_eff 202: 0.041 (d=16, 68 % 0.032-0.051), 0.020 (d=7). Still at/below the floor.
- n_eff per chain (median / worst): 192/147, 195/60 (amp_143, IAT 119), 203/151, 220/95 (omega_cdm). Mean median 202, up from 169 (~+53/day over the last 15 h; the overnight rate was slower than the +90/day of 9 Dec).
- Per-chain means: tau 0.0594-0.0611, H0 68.06-68.08, omega_cdm 0.1179-0.1180, logA 3.052-3.055, <minuslogpost> 6313.60-6313.82.
- Evidence:
  - LCDM Gaussian ln Z full -6359.459; halves -6359.439, -6359.552; bias +0.036; corrected -6359.423.
  - ln B: PPF +5.54, braided (offset-corrected) +7.34. Changes since 9 Dec morning: +0.04.
  - LCDM k-NN within (k=2-4) -6359.37 to -6359.45; cross -6357.79 to -6358.15.
  - k-NN ln B: within PPF +5.33 to +5.36, braided +7.29 to +7.31; cross PPF +5.64 to +5.66, braided +7.28 to +7.35.
  - The within-chain k-NN has now also closed in: it was 0.2-0.5 low, and is now 0.2 low for PPF and 0.05 low for braided. All estimators agree to -0.2/+0.1.
- Stop plan: median n_eff ~250 is about 1 more day away (~11 Dec morning) at the current rate. Chain 2's amp_143 (worst n_eff 60) is a Planck foreground nuisance, not a cosmological parameter. The cosmological R-1 is already 0.015.

## Chain 3 (LCDM) check, 10 Dec 2026 15:02

- Progress: 4143-4230 accepted per chain. No deaths since 9 Dec 10:17. Memory free 31 %.
- Multivariate R-1: 0.039 (15 params), 0.020 (6 cosmological). Floor at median n_eff 215: 0.038 (d=16, 68 % 0.030-0.049), 0.019 (d=7). Exactly on the floor. R-1 fluctuates within the band as the chains grow (0.031 this morning): noise, not drift.
- n_eff per chain (median / worst): 208/157, 198/101, 245/156, 210/106. Mean median 215 (+13 in 4.4 h, ~70/day). Chain 2's amp_143 direction has mixed: its worst is now n_143x217 at 101, up from 60.
- Per-chain means: tau 0.0595-0.0612, H0 68.06-68.08, omega_cdm 0.1179, logA 3.052-3.055, <minuslogpost> 6313.56-6313.81.
- Evidence:
  - LCDM Gaussian ln Z full -6359.469; halves -6359.452, -6359.549; bias +0.031; corrected -6359.439.
  - ln B: PPF +5.56, braided (offset-corrected) +7.35.
  - k-NN ln B: within PPF +5.31 to +5.37, braided +7.29 to +7.31; cross PPF +5.67 to +5.68, braided +7.30 to +7.37. Spread around the Gaussian is -0.25/+0.12 for PPF and -0.06/+0.02 for braided.
- Stop plan: median n_eff 250 is expected around the early hours of 11 Dec. Stop and run the final analysis at the next check after that.

## Chain 3 (LCDM) STOPPED and final analysis, 11 Dec 2026 ~06:00

### Stop
- Stop criteria met at 05:58. Median n_eff per chain is 239 / 268 / 325 / 254 (mean 271, target 250-300). Worst-parameter n_eff is 174-228, up from 45-60 on 9 Dec.
- Multivariate R-1 is 0.029 (15 params) and 0.014 (6 cosmo), against a floor of 0.030 / 0.015 at n_eff 271.
- Watchdog (pid 74742) killed first, then chains 1-4 (SIGTERM). Last rows are intact (33 fields). Stop recorded in watchdog_lcdm.txt.
- Final size: 5047-5198 accepted per chain; 10245 unique / 36900 weighted post-burn samples. This is now comparable to Chains 1/2 (10752 / 11054 unique), so the cross-chain k-NN comparison is close to like-for-like for the first time.
- Chain 2 had 3 silent deaths (7, 8, 9 Dec) under memory pressure; each was resumed by the watchdog with no data loss.

### vortex_mcmc_final.py lcdm (planck_runs/mcmc/lcdm_final_report.txt)
- Per-parameter R-1 is at most 0.008 (amp_217). Block R-1: foregrounds 0.020, calibrations 0.007.
- Per-chain chi2 spreads (max-min): CamSpec 0.59, lensing 0.26, BAO 0.21, SN 0.03. No chain sits in a different valley.
- Posteriors (mean, 68 %):
  - H0 68.07 (67.79-68.34)
  - Omega_m 0.3042 (0.3007-0.3077)
  - omega_cdm 0.11794 +- 0.0006
  - n_s 0.9683 +- 0.0033
  - tau 0.0602 +- 0.007
  - sigma8 0.8088 +- 0.005
  - S8 0.814 +- 0.007
- For comparison: PPF H0 67.05 +- 0.38, sigma8 0.805; braided H0 67.16 +- 0.34, sigma8 0.807. The vortex models lower H0 by ~1 km/s/Mpc relative to LCDM on this data (it does not help the H0 tension; it is the price of w crossing -1 at z ~ 0.5 with DESI BAO + Dovekie SN).
- Wrote lcdm_final.covmat and lcdm_final_samples.txt.

### Final evidence (planck_runs/mcmc/evidence_final.txt)
- LCDM Gaussian ln Z: full -6359.456; halves -6359.443 and -6359.537; bias +0.034; corrected -6359.423.
- LCDM k-NN (k=2-4): within -6359.35 to -6359.42; cross [1,2]<->[3,4] -6357.95 to -6358.30.

| model | ln B Gaussian (main) | k-NN within | k-NN cross | trapping cut a* <= 0.462 | approx. unWISE ISW cost |
|---|---|---|---|---|---|
| PPF rational law | +5.54 | +5.31 to +5.34 | +5.80 to +5.81 | +0.075 | ~-0.1 |
| braided beta=1.5 (offset -0.20 applied) | +7.34 | +7.26 to +7.29 | +7.44 to +7.49 | +0.103 | ~-1.1 (~-0.5 at beta=1.05) |

- Method systematic: PPF -0.23/+0.27, braided -0.08/+0.15. Statistical (half-split difference / 2): ~0.05.
- Summary: ln B(PPF) = 5.5 +- 0.3, and ln B(braided beta=1.5) = 7.3 (+0.15/-0.1) before the ISW penalty. Both exceed 5 ("strong" on the Trotta 2008 scale).
  - With the trapping cut and the approximate unWISE ISW cost: PPF ~5.5; braided ~6.3 at beta=1.5. A beta ~ 1.05-1.1 braided chain should do better on ISW (about -0.5) with almost the same lensing gain. That is still the open test.
- Context: Ong, Yallup & Handley (arXiv:2511.10631 / 2603.05472) find ln B(w0wa vs LCDM) = -0.30 +- 0.19 for Planck CMB + DESI + Dovekie. Our data set differs: CamSpec NPIPE + ACT DR6 lensing + DESI DR2 + Dovekie, and our model has 1 parameter (a*^2) vs 2. The comparison is suggestive, not like-for-like. A w0wa chain on our exact data set would make it direct.
- Caveats:
  - The braided evidence uses hi_class with the CLASS-to-hi_class offset (+0.20 +- 0.03 in ln L) measured at LCDM points.
  - The prior a*^2 ~ U[0, 0.25] is the physical horizon-existence range, but ln B scales with -ln(prior width). A prior twice as wide would cost ln 2 = 0.69.

### Replay validation
- Started 200 thinned samples in 4 parallel parts (vortex_mcmc_replay.py lcdm 200 p 4). Results are appended below when done.
- Replay result (replay_lcdm_{0..3}.txt): 200 / 200 recomputed with no errors.
  - d(-lnpost): mean -0.0007, sd 0.161, max |0.40|.
  - All of the scatter is in CamSpec (d chi2 sd 0.32, max 0.81). Every other likelihood is <= 0.012.
  - This is the same CamSpec numerical-noise envelope as Chain 1 (sd 0.147 / 0.29). There is no systematic offset, and the largest |z| is 2.5 out of 200 (expected for Gaussian noise).
  - Chain 3 is validated as-is. Unlike Chain 1, there was no root-finder failure.
- Chain 3 work is complete. Open items, each needing the user's go-ahead:
  - a braided chain at beta ~1.05-1.1 (or c free);
  - a w0wa chain on the same data set for a like-for-like comparison with Ong et al.;
  - the unWISE dN/dz download for a proper ISW likelihood.

## Chain 4 (w0waCDM) launched, 11 Dec 2026 06:41 (user go-ahead, via pasted Gemini recommendation)

### Why w0wa rather than braided beta ~1.1
- It gives a like-for-like ln B against the field's benchmark on the identical likelihood stack and evidence pipeline. It also gives a w(z) band to overlay on the depth-law band.
- It runs in CLASS (CLP + PPF), the same code path as Chains 1 and 3, so there is no hi_class offset.
- The beta ~1.1 braided chain stays open.

### Checks of Gemini's set-up notes
- **Prior box.** Ong, Yallup & Handley (arXiv:2511.10631 v3, Sec. II) "adopt DESI's priors": w0 in [-3, 1], wa in [-3, 2]. arXiv:2603.05472 v2 Table 2 gives the same values, and neither paper mentions a w0 + wa < 0 cut. The box area is therefore 4 x 5 = 20.
  - Gemini's "A = 19.5 with the w0+wa<0 cut" is wrong. The cut removes the triangle w0 + wa >= 0 inside the box, of area 4.5, so the area with the cut would be 15.5.
  - I use the box without the cut, so Cobaya's normalised prior (-ln 20, verified) is exactly Ong et al.'s. The posterior is far from w0 + wa = 0 (best fit -1.48), so the cut would change nothing but the normalisation (ln(20/15.5) = 0.25).
- **Analytic prior-box rescaling.** This is valid only while the posterior is far from all walls, which it is for any box containing roughly w0 in [-1.2, -0.4] and wa in [-2, 0.5]. Then ln B(alt box) = ln B(DESI box) + ln(20 / A_alt).
  - Planck-style box w0 in [-2, 0], wa in [-3, 1]: A = 8, giving +0.92 for w0wa (a smaller penalty).
  - DESI box with the w0+wa<0 cut: A = 15.5, giving +0.25.
- **"4 chains without an adaptive covmat update"** is wrong for our setup. Cobaya's learn_proposal is on (Chain 3 logs: "Updated covariance matrix of proposal pdf" every 240 accepted). The seeded (w0, wa) block matters only for the first few hundred steps.
- **Ong et al.'s CMB likelihood.** My earlier note ("Planck CMB, not CamSpec") was imprecise.
  - 2603.05472 Table 3 labels the -0.30 +- 0.19 row "DESI DR2 + CamSpec (lensing) + DES-Dovekie". Their CamSpec is planck_2018_highl_CamSpec2021 (PR3-based) + Planck 2018 lensing.
  - Our stack is NPIPE (PR4) CamSpec + ACT DR6 lensing + DESI DR2 + Dovekie. That is closer than I said, but still not identical: PR4 vs PR3 maps, and ACT vs Planck lensing.
  - The subagent flagged that the 2603 text and table disagree on which row is -0.57. The -0.30 Dovekie value is consistent across both papers.
  - Their other values: CamSpec without lensing + DESI -0.38 +- 0.25; Plik (lensing) + DESI +0.48 +- 0.27; DES-SN5YR triplet +3.32 +- 0.27.

### Setup (vortex_pr4act_mcmc.py, backup of the Chain 3 version at planck_runs/mcmc/vortex_pr4act_mcmc.chain3.py)
- Model "w0wa" from vortex_pr4act.build: CLASS fluid (CLP) + use_ppf, cs2_fld = 1. The w0 prior is widened from [-3, 0] to [-3, 1] in the driver.
- 17 sampled parameters: the 15 of Chain 3 + w0_fld + wa_fld. The theta_s sampling, nuisance priors, speeds and stop settings are identical.
- covmat: planck_runs/mcmc/w0wa_start.covmat (vortex_w0wa_covmat.py). It is Chain 3's posterior covariance plus a (w0, wa) block with sigma 0.055 / 0.21 and rho = -0.88, the published DESI+CMB+Dovekie widths w0 = -0.803 +- 0.054, wa = -0.72 +- 0.21.
- Dispersed starts: 2-sigma draws around the 27 Nov polish best fit (w0 -0.828, wa -0.653, chi2 12623.90), seed 4000 + k. The (w0, wa) starts are (-0.77, -0.62), (-0.95, -0.39), (-0.72, -0.83), (-0.72, -1.21).
- Test evaluation at the best fit: chi2 12624.13 (polish 12623.90; the 0.23 difference is CamSpec noise); H0 67.452 (identical); 6.3 s per point.
- Running: chains 1-4 (pids 80341, 80345, 80350, 80354), logs planck_runs/mcmc/log_w0wa_k.txt; watchdog pid 80378.
- Stop rule as for Chain 3: median n_eff ~250-300 per chain and multivariate R-1 within the vortex_mcmc_rfloor.py floor. Then run vortex_mcmc_final.py w0wa, the evidence (Gaussian half-split + k-NN), and the replay.
  - Expect about 4-5 days: Chain 3 took 3.7 days with 15 parameters, and the w0-wa banana slows mixing.
- Evidence expectations, to compare after the run, not tune to:
  - The 27 Nov polish gives w0wa a chi2 gain of 14.0 over LCDM, vs 12.2 for the rational law (half of that: +7.0 vs +6.1 in ln L).
  - Laplace estimate of the Occam penalty, ln(prior volume / (2 pi)^(d/2) sqrt(det C)):
    - w0wa: ln(20 / (2 pi * 0.055 * 0.21 * sqrt(1 - 0.88^2))) = ln(20 / 0.0345) = 6.4.
    - rational PPF: ln(0.25 / (sqrt(2 pi) * 0.043)) = 0.84.
  - Predicted ln B(w0wa vs LCDM) ~ 7.0 - 6.4 ~ +0.5 +- 1. Compare -0.30 +- 0.19 (Ong et al., CamSpec PR3 + Planck lensing).
  - Predicted ln B(rational PPF vs w0wa) ~ +5. On 11 Dec I first wrote "w0wa 1-2 below PPF"; that ignored the 2D prior area and was wrong. Corrected before any w0wa samples existed.
  - These predictions are recorded before the result.

## Chain 4 (w0waCDM) STOPPED and final analysis, 18 Dec 2026 ~14:30

### Stop
- First check since launch (7 days). The stop criteria had been well passed:
  - median n_eff per chain 338 / 356 / 414 / 569 (mean 419; target 250-300); worst-parameter n_eff 153-419;
  - multivariate R-1 0.018 (17 params), 0.011 (8 cosmo incl. w0, wa), vs floor 0.019 (d=16, n_eff 419).
- 10392-10642 accepted per chain; 20919 unique / 74847 weighted post-burn samples. That is 2x Chain 3 because of 2x the wall time (7.3 vs 3.7 days). Acceptance is the same: weight per unique sample 3.58 (w0wa) vs 3.60 (LCDM), i.e. ~28 %.
- 5 silent deaths, one chain at a time (11, 12, 13, 15, 17 Dec), as in Chain 3. All were resumed by the watchdog; no tracebacks in any log.
- Watchdog 80378 and chains killed; last rows intact (35 fields). Stop recorded in watchdog_w0wa.txt.

### vortex_mcmc_final.py w0wa (planck_runs/mcmc/w0wa_final_report.txt)
- Per-parameter R-1 <= 0.0042. Block R-1: cosmo 0.009, foregrounds 0.010, calibrations 0.005.
- Per-chain chi2:
  - Chain 1's mean CamSpec chi2 is ~1.0 above chains 2-4 (10555.45 vs 10554.27-10554.37), persistent across all 4 quarters of its post-burn half.
  - It is not a different region: its parameter means agree with the other chains to <= 0.15 sd (w0, wa 0.09 sd), and its best CamSpec point is normal (10543.4 vs 10542.8-10543.7).
  - Its CamSpec chi2 scatter is a bit wider (sd 5.36 vs 5.02-5.07): more tail time. With its slowest foreground direction (amp_217, n_eff 153), the error on a chain-mean chi2 is ~0.4, so the offset is ~2.4 sigma, mildly high for the max of 4 chains.
  - Effect on the evidence: the half-split (1+2 vs 3+4) lnZ halves differ by 0.19 (-6359.048 vs -6359.237), and the bias-corrected value absorbs this.
- Posteriors (mean, 68 %):
  - w0 = -0.807 +- 0.057 (68 %: -0.864 to -0.750); wa = -0.725 +- 0.226 (68 %: -0.951 to -0.499); rho(w0, wa) = -0.909.
    - These match the published DESI DR2 + CMB + DES-Dovekie values (w0 = -0.803 +- 0.054, wa = -0.72 +- 0.21) to 0.1 sigma: the pipeline reproduces the field.
  - Pivot: a_p = 0.772 (z_p = 0.30), w_p = -0.972 +- 0.024.
  - LCDM (w0, wa) = (-1, 0) sits at Delta chi2 = 11.6 in the Gaussian approximation (2 dof): p = 3.0e-3, i.e. 2.97 sigma. Published: ~3.2 sigma.
  - H0 67.33 +- 0.54; Omega_m 0.3135 +- 0.0053; sigma8 0.810 +- 0.008; S8 0.828 +- 0.008.
    - Compare LCDM H0 68.07 +- 0.27, S8 0.814; PPF H0 67.05; braided 67.16.
    - Like the depth law, w0wa lowers H0 by ~0.7 and raises S8 by ~0.014 relative to LCDM.
- Prior walls: the samples span w0 in [-1.03, -0.59] and wa in [-1.61, 0.01]; w0 + wa <= -0.965 everywhere. The posterior is far from all walls of the DESI box, so analytic box rescaling is valid.
- Occam (Laplace): 2 pi sqrt(det C_w0wa) = 0.0336, so ln(20 / 0.0336) = 6.39. The pre-registered estimate was 6.4.

### Evidence (planck_runs/mcmc/evidence_w0wa_final.txt)
- w0wa Gaussian ln Z: full -6359.102; halves -6359.048 and -6359.237; bias +0.041; corrected -6359.061.
- ln B(w0wa vs LCDM): Gaussian +0.36. The k-NN (k=2-4) gives -0.14 to -0.04 (within-chain) and +0.66 to +0.69 (cross-chain).
  - Method spread: -0.5/+0.3, so ln B(w0wa) = +0.4 +- 0.4.
  - The within-chain k-NN read low at d=16 in the synthetic test, and it is d=17 here. The cross-chain estimator compares runs of different sizes (20919 vs 10245 unique), so its finite-sample shifts differ between the two models.
- Pre-registered prediction (11 Dec): ln B(w0wa) ~ +0.5 +- 1. Result +0.36: confirmed.
- Ong, Yallup & Handley: -0.30 +- 0.19 (CamSpec PR3 + Planck lensing + DESI DR2 + Dovekie, nested sampling). We get +0.36 +- 0.4 (method) on CamSpec PR4 + ACT DR6 lensing. The difference is 0.66, within the combined method spread plus the data-set differences. Both are "inconclusive" on the Trotta scale (|ln B| < 1).
- Other prior boxes (analytic rescaling, valid as shown above):
  - DESI box with the w0+wa<0 cut (A = 15.5): +0.61.
  - Planck-style box w0 in [-2, 0], wa in [-3, 1] (A = 8; with the cut, 7.5): +1.28 (+1.34).
  - Our conclusion does not depend on the box: no standard box makes w0wa "strong".

### Four-model scorecard (same likelihood stack, same evidence pipeline, Gaussian bias-corrected ln Z, LCDM = 0)

| model | extra params | chi2 gain (27 Nov polish) | ln B vs LCDM | method spread | ln B vs w0wa |
|---|---|---|---|---|---|
| LCDM | 0 | 0 | 0 | - | -0.36 |
| w0waCDM (DESI box) | 2 | -14.0 | +0.36 | -0.5/+0.3 | 0 |
| rational depth law, PPF | 1 | -12.2 | +5.54 | -0.23/+0.27 | +5.18 |
| rational depth law, braided beta=1.5 (hi_class, offset applied) | 1 (+ fixed beta) | -15.4 mean / -17.9 min | +7.34 | -0.08/+0.15 | +6.97 |

- ISW (unWISE, approximate, not in the likelihood): about -0.1 for PPF and -1.1 for braided at beta=1.5. The trapping cut a* <= 0.462 adds +0.08 / +0.10.
- ln B(PPF vs w0wa) = +5.2 at a similar chi2 gain. The difference is almost entirely Occam: one parameter whose prior range is physically fixed (a*^2 in [0, 0.25], horizon existence) vs two parameters in a conventional box of area 20.
  - This is the honest framing: the depth law is not a better fit than w0wa (Delta chi2 ~ 1.8 worse); it is a much more predictive model that fits about as well.
  - A referee can lower our ln B by questioning the a*^2 prior: a 2x wider prior costs 0.69. Making a*^2 > 0.25 physical would need a new argument.
- Pre-registered ln B(PPF vs w0wa) ~ +5 (11 Dec): confirmed, +5.18.

### Replay validation
- 200 thinned samples in 4 parallel parts started at ~14:35. Result appended below when done.

## Scorecard hygiene + prior sensitivity (18 Dec 2026, after Gemini's review of the 4-model table)

### 1. Unified chi2 column. Gemini was right that the old column mixed statistics; checking it found an error
- The old column mixed two statistics:
  - -14.0 (w0wa) and -12.2 (PPF) were 27 Nov polish best fits relative to the polished LCDM point;
  - -15.4 (braided) was an MCMC mean.
- Error found: the LCDM polish was not the minimum. Its chi2+pen is 12638.24 (pen 5.29, A_planck 1.0057 along the flat direction), but the LCDM chain contains a point at 12637.01 (pen 0.97, A_planck 1.0021).
  - The polish-based gains were therefore overstated by >= 1.2 for every model.
  - The braided polish (12621.85 + 0.40 offset = 12622.25) is also 2.2 above its chain minimum (12620.07).
- Chain minima are upper bounds on the true minima (sampling noise ~1). The robust statistic is the posterior mean, which includes the expected +1 per constrained extra parameter (Gemini's point, correct).
- Unified numbers, all from the final burned-in samples of Chains 1-4. Delta is vs LCDM; pen = Gaussian A_planck/calTE/calEE priors; braided includes the +0.40 hi_class offset.

| model | extra params | mean Delta chi2 (data) | mean Delta (chi2+pen) | best-found Delta (chi2+pen) (min over chain and polish) |
|---|---|---|---|---|
| LCDM (ref. <chi2> 12647.71) | 0 | 0 | 0 | 0 (12637.01, chain) |
| w0waCDM | 2 | -10.93 | -11.63 | -13.05 (chain 12623.96; polish 12624.25) |
| rational PPF | 1 | -11.50 | -12.08 | -11.36 (chain 12625.65; polish 12626.03) |
| rational braided beta=1.5 | 1 | -14.81 | -15.65 | -16.94 (chain 12620.07; polish 12622.25) |

- Best-found minima carry ~+-1 sampling uncertainty (and the LCDM one may itself still be ~0.5-1 high). For v3, quote the mean Delta(chi2+pen) as the headline fit statistic, and the best-found as "approximately".
- Interpretation:
  - At best fit, w0wa beats PPF by ~1.7 in chi2.
  - At the posterior mean they are equal (-11.6 vs -12.1), because w0wa pays +1 more for its extra parameter.
  - Braided beats both by ~3-4 (before the unWISE ISW cost, which is not in the likelihood).
- Superseded: "-14.0 (w0wa) and -12.2 (PPF)" in the 27 Nov scorecard and the 18 Dec 4-model table. The 27 Nov BIC/AIC numbers used the same LCDM polish and are also ~1.2 too favourable to every model vs LCDM. Model-vs-model differences (rational vs w0wa) are unaffected.
- The evidence values are unaffected: they never used the polish points.

### 2. Rounding
- All ln B values are computed from unrounded ln Z and then rounded (e.g. braided vs w0wa = 7.336 - 0.362 = 6.974, shown as +6.97, while 7.34 - 0.36 = 6.98). v3 table caption: "differences computed before rounding".

### 3. Flat-a* vs flat-a*^2 prior (importance reweighting; Gemini's suggestion)
- Flat a* in [0, 0.5] means p(x) = 1/sqrt(x) on x = a*^2 in [0, 0.25], vs p(x) = 4 for flat x. Evidence shift = ln E_post[1 / (4 sqrt x)].
  - PPF: -0.407 (block-bootstrap sd 0.006; point value at the mean x is -0.443). Reweighted relative ESS 0.97.
  - Braided: -0.403 (sd 0.006; relative ESS 0.98).
  - Gemini's estimate (-0.44, "slightly smaller once averaged") is confirmed.
- The trapping cut a* <= 0.462 under a flat a* prior is +0.014 (PPF) and +0.036 (braided), vs +0.075 / +0.103 under flat a*^2.

### 4. Prior-sensitivity table (ln B vs LCDM; Gaussian bias-corrected; method spread as in the 4-model table)

| model | prior choice | ln B vs LCDM |
|---|---|---|
| PPF | flat a*^2 in [0, 0.25] (baseline) | +5.54 |
| PPF | flat a*^2 + trapping cut a* <= 0.462 | +5.62 |
| PPF | flat a* in [0, 0.5] | +5.13 |
| PPF | flat a* + trapping cut | +5.15 |
| braided beta=1.5 | flat a*^2 (baseline) | +7.34 |
| braided | flat a*^2 + trapping cut | +7.44 |
| braided | flat a* | +6.93 |
| braided | flat a* + trapping cut | +6.97 |
| w0wa | DESI box w0 [-3,1], wa [-3,2] (A=20; Ong et al.) | +0.36 |
| w0wa | DESI box + w0+wa<0 (A=15.5) | +0.61 |
| w0wa | Planck-style w0 [-2,0], wa [-3,1] (A=8) | +1.28 |
| w0wa | Planck-style + w0+wa<0 (A=7.5) | +1.34 |

- Worst case for the depth law (flat a* PPF, +5.13, vs the most generous w0wa box, +1.34): ln B(PPF vs w0wa) = +3.8, "moderate" on the Trotta scale. Baseline +5.18 is "strong".
  - v3 should say "strong under the physically motivated priors, at least moderate under any standard alternative".
  - The braided worst case is +6.93 - 1.34 = +5.6, but it carries the ISW caveat (~-1.1 at beta=1.5).
- vs LCDM, every PPF/braided prior choice stays > 5.

### Chain 4 replay result (replay_w0wa_{0..3}.txt, 18 Dec 2026)
- 200 / 200 recomputed with no errors.
  - d(-lnpost): mean +0.012 (sd of the mean 0.010), sd 0.147, max |0.37|.
  - All of the scatter is in CamSpec (d chi2 sd 0.29, max 0.75). Every other likelihood is <= 0.013.
  - Largest |z| is 2.6 of 200.
- This is the same CamSpec noise envelope as Chains 1 and 3. Chain 4 is validated as-is.
- All four core chains are finished and converged to the R-1 floor.
- Replay-validated: Chains 1 (PPF), 3 (LCDM) and 4 (w0wa).
- Chain 2 (braided, hi_class) has NOT been replayed. The hi_class-CLASS offset study measured the code offset at LCDM points; it is not a replay of Chain 2's samples. This is a gap: replaying Chain 2 would take ~1 h with hi_class (~16 s/point).
- MCMC compute stopped. Nothing is running. The optional braided beta ~1.1 chain is still open (needs the user's go-ahead).

## Gemini review of the hygiene tables (18 Dec 2026): checks and corrections
- Verified:
  - The cut Planck-box area is 7.5: the removed triangle w0 + wa >= 0 inside w0 [-2,0], wa [-3,1] has area 0.5.
  - The trapping-cut shift roughly halves under flat a*: it removes 7.6 % of linear-a* prior mass vs 14.6 % of a*^2 mass.
- **PPF's best-found min (-11.4) above its chain mean (-12.1).** Gemini infers the true minima from the means with Delta d = +1 / +2: PPF -13.1, w0wa -13.6, braided -16.7, so a w0wa-PPF best-fit gap of ~0.5. The arithmetic is right, but the assumption needs checking. Per-chain test of the Gaussian rule <t> - min_found ~ d_eff - q(d, N), with t = chi2 + pen and q the expected excess of the best of N draws over the true minimum (2.4-2.8 here):

| chain | <t> - min_found | Gaussian expectation (d - q) | d_eff from var(t)/2 |
|---|---|---|---|
| LCDM | 12.92 | 15 - 2.4 = 12.6 | 15.2 |
| w0wa | 14.35 | 17 - 2.8 = 14.2 | 17.4 |
| PPF | 12.19 | 16 - 2.7 = 13.3 | 15.5 |
| braided | 14.21 | 16 - 2.7 = 13.3 | 15.9 |

  - LCDM and w0wa follow the rule.
  - PPF's chain minimum is ~1 "too shallow" (unlucky sampling of the bottom), and its variance suggests a*^2 adds only ~0.3-0.5 effective dof. That estimate is noisy (+-0.7), and the posterior sits 2.3 sd from the a*^2 = 0.25 wall, so it is not fully Gaussian.
  - Braided's minimum is ~1 "too deep" (luck plus favourable CamSpec noise, sd 0.3 per point).
  - Estimates of the w0wa-PPF best-fit gap: 0.5 (means, nominal Delta d), ~1.4 (means, variance-based Delta d_eff), 1.7 (chain minima), 1.8 (27 Nov polish, both models done the same way).
  - For v3: "w0waCDM fits ~1-2 better in chi2 at best fit and equally well at the posterior mean". Do not quote 0.5 or 1.7 as precise.
- Correction to Gemini's summary: braided's adversarial-prior bound (+5.59 vs the tightest w0wa box) ignores the unWISE ISW cost, ~-1.1 at beta=1.5. With it, braided's worst case is ~+4.5, "moderate" like PPF's +3.8. PPF's ISW cost is only ~-0.1.
- Correction to Gemini's summary: it says "four converged, replay-checked chains". Chains 1, 3 and 4 are replay-validated (Chain 4 finished 18 Dec, passed). Chain 2 (braided, hi_class) has NOT been replayed; that is the user's call (~1 h).
- Agreed: keep the beta ~1.1 chain in reserve for review.

### Chain 2 replay result (replay_ratbraid_{0..3}.txt, 18 Dec 2026; user go-ahead)
- Setup check: the current vortex_hiclass_cobaya.py maps braid_c = "dynamic" to the identical c = 9 a*^2 / (6 a*^2 + 2.5) (beta = 1.5) as the Chain 2 backup (vortex_hiclass_cobaya.chain2.py). The "dynamic:<beta>" extension leaves plain "dynamic" unchanged.
- 200 / 200 recomputed in hi_class: no errors, no NaNs, no stability-test rejections.
  - d(-lnpost): mean -0.003 (se 0.010), sd 0.140, max |0.37|. Largest |z| is 2.6 of 200.
  - CamSpec d chi2 sd 0.28, max 0.74 (the same noise envelope as Chains 1, 3, 4).
  - Low-l TT d chi2 max 0.039 (sd 0.004). This is slightly above the CLASS chains (<= 0.002), from hi_class's low-l numerics, and is negligible.
  - Every other likelihood is <= 0.021.
- Chain 2 is validated as-is.
- **All four core chains (LCDM, w0wa, rational PPF, rational braided beta=1.5) are converged to the R-1 floor and replay-validated with 200 samples each. None shows a systematic offset (|mean| <= 0.013), and there were no crashes.**
- Computational phase for v3 closed. Nothing running. In reserve: the braided beta ~1.1 chain (only if a referee asks), and the unWISE dN/dz download for a proper ISW likelihood.
- Gemini's last notes, checked:
  - The truncated-Gaussian variance loss at +2.3 sd is 7 %: 1 - b phi/Phi - (phi/Phi)^2 = 0.933. So PPF's low d_eff reading is mostly Monte Carlo noise. Agreed; the v3 wording doesn't use it.
  - Both corrections together (flat a* + approximate unWISE ISW): PPF ~+3.7 and braided ~+4.5 vs the tightest cut-Planck w0wa box (both "moderate"); PPF ~+5.0 and braided ~+5.8 vs LCDM.
  - The ISW cost was estimated at the flat-a*^2 posterior. It is an external, post-hoc approximation and must be labelled as such in v3.

## v3 figures (18 Dec 2026; vortex_v3_figures.py -> figures_v3/*.pdf, *.png)
- Made from the four finished, replay-validated chains (final_samples) and the beta-scan summary. Colours are fixed per model in every figure: PPF blue, braided orange, w0wa aqua, LCDM grey dashed (dataviz palette slots 1-3, validated).
- **fig_contours:** H0, Omega_m, S8, tau for the 4 models. All three dynamical-DE models shift the same way vs LCDM: H0 down ~0.8-1, Omega_m up ~0.01, S8 up ~0.013. tau for braided is slightly lower (0.052 vs 0.054-0.060).
- **fig_astar:** 1D a*^2 posteriors with the a*^2 = 0.25 horizon wall and the a* <= 0.462 trapping bound. PPF has a shoulder at 0.22-0.25 (the non-Gaussian tail behind its low variance-based d_eff); braided is tighter there.
- **fig_wz:** 68/95 % bands, rational law (Chain 1) vs w0waCDM (Chain 4), with the w = -1 crossing redshifts.
  - Crossing: rational law z_c = 0.469 +- 0.007 (fixed by Omega_m: Omega_m (1+z)^3 = 1); w0wa z_c = 0.364 (+0.079 / -0.059).
  - **Correction to Gemini:** the crossing is not "shared at z ~ 0.47". w0wa crosses ~1.5 sigma earlier. The two w(z) agree within 68 % at z < 0.3 and z > 0.8 and differ most just above z ~ 0.4.
  - w(z=0): rational -0.842 [-0.886, -0.798], w0wa -0.808 [-0.862, -0.750]. w(z=1): -1.131 vs -1.166.
- **fig_beta_isw (a):** Delta chi2 vs PPF along the 25-draw beta scan, for lensing (in the likelihood), unWISE ISW (approximate, external) and their sum.
  - The sum is most negative at beta = 1.05 (-1.81) and weakest at 1.5 (-0.64).
  - Caveat in caption: braided-minus-PPF lensing includes the hi_class-CLASS offset (~ -0.1 to -0.2).
- **fig_beta_isw (b):** unWISE A_ISW / LCDM per sample vs the Krolewski & Ferraro (arXiv:2110.13959) points.
  - **Caption must state:** Gaussian dN/dz stand-ins, no magnification term, diagonal errors.
  - Gemini called these "verified unWISE points". The measured values are verified (Table 2); the model predictions use stand-in windows.
- Not made: Gemini's "tomographic trend z = 0.1-1.5". The std-bin ISW results (z = 0.1-1.0 Gaussian windows) exist in isw_tg_ratbraid_*.txt and could be added as a panel if wanted.

## v3 figure fixes + manuscript draft (18 Dec 2026, after Gemini's figure audit; user go-ahead via pasted reply)

### Figure fixes (vortex_v3_figures.py; previous version kept in the session scratchpad)
- Gemini's three overlap claims were checked on the rendered PNGs and were all correct:
  - fig_astar: the second legend line ran over the posterior peaks, and the horizontal "no horizon" label overflowed the right axis edge.
  - fig_beta_isw (b): the "unWISE (Krolewski & Ferraro 2022)" legend entry crossed the right spine.
  - fig_contours: the S8 bottom tick (0.79) and the tau top tick (0.09) nearly touched.
- Fixes:
  - fig_astar: legend labels shortened to "PPF" / "braided (beta=1.5)"; ylim 1.25; grey strip widened to 0.275; "no horizon" label rotated and centred in the strip; trapping label moved to y = 0.95, clear of the PPF curve.
  - fig_beta_isw (b): label changed to "unWISE data" (citation moved to the caption); columnspacing 0.8. The first attempt ("unWISE (K&F 2022)") still touched the spine in the LaTeX PDF render.
  - fig_contours: tau range limited to 0.025-0.085; H0 axis label now has units.
- Re-rendered and inspected, both as standalone PNGs and inside the compiled PDF.
- Gemini's other numbers checked:
  - "uptick at beta = 1.0 is numerical, c_s^2 ~ 1e-3 near z ~ 20": matches the beta-scan notes (min c_s^2 ~ 0.001 at z ~ 23, per-draw scatter about 2x).
  - "low-z recovery 0.99 -> 0.94 -> 0.85 at z = 0.1-0.5": these are the A_raw values (0.987 / 0.941 / 0.846). The bias-normalized values, used in the draft, are 0.977 / 0.928 / 0.834.
  - "~10x tighter crossing": 0.007 vs ~0.07, correct.
  - "w0wa's best-fit edge comes from its earlier crossing": a plausible hypothesis, not tested. The draft labels it as such.

### Manuscript v3 draft
- New file: ~/Downloads/the_4d_to_3d_horizon_vortex_cosmology_version_3.tex (17 pages). No older file was touched.
- Local build: zenodo_v3/build/v3.pdf (LuaLaTeX via TinyTeX, figures copied to zenodo_v3/build/figures_v3/). The .tex expects a figures_v3/ folder next to it.
- Framing, as proposed in the pasted review:
  - observational paper first; the Myers-Perry geometry as a one-section motivation, including the no-go list;
  - v1/v2 speculative sections (axioms, BH paradoxes, spin and JWST ansaetze) not repeated, only referred to via the concept DOI.
- Every table was recomputed from the final samples (scratchpad v3_table.py): parameters, per-likelihood mean Delta chi2, evidence, prior sensitivity, convergence/replay.
  - Braided per-likelihood numbers have the +0.40 offset distributed as measured: CamSpec -0.25, lensing -0.10, low-l TT -0.055.
- Honesty items written into the text:
  - the rational form was chosen after the compressed comparison, which is shown as its own table;
  - a heuristic trials penalty ln 4 ~ 1.4 is given as a reader's bound: it leaves ln B ~ +4.1 vs LCDM and ~ +2.4 vs w0wa in the worst-prior case;
  - the prior range depends on the undeveloped geometry;
  - the braided value depends on choices (alpha_B family, beta, offset assumption) and on the approximate ISW cost;
  - no H0 relief; S8 is slightly higher.
- New derived numbers (from the chains):
  - rho_DE peak at z_c = 1.100 +- 0.028 rho_DE,0;
  - w(z -> inf) = -1.30 +- 0.08; w(future) -> -0.70; w0 = -0.843 +- 0.043;
  - braided z_c = 0.472 +- 0.007.
- Not yet done:
  - citations new in v3 (Ong et al. given without titles, Krolewski & Ferraro title, Mead 2021, Rosenberg 2022, ACT DR6, Carron 2022, hi_class, Bellini-Sawicki, Brooks-Gelman, Heavens 2017) need checking against arXiv before submission;
  - code/check_results.py is not updated for v3 values;
  - the reproducibility section still has a draft note (repo tag v3.0 not released);
  - the pdfLaTeX path is untested;
  - repo clean-up, Zenodo v3 and endorsement emails need the user's go-ahead (emails are for the user to send).

## v3 draft, round 2 (18 Dec 2026): Gemini's read-through, citation check, v3 checker, pdfLaTeX build

### Gemini's points, checked
- **Braided gain is not "mostly lensing": correct.** In Table 4, braided minus PPF is: low-l TT -1.15, low-l EE -0.59, CamSpec -0.59, lensing -0.52, BAO+SN -0.43.
  - The fixed-parameter beta scan gives a lensing gain of -2.7. That number holds the parameters at the braided posterior, with lower ln A_s (3.033 vs 3.044) and lower tau (0.052 vs 0.056).
  - The PPF posterior recovers about 2.0 of those 2.7 by keeping A_s higher: at the PPF chain's own parameters its mean lensing chi2 is 20.59, vs 22.61 at Chain 2's.
  - The abstract, summary and Section 4.2 now say this. Section 4.6 gives the reading, labelled as an interpretation, not a separate test.
- **Citations** (two web-fetch passes over all 29 arXiv IDs cited in v3; all pages loaded):
  - Ong et al.: the first author is Dily Duan Yi Ong (D. D. Y. Ong), and both titles are now added. Gemini was right.
  - Gemini said the DESI author is "Abdul Karim" without a hyphen. That is wrong: arXiv shows "M. Abdul-Karim", so it is unchanged.
  - Found by the check: the Madhavacheril et al. title was wrong in the draft. The correct title is "The Atacama Cosmology Telescope: DR6 Gravitational Lensing Map and Cosmological Parameters".
  - Mead et al. first author: "A. Mead" (the draft had "A. J."). The NPIPE paper's author "Y. Akrami et al." is added.
  - All other titles, authors and journal refs match arXiv. The DES-Dovekie volume and article number (548, stag632) are not shown on arXiv and were kept from v2.
  - KiDS-Legacy: S8 = 0.815 (+0.016/-0.021), verified. The text now separates DES Y3 (further away) from KiDS-Legacy (within about 0.5 sigma).
- **PPF R-1 floor** (vortex_mcmc_rfloor.py ratppf):
  - median n_eff 232, giving a floor of 0.035 (68 % band 0.028-0.045); the observed 0.043 is inside the band.
  - The cosmology block is 0.016 against a floor of 0.018.
  - So all four runs are at their floors. Table 2 is updated.
- **Smaller edits:**
  - "k = 1 lock" is now "unity lock"; "(for Omega_m ~ 0.31)" added next to 0.462.
  - Section 4.3 w values are labelled as medians.
  - The Table 1 caption now says what "capped" means: Delta = 0.3 was read off a Delta scan whose free best fits were 0.23-0.30, so it counts as a second parameter.
  - The summary's H0 and S8 ranges now match Section 4.1.
  - The Table 5 caption explains why k = 1 is left out: it was the noisiest and most biased on the synthetic chains.
  - Fig. 4(b) x-label shortened; the GitHub URL is added on its own line.
- **Title flip** (lead with the observational title, series name second): not applied; this is the user's call.

### vortex_check_v3.py (new; not in the repo, and code/check_results.py is untouched)
- It recomputes 92 quoted numbers from the final samples and evidence reports and checks that each formatted string occurs in the .tex. The numbers cover Table 3, the derived rational-law quantities, Table 4 by likelihood, ln B values, and Table 6 reweightings and box shifts.
- First run: 87 / 92. Paper corrections it forced:
  - w0wa DESI box + cut: **+0.62**, not +0.61 (0.362 + ln(20/15.5) = 0.617). The +0.61 in the 18 Dec hygiene table was a rounding slip.
  - PPF flat-a*: **+5.14**, not +5.13 (unrounded 5.542 - 0.407). The worst case is still +3.8.
  - z_c: **0.470 +- 0.007** (posterior mean; median 0.4695), not 0.469. The 0.469 came from the w(z) draws in the figure script. Braided: 0.472 +- 0.007.
  - PPF 99 % edge of a*^2: **0.239** (0.23950 from the final samples), not 0.240. The 0.21 trigger is unaffected.
- After these fixes: 92 / 92 pass.

### Builds
- pdfLaTeX (the arXiv default) and LuaLaTeX both build 17 pages with no errors, overfull boxes, or undefined references or citations. The pdfLaTeX log shows no missing characters, the .tex source has no non-ASCII characters, and the rendered pages look right.
- pdfLaTeX PDF: zenodo_v3/the_4D_to_3D_horizon_vortex_cosmology_v3_draft.pdf.

### v3 title flip + pre-release switches (18 Dec 2026; user's decision)
- Title order flipped at the user's request:
  - line 1 (bold, \Large, 3 balanced lines): "A One-Parameter Bounded Phantom-Crossing Dark-Energy Law Confronted with Planck PR4, ACT DR6 Lensing, DESI DR2 and DES-Dovekie";
  - series subtitle: "The 4D-to-3D Horizon Vortex Cosmology, Version 3".
  The PDF metadata title is updated to match.
- "DRAFT," removed from the date line. vortex_check_v3.py is added to the Section 7 script list.
- The "(tag v3.0, to be created at release)" placeholder stays until a tag exists.
- Carron et al.: the .tex already has [astro-ph.CO]. Gemini's "[astro-ph.Co]" was a PDF text-extraction artefact, not a source error.
- Gemini reports that the DES-Dovekie journal entry (MNRAS 548 (2026) stag632, doi:10.1093/mnras/stag632) matches the publisher's record. I have not checked this myself.
- Rebuilt: pdfLaTeX and LuaLaTeX, 17 pages each, no errors, overfull boxes or missing characters. vortex_check_v3.py: 92 / 92.

### v3 pre-release audit (18 Dec 2026; user asked for a fully error-free v3.0)
- Method:
  - checked Gemini's 8 points;
  - checked every code-setting claim against the chains' updated.yaml files and the CLASS / hi_class sources;
  - re-verified all 29 citations (categories, plus quoted literature values) with a web-fetch pass;
  - recomputed the open numbers from the final samples;
  - read the whole .tex line by line;
  - inspected all 18 rendered pages.
- Gemini's points, all correct and applied:
  - Table 1 signs flipped, so negative = better as in Table 4;
  - Table 4 note on rounding (braided rows sum to -14.79 vs total -14.81; PPF -11.51 vs -11.50);
  - "u^1" rephrased;
  - future w = -0.70 +- 0.08;
  - HMcode-2020 named (it is the default in both CLASS 3.4.2 and hi_class; the chains set no version);
  - stopping rule reworded to match the PPF run;
  - Savage-Dickey wording;
  - "At fixed parameters" added in Section 4.6.
- Gemini's "no errors remain" was wrong. Further errors found and fixed (several were mine, from the draft):
  - **Crossing offset: about 1.3 sigma, not 1.5.** 10.4 % of the w0wa posterior has z_c >= 0.470 (one-sided 1.26 sigma; the difference distribution gives 1.25 sigma). Summary and Section 4.3 corrected.
  - **Replay caption:** "no other likelihood changes by more than 0.02" was false for the hi_class run (low-l TT max 0.039; others up to 0.021). Now: 0.013 in the CLASS runs, 0.04 in hi_class.
  - **ThreadSanitizer** ran on 42 points, not 380; the text now says so.
  - **Half-split corrections** are 0.03-0.05 (final: LCDM 0.034, w0wa 0.041, PPF 0.049, braided 0.046), not 0.03-0.11. The 0.113 was from the preliminary Chain 3.
  - **Section 7 claimed the modified codes differ "only by the background option".** The CLASS fork also has the IDE option and the other vtx options (all off in these runs). Reworded.
  - **ISW "tension" wording:** the braided chi2 of 3.0 for 3 points is an acceptable fit. The correct statement is "disfavoured relative to LCDM by Delta chi2 ~ 1.0-2.3 (~1-1.5 sigma)". Abstract and Section 4.6 reworded.
  - **PR4 CamSpec and A_L:** its abstract says only that A_Lens shifts toward LCDM. "does not show the anomaly" softened to "largely goes away"; "A_L-free stack" renamed.
  - **z_max** = 1/sqrt(2 a*) is 1.1 at the fitted a* = 0.385, not 1.2. The squashing figure is now a*^2 ~ 0.15, not 0.1.
- Additions for precision:
  - HMcode-2020 is applied to the braided linear spectrum without a modified-gravity calibration (hi_class has no MG non-linear model); added to Limitations;
  - hi_class normalization of the alpha-basis; fully dynamical perturbations (method_qs_smg = fully_dynamic);
  - DES Y3 S8 = 0.776 +- 0.017 (verified) gives 2.6-2.8 sigma for the dynamical models vs 2.1 sigma for LCDM; KiDS-Legacy 0.6-0.7 sigma;
  - the published 3.2 sigma for the w0wa LCDM exclusion; Ong et al.'s "with Planck 2018 lensing";
  - Table 3 caption: the w0wa z_c is a median; the Savage-Dickey tail is now quantified (0.07 % / 0.003 % of weight below 0.02, none below 0.013).
- Layout fixes:
  - Table 2 restructured: the replay columns no longer wrap;
  - the hi_class line break in the reference title removed;
  - the draft NOTE comment and "to be created at release" removed. Section 7 says "release tag v3.0", so the tag must be created with exactly that name.
- Builds: pdfLaTeX and LuaLaTeX both 18 pages, with no errors, overfull boxes, undefined references or missing characters. Only minor underfull lines remain, in the bibliography and the script list. vortex_check_v3.py: 92 / 92.
- Release-time obligations the text now makes (Section 7):
  - the release must contain the scripts listed;
  - the modified CLASS and hi_class sources (or patches);
  - the final chains, covariance matrices and analysis reports;
  - the research log.
  If any of these is left out, Section 7 must change before tagging.

### v3.0 release package staged (18 Dec 2026; user: include everything Section 7 lists, split between git tree and release archive)
- Last text fixes:
  - summary bullet 5: "in mild tension" now reads "which unWISE mildly disfavours relative to LCDM";
  - the missing "and" between the two sanitizer names is restored;
  - Section 7 now says what is in the git tree (code, configs, patches, covmats, reports, log) and what is in the v3.0 release and Zenodo archive (chains, full modified sources).
  PDF rebuilt (18 pages, both engines clean); checker 92 / 92.
- DES-Dovekie reference verified against Crossref and the OUP page: MNRAS 548 (4), stag632, doi:10.1093/mnras/stag632, online 14 Apr 2026.
- Package built by zenodo_v3/build_release_v3.sh. It only reads the repo clone and touches no network.
  - overlay/ (for the repo): paper/v3, code/v3, and updated root README, CHANGELOG, CITATION and code/paper READMEs.
  - release_assets/: PDF, source zip, chains_v3.tar.gz (18 MB), and the patched CLASS and hi_class trees.
- Design choice: the final posterior samples (gzipped, about 1.5-3 MB each) are in git, so the checker runs from a plain clone. The raw chains are in the release tarball, as the user asked. v2 kept its chains in git too.
- Patches:
  - CLASS changes 4 files (background.c, input.c, perturbations.c, background.h); hi_class changes 3 files on top of upstream 4f0aad6.
  - Both apply cleanly to pristine upstream. The rebuilt trees equal the code that ran the chains (CLASS identical apart from local .bak backups).
  - The patched CLASS compiles and runs explanatory.ini.
- Cold-start test (git archive of the repo + overlay, in a temporary directory):
  - checker 92 / 92 with python -I and numpy only; SHA256SUMS verify;
  - the chains extract into code/v3/planck_runs/mcmc; vortex_mcmc_final.py regenerates the PPF and w0wa final samples with max |diff| 0.0, and the reports and covmats byte-identical;
  - the checker on the regenerated samples gives 92 / 92;
  - the figure script reproduces all four PNGs byte-identically;
  - the paper compiles with pdfLaTeX from paper/v3.
- vortex_check_v3.py and vortex_v3_figures.py now read .txt or .txt.gz, and the checker defaults to the repo's paper path.
- Steps for the push / tag / GitHub Release (needs the user's go-ahead) and for Zenodo (the user uploads): zenodo_v3/V3_RELEASE_STEPS.md.

## Post-v3.0 research queue + SN-sample swap launched (18 Dec 2026)

### SN-sample swap (vortex_sn_swap.py -> planck_runs/mcmc/sn_swap/), running
- Addresses the v3 limitation "only one SN sample in the MCMC". Importance-reweights all four final chains from DES-Dovekie to Pantheon+, Union3 and DES-Y5: r_i = exp[-(chi2_X - chi2_Dov)/2], Z_X/Z_Dov = <r>.
- The background is recomputed per sample with CLASS (H0, omega_b, omega_cdm, DE parameters; no theta_s shooting). The braided chain uses the CLASS VTX build, because its background is the same rational law.
- Validation on 8 samples per chain: recomputed Dovekie chi2 equals the stored chi2__sn.desdovekie to 1e-4 for all four models, braided included.
- Rate ~23 samples/s, 52,970 samples, ~40 min. The report (ln<r> with bootstrap error, ESS, reweighted Om, a*^2, z_c, w0/wa, and ln B vs LCDM per SN sample) goes to sn_swap_report.txt.
- Caveat to keep: valid only where the reweighted ESS stays large; Pantheon+/DES-Y5 share SNe with Dovekie, so these are swaps, not combinations.

### Queue (ranked; light jobs first, multi-day chains need the user's go-ahead)
1. Growth: f sigma8 reweighting (local SDSS DR16 FS files; needs a full CLASS run per thinned sample, a few h per chain). Closes the "no growth data" limitation and tests the S8 prediction.
2. Model-independent crossing test: correlated-prior / GP w(z) from DESI DR2 + each SN sample; compare with z_c = 0.470 (Test 2, open since Nov).
3. DESI DR3 / Euclid Fisher forecast: precision on z_c, rational law vs w0wa discrimination; pre-registration.
4. Cosmic chronometers H(z) reweighting (cc_data local; minutes; weak but independent).
5. Free neutrino mass chains (PPF + LCDM, ~4 d each; go-ahead needed). Phantom crossing relaxes the Sum m_nu bound in w0wa analyses; the bounded law may too.
6. Braided beta ~ 1.1 chain (~6 d; go-ahead needed).
7. Theory: field realisation of w = -1 - 2a*^2 tanh[(3/2)(N - N_c)] (two-field quintom or Horndeski designer with stability checks); and the unity lock rho_m(z_c) = rho_crit,0 as a density-triggered transition (symmetron-like threshold), speculative lead.

### SN-sample swap: RESULT (18 Dec 2026; planck_runs/mcmc/sn_swap/sn_swap_report.txt)
- Completed for all 52,970 samples, no errors. Recomputed Dovekie chi2 equals the stored values (max |diff| 1e-4) in all four chains.
- The large common ln<r> (+113 Pantheon+, +804 Union3, -3.5 DES-Y5) is the different chi2 normalisation of each sample and cancels in ln B.
- **ln B vs LCDM per SN sample** (Gaussian bias-corrected Dovekie baseline + reweighting shift):

  | SN sample | w0wa | PPF | braided | PPF - w0wa |
  |---|---|---|---|---|
  | DES-Dovekie (paper) | +0.36 | +5.54 | +7.34 | +5.18 |
  | Pantheon+ | -1.28 | +4.19 | +5.99 | +5.47 |
  | DES-Y5 | +3.93 | +9.27 | +10.85 | +5.34 |
  | Union3 | +2.62 (unreliable) | +7.15 | +8.62 | (+4.5) |

- **Reliability:** ESS after reweighting is 5400-5900 (of ~6000) for Pantheon+, 2700-3600 for DES-Y5, 1600-2200 for Union3 in the rational chains. **w0wa + Union3 fails: ESS 37 of 12,011, with 10 samples carrying 36% of the weight.** Its ln B (and so PPF - w0wa for Union3) cannot be trusted. Importance sampling misses the shifted peak, which usually biases ln<r> low, so +2.62 is likely an underestimate. Settling it needs a w0wa + Union3 chain.
- **Ordering check:** w0wa's preference rises Pantheon+ < Union3 < DES-Y5. That matches the DESI DR2 paper's ordering (2.8 / 3.8 / 4.2 sigma). Dovekie, the recalibrated DES-Y5, lies between Pantheon+ and DES-Y5, as the Dovekie paper reports.
- **Main result:** the rational law's lead over w0wa barely moves with the SN sample: +5.2 (Dovekie), +5.5 (Pantheon+), +5.3 (DES-Y5). Its lead over LCDM ranges +4.2 (Pantheon+) to +9.3 (DES-Y5).
- **The crossing stays locked:** z_c = 0.470 +- 0.007 (Dovekie), 0.471 (Pantheon+), 0.464 (DES-Y5), 0.463 (Union3); the shifts are <= 1 sigma. w0wa's z_c moves 0.38 -> 0.37 / 0.42 / 0.45.
- **a*^2 is SN-dependent:** 0.151 +- 0.042 (Dovekie), 0.137 (Pantheon+), 0.187 (DES-Y5), 0.198 +- 0.038 (Union3). Union3 pushes it towards the 1/4 wall, as in the Nov compressed fits. w(inf) = -1 - 2a*^2 would be -1.27 / -1.37 / -1.40.
- **Status:** answers the v3 limitation "only one SN sample in the MCMC" for PPF and braided (reweighting, not chains). For v3.1 or v4, quote the Pantheon+ / DES-Y5 rows; Union3 only for the rational models.

### SN swap: Gemini's three follow-up checks (19 Dec 2026)
1. **LCDM ESS:** already in the report and healthy: 5870 (Pantheon+), 5844 (Union3), 5660 (DES-Y5) of 5926. The vs-LCDM numbers are not distorted by Chain 3; the only failed reweighting is w0wa + Union3 (ESS 37).
2. **w0wa crossing drift:** 0.376 +- 0.090 (Dovekie, weighted mean), 0.374 (Pantheon+), 0.421 +- 0.082 (DES-Y5), 0.452 (Union3). **Correction to Gemini:** the 0.45 is the unreliable Union3 reweighting (ESS 37), so do not quote it. The reliable shift is to 0.42 on DES-Y5, where the offset from the rational law's 0.464 drops to ~0.5 sigma. So part of the v3 "1.3 sigma" crossing offset depends on the SN calibration; the rational z_c moves only 0.463-0.471.
3. **Trapping bound** (posterior fraction with a*^2 > 0.213, i.e. a* > 0.462):

   | SN | PPF | braided |
   |---|---|---|
   | Dovekie | 8.1% | 5.4% (paper: 92% / 95% inside) |
   | Pantheon+ | 4.4% | 2.8% |
   | DES-Y5 | 29% | 20% |
   | Union3 | 44% | 31% |

   An honest stress point: with Union3 or DES-Y5 the geometric trapping bound no longer holds for a large share of the posterior (it is reported, not imposed, so the fit is unaffected). The posterior with a*^2 > 0.22 is 5.7% (PPF) vs 3.7% (braided) on Dovekie, and 36% vs 24% on Union3.
   Braided - PPF ln B: +1.79 (Dovekie), +1.80 (Pantheon+), +1.58 (DES-Y5), +1.47 (Union3). It narrows exactly where the SNe pull a*^2 up, consistent with Gemini's reading: the PPF posterior has more mass in the 0.22-0.25 shoulder that the braided chain suppresses, so it gains more there.

### Crossing-position test, compressed first look (vortex_crossing_rivals.py), running
- Earlier work matters here. The Nov full-stack k-profiles (v2 depth law, Planck 2018 + DESI DR2) preferred a LATER crossing, k ~ 1.3-1.45 (z_c ~ 0.61-0.67), and disfavoured k < 0.9 (k = 0.85: dchi2 = 3.1). That is the opposite of the hypothesis "the w0wa edge comes from crossing earlier (z ~ 0.36)". The Nov interpretation was that k > 1 softened the steep phantom tail, which the bounded rational law now does by construction. So the k test has to be redone for the rational shape.
- Forms: unity lock (v3); equality lock w = -1 + 2a*^2 (1-r)/(1+r) with r = rho_m/rho_DE (no rho_c0; solved analytically via dy/dx = 3 + 6a*^2 tanh(y/2), checked against the ODE to 2e-5; z_c ~ 0.33 at a*^2 = 0.15); free crossing u_c = k; and a fixed-k profile k = 0.5-2.0, for each SN sample.
- Gemini's "zero why-now coincidence" claim for the equality form is only half right. It removes the reference to rho_c0, but the standard coincidence (why equality is recent) remains.

### Crossing-position test: RESULT (compressed; planck_runs/crossing_rivals.txt)
dchi2 vs LCDM (compressed: SNe + DESI DR2 + Planck 2018 distance priors + CC). The unity lock and the equality lock have 1 parameter each; free crossing and w0wa have 2.

| SN | unity lock (z_c) | equality lock (z_c) | free crossing k (z_c) | w0wa | lock cost vs free |
|---|---|---|---|---|---|
| Dovekie | +7.31 (0.467) | +6.89 (0.320) | +7.79, k 0.85 (0.39) | +7.82 | 0.48 |
| Pantheon+ | +5.54 (0.468) | +5.20 (0.319) | +5.79, k 0.87 (0.40) | +5.50 | 0.25 |
| Union3 | +10.87 (0.451) | +6.67 (0.321) | +10.94, k 1.05 (0.47) | +10.92 | 0.08 |
| no SNe | +5.17 (0.450) | +3.29 (0.320) | +5.70, k 1.17 (0.51) | +5.73 | 0.53 |

- **The crossing hypothesis holds (compressed).** With the crossing freed, the rational shape matches w0wa's chi2 to within 0.3 for every SN sample (7.79 vs 7.82, 5.79 vs 5.50, 10.94 vs 10.92, 5.70 vs 5.73). So w0wa's small chi2 edge over the unity lock (0.0-0.6) is entirely the crossing position, not the transition width or the high-z asymptote.
- **The unity lock is cheap:** it costs <= 0.53 against the free crossing. The profile's Dchi2 < 1 range is z_c ~ 0.31-0.51 (Dovekie), 0.30-0.56 (Pantheon+), 0.40-0.55 (Union3), 0.42-0.60 (no SNe); z_c = 0.47 lies inside all four. Direction: Dovekie and Pantheon+ pull earlier (k ~ 0.85, z_c ~ 0.39), CMB + BAO alone pull later (k ~ 1.17), Union3 sits on the lock.
- **The equality lock (crossing at rho_m = rho_DE, z_c ~ 0.32) is disfavoured** relative to the unity lock, at equal parameter count: Dchi2 = -0.42 (Dovekie), -0.34 (Pantheon+), -4.20 (Union3), -1.88 (no SNe). The data do not support an equality trigger; the crossing precedes matter-DE equality. Mild with Dovekie/Pantheon+, clear with Union3 and with CMB + BAO alone.
- **This settles the Nov puzzle:** the v2 depth law's k ~ 1.3-1.45 lean disappears with the bounded shape (profiles now centre at k ~ 0.85-1.17), which supports the Nov hypothesis that k > 1 was softening the steep phantom tail.
- Caveats: compressed (Planck 2018 distance priors, not the v3 PR4 + ACT stack); best-fit a*^2 reaches 0.24-0.31 for Union3 / no SNe (the compressed prior allows up to 1). A full-stack check would be a PPF chain with free k (~4 d, go-ahead needed) or a k-profile of minimizations.

### tau without low-ell EE (vortex_tau_check.py -> planck_runs/mcmc/tau_check.txt; 19 Dec 2026)
"Rest of data" = everything except planck_2018_lowl.EE (high-ell CamSpec, low-ell TT, ACT lensing, DESI DR2, Dovekie).

| model | full-data tau | lowl.EE alone (fit) | rest-of-data tau (deconvolved) | rest vs EE | reweighting ESS |
|---|---|---|---|---|---|
| LCDM | 0.0602 +- 0.0071 | 0.0483 +- 0.0088 | 0.083 +- 0.012 | 2.3 sigma | 20 / 5926 |
| w0wa | 0.0542 +- 0.0071 | 0.0494 +- 0.0081 | 0.071 +- 0.015 | 1.3 sigma | 764 / 12011 |
| PPF | 0.0558 +- 0.0070 | 0.0494 +- 0.0082 | 0.073 +- 0.014 | 1.5 sigma | 19 / 6146 |
| braided | 0.0519 +- 0.0067 | 0.0499 +- 0.0080 | 0.057 +- 0.013 | 0.5 sigma | 188 / 6352 |

- **Method:** the deconvolution fits chi2_EE(tau) as a quadratic over the samples (rms residual 0.12-0.23 in chi2), then divides it out of the full posterior, assuming Gaussian shapes. Direct reweighting (w x exp(+chi2_EE/2)) agrees where it can be trusted (LCDM 0.0833, PPF 0.0748), but its ESS collapses.
- **Correction to Gemini's prediction:** ESS collapse is NOT a tension signal. Removing low-ell EE widens tau by ~2x, so reweighting a narrow chain to a wide target collapses the ESS in any model. PPF collapses as badly as LCDM (19 vs 20). The deconvolution is the usable number.
- **Result:** without low-ell EE, LCDM's other data want tau = 0.083 +- 0.012, 2.3 sigma above what low-ell EE says. This matches the published "DESI + CMB in LCDM pulls tau up" diagnostic. The dynamical models reduce that pull to 1.3 sigma (w0wa), 1.5 sigma (PPF) and 0.5 sigma (braided).
- The PPF rational law and w0wa ease it about equally; only the braided version removes it. That fits the braided gain sitting partly in the CMB (low-ell TT, lensing), where the tau-A_s degeneracy enters.
- **Caveats:** Gaussian approximation; SimAll is non-Gaussian at low tau; a proper check is a chain without lowl.EE (~4 d per model).
- **Literature:** Kessler et al. arXiv:2504.00776 (title, authors and Models 1-4 checked on arXiv; v2 8 Sep 2026). The journal reference "PRD 114, 063501" quoted by Gemini is NOT listed on arXiv; unverified. GEDE formula checked against arXiv:2001.05103 Eq. 4: z_t is derived, and Delta = 1 equals PEDE only with z_t = 0.

### One-parameter benchmark: RESULT (vortex_one_param_benchmark.py -> planck_runs/one_param_benchmark.txt; 19 Dec 2026)
Compressed (SNe + DESI DR2 + Planck 2018 distance priors + CC); dchi2 vs LCDM; one DE parameter unless stated.

| model | Dovekie | Pantheon+ | Union3 | no SNe | worst shortfall vs best 1-param |
|---|---|---|---|---|---|
| w0wa (2 params, ref.) | +7.82 | +5.50 | +10.92 | +5.73 | - |
| RATIONAL (v3) | +7.31 | +5.54 | +10.87 | +5.17 | 2.00 (Pantheon+) |
| Kessler M3 | +7.45 | +5.67 | +10.23 | +4.95 | 1.87 |
| BA, crossing at u = 1 | +6.97 | +5.21 | +10.92 | +5.34 | 2.33 |
| CPL, crossing at u = 1 | +6.99 | +4.97 | +10.92 | +5.28 | 2.57 |
| Kessler M1 | +7.40 | +3.98 | +10.39 | +4.61 | 3.56 |
| Kessler M4 | +2.33 | +7.54 | +7.36 | +5.50 | 5.12 |
| Kessler M2 | -3.20 | -8.93 | +9.18 | +5.92 | >10 |
| v2 depth law / v1 linear | +6.82 / +6.99 | +5.95 / +4.99 | +7.19 / +6.62 | +3.83 / +3.10 | |
| thawing (calibrated) | +2.24 | +1.53 | +2.72 | 0.00 | |
| GEDE / wCDM | +0.62 / +0.58 | +0.33 / +0.31 | +0.44 / +0.39 | +0.68 / +0.64 | |
| PEDE (0 params) | -47.7 | -40.8 | -29.9 | -8.8 | |

- **The honest answer to the referee question: the rational law does NOT uniquely lead its weight class.** It is in a top tier of one-parameter phantom-crossing laws, all within ~0.5 of each other on Dovekie, Union3 and no-SNe: rational, Kessler M3/M1, and CPL/BA with the crossing locked at u = 1. All of them give w0 ~ -0.80 to -0.87.
- Among single models, the rational law and Kessler M3 are the most consistent across SN samples (worst shortfall ~2, both on Pantheon+, where M4's low-z oscillation fits best).
- Non-crossing one-parameter laws (wCDM, calibrated thawing, GEDE) gain little (0-2.7). PEDE is strongly excluded.
- **The bounded tanh shape gives no chi2 advantage by itself:** CPL and BA forced through the same crossing (u = 1) match it within -0.3 to +0.6. Together with the crossing-rival test, the chi2 content is "phantom crossing near z ~ 0.45 with one amplitude". The ln B lead over w0wa is therefore mostly a 1-vs-2-parameter Occam effect that any member of this class would share, given a comparable prior width.
- What still distinguishes the rational law (to state in v4, not overclaim):
  - the crossing is predicted by the unity lock, not fitted; CPL-u and BA-u borrow it;
  - the prior range a*^2 in [0, 1/4] is set in advance (Kessler-type w0 priors are arbitrary, and the Occam factor scales with them);
  - it is bounded, with falsifiable predictions (w >= -1 - 2a*^2, rho_DE peak at z_c).
  Shape alone is not an argument.
- Caveats: compressed likelihood (Planck 2018 distance priors, not the v3 stack); chi2 only, no evidences (evidence needs each model's prior width); Kessler et al. used their own priors and data combinations.
- **For a v3.1/v4 discussion:** add one paragraph that the Occam gain is generic to one-parameter crossing laws, and that the specific content is the locked crossing plus the bounded range. That pre-empts the referee instead of being caught by one.
