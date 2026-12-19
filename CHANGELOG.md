# Changelog

## v3.0 (December 2026)

A new paper built on v2, now led by its observational title: *A One-Parameter Bounded Phantom-Crossing Dark-Energy Law Confronted with Planck PR4, ACT DR6 Lensing, DESI DR2 and DES-Dovekie* (series subtitle: The 4D-to-3D Horizon Vortex Cosmology, Version 3).

### Paper
- **New law: the rational (bounded) depth law.** w = −1 + 2a\*²(1 − u)/(1 + u) with u = Ωₘ(1+z)³. It has the same crossing and crossing slope as the v2 depth law, is bounded at all redshifts and needs no numerical cap. The paper states that this form was chosen after the v2 analysis and discusses the consequence for the evidence (a heuristic trials correction is given).
- **New data stack:** Planck PR4 CamSpec TTTEEE, Planck 2018 low-ℓ TT/EE, ACT DR6 + Planck PR4 lensing, DESI DR2, DES-Dovekie (replacing Planck 2018 Plik).
- **Four like-for-like MCMC analyses:** ΛCDM, w₀wₐCDM, the rational law with PPF perturbations, and a covariant kinetic-braiding (Horndeski G₃) completion in hi_class. All are converged to the inter-chain noise floor and replay-validated.
- **Bayesian evidence** (bias-corrected Gaussian, cross-checked with k-NN estimators):
  - rational law vs ΛCDM: ln B = +5.54;
  - vs w₀wₐCDM: +5.18;
  - w₀wₐCDM vs ΛCDM: +0.36.
  A prior-sensitivity table shows the least favourable case at +3.8 against w₀wₐCDM.
- **Braided sector:** CMB lensing versus an approximate unWISE galaxy-ISW comparison, and a scan in braiding strength.
- **Speculative v1/v2 material** (axioms, black-hole paradoxes, galaxy-spin and JWST ansätze) is not repeated. The geometry is summarised as motivation, with its no-go results.

### Code (`code/v3/`)
- Chain driver, hi_class bridge, convergence floor, replay validation, evidence estimators with a synthetic test, the code-offset study, the β scan and galaxy-ISW scripts, and the figure script.
- `vortex_check_v3.py` recomputes 92 numbers quoted in the paper from the final samples and checks them against the LaTeX source.
- In git: Cobaya configs of all 16 chains, covariance matrices, final posterior samples (gzipped), all analysis reports, unified diffs for CLASS and hi_class, and the dated research log.
- Release assets (GitHub v3.0 Release and Zenodo): the raw chains, and the patched CLASS and hi_class source trees.
- Nothing in `code/` outside `code/v3/` changed, apart from a pointer at the top of `code/README.md`.

## v2.1 (November 2026)

Corrections and additions to v2.0. One headline claim is weakened: the evidence against w₀wₐCDM (see below).

### Paper
- **DESI per-bin breakdown (§5.3).** The bins are now evaluated with DESI's released covariance, the same files Cobaya's DESI likelihood uses, so they add up to the Cobaya value (−1.03). v2.0 used the published Table IV errors and correlations, which are up to 6% smaller (most at z = 0.934); its bins added up to −1.17. New values: z = 0.706 −1.96 (was −2.04), Lyα +1.20 (was +1.19), small changes elsewhere.
- **DESI covariance in the compressed fits (§5.1).** The compressed analyses keep the Table IV values. The paper now says so and gives the effect of switching: Δχ² shifts by about 0.1, and the depth-vs-linear difference is unchanged.
- **Baseline settings stated (§5.1).** Σmν = 0.06 eV in one massive eigenstate, N_eff = 3.044, PPF dark-energy perturbations with c_s² = 1.
- **High-z safeguard (§4.3).** "Does not affect cosmological observables" is replaced by its measured effect: |ΔH/H| ≤ 3.6×10⁻⁴.
- **Minimizer scatter (§5.3, §5.5, Fig. 3).** One value throughout (≈ 0.3–0.7 in χ²). §5.3 now says that each depth-vs-linear margin (0.85–1.45) is only about twice that scatter.
- **w(0)** = −0.912 ± 0.033 (was ± 0.03), §5.4 and §7.3.
- **Union3 reference:** ApJ 986 (2025) 231.
- **Layout:** Table 1 no longer splits Axiom 1. Every table now has a caption and a number (v2.0 numbered only some).
- **Ωm of the same-data ΛCDM fits (§5.3, §5.4).** v2.0 quoted Ωm ≈ 0.302 for ΛCDM, taken from the v1 CAMB minima. The CLASS ΛCDM fits on the same data give 0.305–0.307, so the depth law shifts Ωm only slightly. The S8 paragraph now attributes the S8 difference mainly to σ8 (through ω_c).
- **New: constant w and thawing quintessence (§5.3, new table).** Both one-parameter models gain far less than the depth law: full Planck Δχ² = +0.6 to +1.5 (constant w) and +3.2 to +4.3 (thawing) with SNe, ≈ 0 without, against +7.2 to +12.5. Without SNe both standard fits stopped slightly above ΛCDM; evaluated at the ΛCDM best fit with w = −1 they reproduce the ΛCDM χ² exactly, so their gain is given as 0.00. §5.6 now prints the compressed w₀wₐCDM Δχ² behind "lower χ² in three of four combinations". Evidence: ln B (depth vs constant w) = +4.71 to +7.10, (depth vs thawing) = +2.87 to +3.20.
- **New: w₀wₐCDM evidence in a tighter prior box (§5.6).** With w₀ ∈ (−1.5, −0.5), wₐ ∈ (−2, 1), ln B (depth vs w₀wₐ) = +1.08 to +3.66, down from +3.34 to +5.73 in DESI's box. The abstract, the summary tables and §5.6 now say "weakly to moderately" instead of "moderately to strongly".
- **New: full parameter table of the depth-law MCMC (§5.4)** with shifts from the same-data ΛCDM best fit, and the a\* posterior reweighted to the flat-a\* prior of the evidence runs (a\* = 0.332 instead of 0.349; Ωm, H0, S8 move < 0.2σ).

### Code
- `vortex_bao_bins.py` reads DESI's released mean vector and covariance; `planck_runs/bao_bins_desdovekie.txt` is regenerated. Only the per-bin table changes.
- New: `vortex_one_param.py` (constant w and thawing in the compressed likelihood), `run_class_oneparam.sh` (8 full-Planck fits, started from the ΛCDM best fit, best of 4), `run_evidence_v21.sh` (12 evidence runs), `vortex_nested_check.py` (constant w and thawing at w = −1 reproduce ΛCDM), `vortex_mcmc_vtx_params.py` (parameter table and prior check).
- `vortex_planck_class.py` and `vortex_evidence.py` gain the models `wcdm`, `thaw` and (evidence only) `w0wa_tight`.
- `check_results.py` now has 286 checks: the w(0) error at the new precision, the DESI per-bin breakdown, the parameter table and prior check, and the one-parameter fits and evidence.

## v2.0 (November 2026)

### Paper
- **New primary result: the depth law.** w(z) = −1 + a\*²[1 − Ωₘ(1+z)³], from the quadratic partition (T/R_H)² = Ωₘ(1+z)³ applied at every epoch.
  - It removes v1's hand-inserted factor of 3.
  - The v1 linear law turns out to be its CPL projection over 0 < z < 2.5.
- **Full-Planck fits with a patched CLASS v3.4.2.** The depth law beats ΛCDM and the v1 linear law with DES-Dovekie, Pantheon+, Union3, and without SNe. CLASS reproduces the v1 CAMB linear-law fits to ±0.2 in χ².
- **Full-Planck MCMC of the depth law.** Six chains, 156,800 samples, all converged. The section includes a comparison with DESI DR2 Results IV.
- **Free-threshold test.** 1 + w = s[k − Ωₘ(1+z)³], with full-Planck profiles χ²(k) for three SN samples.
- **Bayesian evidence for the depth law.** The depth law is added to the v1 evidence runs.
- **Geometric audit.**
  - Trapping bounds are worked out for three readings of the depth coordinate.
  - The v1 proper-time infall clock is withdrawn: it is inconsistent with the depth law.
  - The no-go routes are collected in one section.

### Code
- New scripts:
  - `vortex_ratio_derivation.py`, `vortex_variant2_bounded_test.py`;
  - `vortex_planck_class.py`, `vortex_v2_final_tests.py`, `vortex_mcmc_class.py`, `vortex_mcmc_vtx_summary.py`;
  - `vortex_bao_bins.py`, `vortex_depth_geometry.py`, `vortex_desi_w0wa_corr.py`, `vortex_v2_figures.py`;
  - `standalone_depth_law.py`.
- **`check_results.py`:** recomputes 162 numbers printed in the paper from the logged outputs.
- **`class_patch/`:** the CLASS v3.4.2 patch, with a build script.
- **New runners:** `run_class_vtx.sh`, `run_class_vtxk.sh`, `run_v2_final_tests.sh`, `run_mcmc_vtx.sh`. `run_evidence_all.sh` now includes the depth law.
- **Logged outputs:** v2 full-Planck minima, k profiles, the six MCMC chains (gzipped), evidence for the depth law, and the text outputs of the compressed analyses.
- **Unchanged from v1:** the v1 scripts and logs.
- **Paper files:** the v1 paper moved to `paper/v1/`.

## v1.0 (15 November 2026)
- First release: the linear vortex law with the fixed ratio wₐ/(1+w₀) = −3/(1−Ωₘ).
- Full-Planck fits with CAMB, dynesty evidence and the SymPy geometry audits. Zenodo DOI 10.5281/zenodo.24246984.
