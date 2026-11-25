# Changelog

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
