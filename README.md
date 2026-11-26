# The 4D-to-3D Horizon Vortex Cosmology

**Version 2: A One-Parameter Depth Law for Dynamical Dark Energy, Full-Planck Verification, and Constraints on the Geometric Interpretation**

Petr Svoboda (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24246983.svg)](https://doi.org/10.5281/zenodo.24246983)

This repository holds the paper, every script behind its numbers, the logged fit outputs and MCMC chains, and a one-command check that recomputes the paper's headline numbers from those logs.

- **Paper:** [`paper/`](paper/) (v2 LaTeX source, PDF and figures; v1 in [`paper/v1/`](paper/v1/))
- **Code and logged results:** [`code/`](code/), documented in [`code/README.md`](code/README.md)
- **What changed since v1:** [`CHANGELOG.md`](CHANGELOG.md)

## The claim in one paragraph

Applying the quadratic partition (T/R_H)² = Ωₘ(1+z)³ of the model's horizon-depth coordinate at every epoch gives a one-parameter dark-energy equation of state, the **depth law**

> w(z) = −1 + a\*² [1 − Ωₘ(1+z)³]

It crosses w = −1 exactly where Ωₘ(1+z)³ = 1 (z ≈ 0.48), integrates in closed form, and switches itself off at z ≳ 3. The v1 linear law, w₀wₐ with the fixed ratio wₐ/(1+w₀) = −3/(1−Ωₘ), turns out to be the CPL projection of the depth law over 0 < z < 2.5. In full Planck 2018 + DESI DR2 fits, with a modified CLASS, the depth law improves on ΛCDM with every supernova sample and without supernovae. The geometric picture that motivates it is **not derived from first principles**: the paper documents the no-go results for the metric and field realisations it tried. It is presented as an open, falsifiable phenomenological proposal.

## Main results

Full Planck 2018 (plik-lite TTTEEE, low-ℓ TT/EE, lensing) + DESI DR2 BAO + SNe Ia, Cobaya with a patched CLASS v3.4.2:

Δχ² against ΛCDM; every model has one parameter beyond ΛCDM:

| Data | depth law | v1 linear law | constant w | thawing | best-fit a\*² (depth) |
|---|---|---|---|---|---|
| + DES-Dovekie | **+12.47** | +11.62 | +1.46 | +4.35 | 0.114 |
| + Pantheon+ | **+10.83** | +9.51 | +1.19 | +3.20 | 0.115 |
| + Union3 | **+11.75** | +10.30 | +0.63 | +4.01 | 0.115 |
| no SNe (Planck + DESI) | **+7.18** | +5.81 | ≈ 0 | ≈ 0 | 0.119 |

Thawing is calibrated thawing quintessence, wₐ = −1.58(1 + w₀) with w₀ ≥ −1.

- **MCMC (Planck + DESI DR2 + DES-Dovekie):** six chains, 156,800 samples, every chain past R−1 < 0.02.
  - a\* = 0.349 [0.280, 0.418]; Ωₘ = 0.3088 ± 0.0042; H₀ = 68.05 ± 0.31; S₈ = 0.832 ± 0.009.
  - Crossing at z = 0.480 [0.473, 0.486].
  - Projected CPL: w₀ = −0.83 ± 0.06, wₐ = −0.71 ± 0.23. This sits inside the 68% contour of DESI DR2 Results IV.
- **Free threshold:** in 1 + w = s[k − Ωₘ(1+z)³], k = 1 is allowed by all samples, at 1.1σ (Dovekie), 1.0σ (Pantheon+) and 1.8σ (Union3). All three lean towards k ≈ 1.3–1.45. Whether k = 1 holds is a test for DESI DR3 and Euclid.
- **Bayesian evidence** (compressed likelihood, dynesty):
  - depth law vs ΛCDM: ln B = +1.28 to +2.79;
  - depth law vs constant w: ln B = +4.71 to +7.10; vs thawing: +2.87 to +3.20;
  - depth law vs w₀wₐCDM: ln B = +1.08 to +3.66 in a tight prior box (w₀ ∈ (−1.5, −0.5), wₐ ∈ (−2, 1)), +3.34 to +5.73 in DESI's wider box;
  - depth law vs v1 linear law: |ln B| < 1, statistically tied.

<p align="center">
  <img src="paper/figures/fig_wz.png" width="80%" alt="w(z) of the depth law (MCMC 68% band), the v1 linear law and the DESI DR2 Results IV w0wa band"><br>
  <img src="paper/figures/fig_kprofile.png" width="48%" alt="Full-Planck profile chi2(k) for three supernova samples">
  <img src="paper/figures/fig_astar.png" width="48%" alt="MCMC posterior of a* with the trapping bounds">
</p>

## Check the numbers in one minute

No data download, no CLASS build and no likelihood runs are needed. The script reads the logged outputs in `code/` and compares 286 numbers with the values printed in the paper:

```sh
git clone https://github.com/svobodapetr007/horizon-vortex-cosmology.git
cd horizon-vortex-cosmology/code
pip install numpy scipy sympy
python check_results.py          # about a minute; --quick skips the MCMC part
```

It covers:
- the depth-law algebra and trapping bounds;
- every full-Planck Δχ², including constant w and thawing, and the v1 CAMB cross-check;
- the three k profiles;
- the 28 evidence ratios;
- the MCMC posterior, its derived predictions, the full parameter table and the prior check, recomputed from the six chains;
- the DESI contour distance;
- the compressed-fit tables;
- the DESI per-bin breakdown.

## Reproduce from scratch

| Level | What it reproduces | Needs | Time |
|---|---|---|---|
| 0 | All headline numbers from the logged outputs (`check_results.py`) | numpy, scipy, sympy | 1 min |
| 1 | Depth law vs linear law vs ΛCDM on Pantheon+ + DESI DR2 + R_CMB (`standalone_depth_law.py`, printed in the paper) | numpy, scipy; downloads Pantheon+ | seconds |
| 2 | Compressed fits, Variant 2, free-k, w₀wₐ correlation (§5.2, §5.4) | `requirements.txt`, `fetch_data.sh` | minutes |
| 3 | Full-Planck minimizations and k profiles (§5.3, §5.5) | patched CLASS (`class_patch/`), Cobaya likelihoods | 1–2 days on 4–6 cores |
| 4 | Nested-sampling evidence (§5.6) | as level 2 | hours (32 runs, 2 in parallel) |
| 5 | Full-Planck MCMC (§5.4) | as level 3 | ~6 days on 6 cores |

Step-by-step instructions, and a table mapping every paper section to its script and output file, are in [`code/README.md`](code/README.md).

## Repository layout

```
paper/                  v2 LaTeX source and PDF, figures/ (PDF + PNG), v1/ (archived v1 paper)
code/
  check_results.py      recomputes the paper's numbers from the logged outputs (start here)
  standalone_depth_law.py
  vortex_*.py           analysis scripts (flat layout; they import each other)
  run_*.sh              runners for the full-Planck fits, profiles, MCMC and evidence
  class_patch/          patch adding the depth-law fluid to CLASS v3.4.2, and a build script
  planck_runs/          logged Cobaya inputs and minima: v1 CAMB (top level), v2 CLASS (class/, class_v2/),
                        MCMC chains (mcmc_vtx/, gzipped), and text outputs of the compressed analyses
  evidence_runs/        dynesty results, one line per (data, model)
  fetch_data.sh, SHA256SUMS   pinned, checksummed download of the public SN and chronometer data
```

## Citation

Please cite the Zenodo record. The DOI below always opens the latest version, and the record page lists all earlier versions.

> Svoboda, P. (2026). *The 4D-to-3D Horizon Vortex Cosmology* (Version 2.1). Zenodo. https://doi.org/10.5281/zenodo.24246983

GitHub's "Cite this repository" button uses [`CITATION.cff`](CITATION.cff).

## Licence

- **Code** (`code/`): MIT License, see [`LICENSE`](LICENSE).
- **Paper and figures** (`paper/`): CC BY 4.0.
- **CLASS:** the patch in `code/class_patch/` modifies CLASS, which is distributed under its own licence (https://github.com/lesgourg/class_public).
