# A One-Parameter Bounded Phantom-Crossing Dark-Energy Law

**Confronted with Planck PR4, ACT DR6 Lensing, DESI DR2 and DES-Dovekie**
*The 4D-to-3D Horizon Vortex Cosmology, Version 3*

Petr Svoboda (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24246983.svg)](https://doi.org/10.5281/zenodo.24246983)

This repository holds the paper, every script behind its numbers, the logged results, and a one-command check that recomputes the quoted numbers from the final chains.

- **Paper:** [`paper/v3/`](paper/v3/) (LaTeX source, PDF, figures). Earlier versions: [`paper/`](paper/) (v2) and [`paper/v1/`](paper/v1/).
- **v3 code and logged results:** [`code/v3/`](code/v3/), documented in [`code/v3/README.md`](code/v3/README.md).
- **Raw chains and modified CLASS / hi_class source trees:** attached to the [v3.0 release](https://github.com/svobodapetr007/horizon-vortex-cosmology/releases/tag/v3.0) and the Zenodo record.
- **What changed:** [`CHANGELOG.md`](CHANGELOG.md).

## The claim in one paragraph

The law is w(z) = −1 + 2a\*² [1 − Ωₘ(1+z)³] / [1 + Ωₘ(1+z)³]. It has one parameter, a\*², whose prior range [0, 1/4] is fixed by horizon existence in the equal-spin 5D Myers–Perry geometry that motivates it.
- It crosses w = −1 where Ωₘ(1+z)³ = 1, so the crossing redshift is fixed by Ωₘ alone.
- It stays between −1 − 2a\*² and −1 + 2a\*² at all times.
- It is the bounded completion of the v2 depth law.

On the same likelihood stack (Planck 2018 low-ℓ, Planck PR4 CamSpec, ACT DR6 + PR4 lensing, DESI DR2, DES-Dovekie), it fits as well as w₀wₐCDM with one parameter fewer, and the Bayesian evidence prefers it strongly over both ΛCDM and w₀wₐCDM. The geometric picture is **motivation, not derivation**. The rational form was chosen after the v2 analysis, and the paper discusses what that means for the evidence.

## Main results

Four MCMC analyses on the identical likelihood stack. Each is converged to its inter-chain noise floor and replay-validated with 200 recomputed samples.

| Model | extra params | mean Δ(χ² + calibration prior) vs ΛCDM | ln B vs ΛCDM | ln B vs w₀wₐCDM |
|---|---|---|---|---|
| w₀wₐCDM (DESI prior box) | 2 | −11.63 | +0.36 (−0.5/+0.3) | 0 |
| rational law, PPF | 1 | −12.08 | **+5.54** (−0.23/+0.27) | **+5.18** |
| rational law, kinetic braiding (β = 1.5) | 1 | −15.65 | +7.34 (−0.08/+0.15) | +6.97 |

- **Rational law (PPF):** a\*² = 0.151 ± 0.042, H₀ = 67.05 ± 0.38, Ωₘ = 0.3151 ± 0.0047, S₈ = 0.825 ± 0.008.
- **Crossing:** z_c = 0.470 ± 0.007, against 0.36 (+0.08/−0.06) for w₀wₐCDM.
- **Prior sensitivity:** under the least favourable standard priors, ln B over w₀wₐCDM is +3.8 (moderate). Against ΛCDM it stays above 5 for every choice.
- **Braided model:** its gain is spread over low-ℓ TT and EE, CamSpec and lensing. unWISE galaxy-ISW mildly disfavours it relative to ΛCDM (an external, approximate cost of Δ ln B ≈ −1.1 at β = 1.5).
- **Hubble tension:** the dynamical models lower H₀ by 0.7–1.0 km/s/Mpc, so they do not ease it.

<p align="center">
  <img src="paper/v3/figures_v3/fig_wz.png" width="62%" alt="w(z) bands of the rational law and w0waCDM with their crossing redshifts"><br>
  <img src="paper/v3/figures_v3/fig_contours.png" width="62%" alt="H0, Omega_m, S8, tau contours for the four models">
</p>

## Check the numbers in seconds

```sh
git clone https://github.com/svobodapetr007/horizon-vortex-cosmology.git
cd horizon-vortex-cosmology/code/v3
pip install numpy
python vortex_check_v3.py        # expected: 92 / 92 checks pass
```

It recomputes 92 numbers quoted in the paper from the final posterior samples and evidence reports in `code/v3/planck_runs/mcmc/`. It then checks each against the LaTeX source. The v2 checker (286 checks of the v2 paper) is still at `code/check_results.py`.

## Repository layout

```
paper/v3/        v3 LaTeX source, PDF and figures_v3/ (PDF + PNG)
paper/           v2 source, PDF and figures/; v1/ (archived v1 paper)
code/v3/         v3 scripts, Cobaya configs, covariance matrices, final samples (gzipped), reports,
                 C patches for CLASS and hi_class, research log (see code/v3/README.md)
code/            v1/v2 scripts and logged outputs (see code/README.md)
```

## Citation

Please cite the Zenodo record. The DOI below always opens the latest version, and the record page lists all earlier versions.

> Svoboda, P. (2026). *A One-Parameter Bounded Phantom-Crossing Dark-Energy Law Confronted with Planck PR4, ACT DR6 Lensing, DESI DR2 and DES-Dovekie* (The 4D-to-3D Horizon Vortex Cosmology, Version 3.0). Zenodo. https://doi.org/10.5281/zenodo.24246983

GitHub's "Cite this repository" button uses [`CITATION.cff`](CITATION.cff).

## Licence

- **Code** (`code/`): MIT License, see [`LICENSE`](LICENSE).
- **Paper and figures** (`paper/`): CC BY 4.0.
- **CLASS and hi_class:** the patches in `code/class_patch/` and `code/v3/patches/` modify codes that are distributed under their own licences (https://github.com/lesgourg/class_public, https://github.com/emiliobellini/hi_class_public).
