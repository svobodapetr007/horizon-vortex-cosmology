# The 4D-to-3D Horizon Vortex Cosmology

**A Phenomenological and Geometric Investigation of Emergent Time, Dynamical Dark Energy, and Chiral Horizon Topology**

Petr Svoboda (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24246984.svg)](https://doi.org/10.5281/zenodo.24246984)

This repository contains the paper and all the code needed to reproduce its results. The archived version is on Zenodo: https://doi.org/10.5281/zenodo.24246984

## Summary

The paper tests a one-parameter dynamical dark-energy law motivated by the hypothesis that our universe lies inside the event horizon of a rotating black hole in four spatial dimensions:

w(z) = −1 + τ₀a*² − 3a*² z/(1+z), with τ₀ = 1 − Ωₘ

This law is exactly of CPL form and predicts a fixed ratio wₐ/(1+w₀) = −3/(1−Ωₘ) ≈ −4.4.

**Main results:**
- **Planck 2018 (plik-lite) + DESI DR2 BAO + supernovae, fitted with Cobaya + CAMB:** the model improves on ΛCDM by
  - Δχ² = +9.71 (3.1σ) with Pantheon+
  - Δχ² = +11.52 (3.4σ) with DES-Dovekie
  - Δχ² = +10.38 (3.2σ) with Union3
  - Δχ² = +6.01 (2.5σ) without supernovae
- **Bayesian evidence** (dynesty, with compressed Planck priors):
  - weakly favoured over ΛCDM: ln B = +1.84 to +2.38
  - moderately to strongly favoured over w₀wₐCDM: ln B = +2.75 to +5.46. This depends on the standard wide (w₀, wₐ) priors.
- **Symbolic geometry audit (SymPy):**
  - Metric frame-dragging (Berger sphere, 5D Myers-Perry) squashes the 3-sphere far beyond CMB isotropy limits.
  - An SU(2) field locked to the S³ triad is exactly isotropic.
  - A ghost-free action producing the law remains an open problem.

See the paper for full details, caveats and open problems.

## Contents

| Path | Contents |
|---|---|
| [`paper/`](paper/) | The paper as a PDF and its LaTeX source |
| [`code/`](code/) | Analysis scripts, Cobaya configurations, logged minimizer and evidence outputs, pinned requirements, and a data-download script with checksums |
| [`code/README.md`](code/README.md) | How to set up, download the data and reproduce each section of the paper |

## Reproducing the results

```sh
cd code
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
sh fetch_data.sh                 # public SN and chronometer data, pinned and checksummed
python vortex_radiation.py       # Section 5.2 (takes minutes)
```

The full-Planck runs also need the Cobaya likelihood packages. See [`code/README.md`](code/README.md).

## Citation

If you use this work, please cite the Zenodo record:

> Svoboda, P. (2026). *The 4D-to-3D Horizon Vortex Cosmology: A Phenomenological and Geometric Investigation of Emergent Time, Dynamical Dark Energy, and Chiral Horizon Topology*. Zenodo. https://doi.org/10.5281/zenodo.24246984

GitHub also offers a "Cite this repository" button, generated from [`CITATION.cff`](CITATION.cff).

## Licence

- **Code** (`code/`): MIT License, see [`LICENSE`](LICENSE).
- **Paper** (`paper/`): CC BY 4.0.
