> **v3 (December 2026):** the code, configs and logged results of the v3 paper are in [`v3/`](v3/), documented in [`v3/README.md`](v3/README.md). This file describes v1/v2.

# Code and logged results

Everything behind the numbers in paper v2. Section numbers refer to the v2 paper unless marked "v1".
Run every command from this directory (`code/`): the scripts use relative paths and import each other.

**Quickest check:** `python check_results.py` (about a minute, needs only numpy, scipy and sympy). It recomputes
286 numbers printed in the paper from the logged outputs below and reports PASS or FAIL for each.

## 1. Environment

Results were produced with Python 3.14.4 and the pinned versions in `requirements.txt`.

```sh
python -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
```

## 2. Data

The supernova and chronometer data are not redistributed. `fetch_data.sh` downloads them from the original public
repositories, pinned to the exact commits used, and checks every file against `SHA256SUMS`:

```sh
sh fetch_data.sh
```

| Folder | Data | Source (pinned commit) |
|---|---|---|
| `pantheon_data/` | Pantheon+ (1,580 Hubble-flow SNe, stat+sys covariance) | github.com/PantheonPlusSH0ES/DataRelease @ `7fc6805` |
| `des_data/original/` | DES-SN5YR original release (1,829 SNe) | github.com/des-science/DES-SN5YR @ `e3493cb` |
| `des_data/dovekie/` | DES-Dovekie recalibration (1,820 SNe; the `.npz` holds the inverse covariance) | github.com/des-science/DES-SN5YR @ `c9a4fca` |
| `union3_data/` | Union3 (22 binned distance moduli) | github.com/CobayaSampler/sn_data @ `261e356` |
| `cc_data/` | Cosmic chronometers and the Moresco et al. (2020) covariance components | gitlab.com/mmoresco/CCcovariance @ `8814133` |

DESI DR2 BAO values and the Planck 2018 distance priors are written into the scripts.

The full-Planck runs also need the Planck 2018, DESI DR2 and SN likelihoods packaged for Cobaya:

```sh
cobaya-install planck_2018_lowl.TT planck_2018_lowl.EE planck_2018_highl_plik.TTTEEE_lite_native \
  planck_2018_lensing.native bao.desi_dr2.desi_bao_all sn.pantheonplus sn.desdovekie sn.union3 \
  -p cobaya_packages
```

## 3. Patched CLASS (full-Planck runs of v2)

The depth law enters CLASS v3.4.2 as a dark-energy fluid, `fluid_equation_of_state = VTX`, with parameters
`vtx_s` (= a\*²) and `vtx_k` (the crossing threshold k, default 1). Perturbations use the PPF framework.

```sh
sh class_patch/build_class.sh     # clones CLASS v3.4.2, applies the patch, builds, pip-installs classy
```

See [`class_patch/README.md`](class_patch/README.md) for what the patch changes and how it was validated.

## 4. Paper section → script → logged output

### Paper v2

| § | Result | Script (runner) | Logged output |
|---|---|---|---|
| 4.3 | Depth law, CPL projection, ratio derivation | `vortex_ratio_derivation.py` | `planck_runs/ratio_derivation.txt` |
| 5.2 | Compressed fits: depth law, linear law, w₀wₐ, Variant 2 | `vortex_variant2_bounded_test.py` | `planck_runs/variant2_bounded.txt` |
| 5.2, 8.2 | Standalone depth law vs linear law vs ΛCDM (printed in the paper) | `standalone_depth_law.py` | expected output in its docstring |
| 5.3 | Full-Planck fits: ΛCDM, linear law, depth law, per SN sample | `vortex_planck_class.py` (`run_class_vtx.sh`) | `planck_runs/class/<sn>_{lcdm,vortex,vtx}.*` |
| 5.3 | No SNe, linear law without SNe, depth law + Ω_k | `vortex_v2_final_tests.py` (`run_v2_final_tests.sh`) | `planck_runs/class_v2/none_*`, `desdovekie_vtx_omk.*` |
| 5.3 | Constant w and thawing quintessence: compressed fits | `vortex_one_param.py` | `planck_runs/one_param_compressed.txt` |
| 5.3 | Constant w and thawing quintessence: full-Planck fits | `vortex_planck_class.py` (`run_class_oneparam.sh`) | `planck_runs/class/<sn>_{wcdm,thaw}.*` |
| 5.3 | Both models reproduce ΛCDM at w = −1 (nested check) | `vortex_nested_check.py none desdovekie` | `planck_runs/class/nested_check.txt` |
| 5.3 | Per-likelihood and per-DESI-bin χ² breakdown | `vortex_bao_bins.py` | `planck_runs/bao_bins_desdovekie.txt` |
| 5.3 | v1 CAMB cross-check | `vortex_planck_full.py` (`run_planck_all.sh`) | `planck_runs/<sn>_{lcdm,vortex,w0wa}.*` |
| 5.4 | Full-Planck MCMC of the depth law (6 chains) | `vortex_mcmc_class.py` (`run_mcmc_vtx.sh`) | `planck_runs/mcmc_vtx/` |
| 5.4 | Posterior summary and derived predictions | `vortex_mcmc_vtx_summary.py` | `planck_runs/mcmc_vtx/summary.txt` |
| 5.4 | Full parameter table, a\* correlations, prior reweighting | `vortex_mcmc_vtx_params.py` | `planck_runs/mcmc_vtx/params_and_prior.txt` |
| 5.4 | w₀–wₐ correlation for the DESI DR2 Results IV comparison | `vortex_desi_w0wa_corr.py` | `planck_runs/desi_w0wa_corr.txt` |
| 5.5 | Free-k fits (single runs) | `vortex_planck_class.py` (`run_class_vtxk.sh`) | `planck_runs/class/<sn>_vtxk.*` |
| 5.5 | Profiles χ²(k), 8 values of k × 3 SN samples | `vortex_v2_final_tests.py` (`run_v2_final_tests.sh`) | `planck_runs/class_v2/<sn>_vtxk_k*.*` |
| 5.6 | Bayesian evidence (8 models × 4 data combinations) | `vortex_evidence.py` (`run_evidence_all.sh`, `run_evidence_v21.sh`) | `evidence_runs/<sn>_<model>.txt` |
| 6.1 | Trapping bounds of the three depth readings, 5D Myers-Perry check, compressed free-k | `vortex_depth_geometry.py` | `planck_runs/depth_geometry.txt` |
| 6.1 | Infall-clock consistency test | `vortex_v2_final_tests.py --test infall` | `planck_runs/class_v2/infall.txt` |
| 6.2 | SymPy audits of the 4D Berger-sphere and 5D Myers-Perry interiors | `vortex_metric_check.py`, `vortex_5d_myers_perry.py` | printed |
| 6.3 | Rescaled observer, axial torsion, SU(2) condensate | `vortex_rescaled_torsion_test.py`, `vortex_su2_audit.py` | printed |
| Figs. 1–3 | w(z), k profiles, a\* posterior | `vortex_v2_figures.py` | `../paper/figures/` |
| all | Check every headline number against the logs | `check_results.py` | printed |

`<sn>` is one of `desdovekie`, `pantheonplus`, `union3`, `none`. Model names in file names:

| Name | Model |
|---|---|
| `lcdm` | ΛCDM |
| `vortex` | v1 linear law, w₀ = −1 + (1−Ωₘ)a\*², wₐ = −3a\*² |
| `vtx` | v2 depth law |
| `vtxk` | depth law with free threshold k |
| `depth` | depth law, used in the evidence runs |
| `strict` | v1 law with a\* inside the linear-reading trapping bound |
| `w0wa` | w₀wₐCDM, DESI prior box |
| `w0wa_tight` | w₀wₐCDM, w₀ ∈ (−1.5, −0.5), wₐ ∈ (−2, 1) (evidence only) |
| `wcdm` | constant w |
| `thaw` | thawing quintessence, wₐ = −1.58(1 + w₀), w₀ ≥ −1 |

### Scripts kept from v1

`vortex_radiation.py` (v1 §5.2), `vortex_ratio_test.py` (v1 §5.3), `vortex_desy5.py` (v1 §5.4),
`vortex_full_tests.py` (the compressed likelihood used by most v2 scripts, v1 §5.7), `vortex_mcmc.py` (v1 §5.7),
and the prototyping scripts `vortex_model.py`, `vortex_cmb_shift.py`, `vortex_joint_spin.py`, `vortex_unified.py` and
`vortex_pantheon.py` (Appendix A; their spin, SMBH and 6-point SN arrays are illustrative, not measurements).
These files are unchanged from the v1 release, so the section numbers in their comments refer to the v1 paper.

## 5. Running times (one core per job unless noted)

| Run | Time |
|---|---|
| `check_results.py` | ~1 min |
| `standalone_depth_law.py`, compressed fits | seconds to minutes |
| One full-Planck minimization with CLASS | 0.5–6 h (BOBYQA, best of 2; profile points ~40 min, the free-a\* depth-law fits ~5.5 h on a loaded machine) |
| `run_class_vtx.sh` + `run_class_vtxk.sh` + `run_v2_final_tests.sh` (12 + 27 fits) | 1–2 days on 4–6 cores |
| `run_mcmc_vtx.sh` | ~6 days on 6 cores (each chain stops itself at R−1 < 0.02 and can be resumed) |
| `run_evidence_all.sh` | 200,000–300,000 likelihood calls per run; hours in total |
| `run_class_oneparam.sh` | ~1 h per fit (8 fits, best of 4 from the ΛCDM best fit) |

Both kinds of runner call `python`; set `PYTHON=/path/to/python` to use another interpreter, and `JOBS=n` to change
the parallelism of the CLASS runners.

## 6. Logged results

| Path | Contents |
|---|---|
| `planck_runs/class/*.minimize.{input,updated}.yaml` | exact Cobaya configuration of each v2 full-Planck fit |
| `planck_runs/class/*.minimum.txt`, `planck_runs/class_v2/*.minimum.txt` | best-fit parameters and χ² of each fit |
| `planck_runs/mcmc_vtx/desdovekie_vtx_c[1-6].1.txt.gz` | the six MCMC chains (Cobaya format, gzipped; first column = weight) |
| `planck_runs/mcmc_vtx/*.{input,updated}.yaml`, `*.covmat`, `*.progress` | chain configuration, proposal covariance and convergence history |
| `planck_runs/*.minimum.txt`, `*.yaml` (top level) | v1 CAMB fits (cross-check in §5.3) |
| `evidence_runs/*.txt` | one line per run: `EVIDENCE <sn> <model> lnZ = ... +/- ...` |
| `planck_runs/*.txt` | text outputs of the compressed analyses (see the table in Section 4) |

Nested-sampling dead points were not saved; `run_evidence_all.sh` and `run_evidence_v21.sh` regenerate them.

## 7. Notes

- **Minimizer noise.** BOBYQA minima of the full-Planck likelihood scatter by ≈ 0.3–0.7 in χ² between restarts. Along
  the flat k direction, a single unconstrained free-k run stops early, which is why the reported free-k minima come
  from the fixed-k profiles.
- **High-z safeguard.** In CLASS the fluid uses w = −1 + 3 tanh(x/3) with x = a\*²[1 − Ωₘ(1+z)³]. This equals the depth
  law wherever dark energy matters and caps 1 + w at −3 above z ≈ 2 (paper §4.3).
- **Two classy builds.** The fits were run with two builds of the same patched source. The `vtx` fits and MCMC used a
  build made before `vtx_k` was added, which is identical to k = 1. The `vtxk` fits and profiles used the later build.
  `class_patch/` contains the final source, which reproduces both.
- **DESI DR2 covariance.** The compressed scripts use the published Table IV errors and correlations (written into
  the scripts, e.g. `vortex_pantheon.py` and `standalone_depth_law.py`). The full-Planck runs and `vortex_bao_bins.py` use DESI's
  released covariance, as packaged for Cobaya, whose errors are up to 6% larger. Switching the compressed fits to
  the released covariance shifts their Δχ² by about 0.1.
- **Floating point.** The last digit can differ across platforms and minimizer starting points.
