# v3 analysis: code, configurations and logged results

This folder holds everything behind the v3 paper,
*A One-Parameter Bounded Phantom-Crossing Dark-Energy Law Confronted with Planck PR4, ACT DR6 Lensing, DESI DR2 and DES-Dovekie* (`paper/v3/`).

## Check the paper's numbers in seconds

No data download, no CLASS build and no likelihood runs are needed. From the repository root:

```sh
cd code/v3
pip install numpy
python vortex_check_v3.py
```

The script reads the final posterior samples of the four chains (`planck_runs/mcmc/*_final_samples.txt.gz`) and the evidence reports. It recomputes 92 numbers quoted in the paper and checks that each one appears in `paper/v3/the_4d_to_3d_horizon_vortex_cosmology_v3.tex`. The numbers are:
- the parameter table;
- derived quantities of the rational law (w₀, crossing redshift, ρ_DE peak, asymptotes, trapping probability);
- the χ² breakdown by likelihood;
- the Bayes factors;
- the prior-sensitivity table.

Expected output: `92 / 92 checks pass`.

## What is where

| Path | Contents |
|---|---|
| `vortex_check_v3.py` | the check above |
| `vortex_v3_figures.py` | all four paper figures (needs `matplotlib`, `getdist`) |
| `vortex_pr4act.py` | likelihood stack (Planck 2018 low-ℓ TT/EE, Planck PR4 CamSpec TTTEEE, ACT DR6 + Planck PR4 lensing, DESI DR2, DES-Dovekie) and model definitions |
| `vortex_pr4act_mcmc.py` | chain driver: `python vortex_pr4act_mcmc.py <lcdm\|w0wa\|ratppf\|ratbraid> <chain 1-4>` |
| `vortex_hiclass_cobaya.py` | Cobaya bridge to the modified `hi_class` (braided model, dynamic braiding c = β c_min) |
| `vortex_planck_class.py` | shared Cobaya helpers (identical to `code/vortex_planck_class.py`) |
| `vortex_mcmc_final.py`, `vortex_mcmc_rfloor.py`, `vortex_mcmc_status.py` | convergence analysis, the perfect-mixing R−1 floor, progress monitor |
| `vortex_mcmc_watchdog.sh` | restarts a chain that dies (resumes from its own samples) |
| `vortex_mcmc_replay.py` | replay validation: recomputes thinned samples in fresh processes |
| `vortex_knn_evidence.py`, `vortex_knn_synthetic.py` | evidence estimators (Gaussian, half-split corrected; k-NN of Heavens et al. 2017) and their synthetic test |
| `vortex_hiclass_offset_lcdm.py` | hi_class − CLASS χ² offset at ΛCDM points |
| `vortex_beta_scan.py`, `vortex_isw_posterior.py`, `vortex_isw_tg_posterior.py` | braiding-strength scan (lensing) and galaxy-ISW amplitudes |
| `vortex_lcdm_covmat.py`, `vortex_w0wa_covmat.py` | starting proposal covariances |
| `planck_runs/mcmc/` | Cobaya input and updated configs of all 16 chains, covariance matrices, final posterior samples (gzipped), and every analysis report (convergence, evidence, replay, offset, β scan, ISW) |
| `planck_runs/pr4act/` | minimizer runs used as chain starting points |
| `patches/` | the C changes to CLASS v3.4.2 and hi_class, as unified diffs (see `patches/README.md`) |
| `RESEARCH_LOG.md` | dated research log: every test, including negative results and corrections |
| `SHA256SUMS` | checksums of every file in this folder |

## Raw chains and modified source trees (release assets)

To keep the git tree small, these are attached to the GitHub **v3.0 Release** and the Zenodo v3 record, not committed:

| File | Contents |
|---|---|
| `chains_v3.tar.gz` | the 16 raw Cobaya chains (4 models × 4 chains) with their updated configs |
| `class_v3.4.2_vtx_v3_source.tar.gz` | CLASS v3.4.2 with `patches/class_v3.4.2_vtx_v3.patch` applied |
| `hiclass_depth_source.tar.gz` | hi_class (upstream commit in `patches/HICLASS_UPSTREAM_COMMIT`) with `patches/hiclass_depth.patch` applied |

Extract `chains_v3.tar.gz` at the repository root. It unpacks into `code/v3/planck_runs/mcmc/`. Then
`python vortex_mcmc_final.py <model>` regenerates the final samples, covariance and report from the raw chains.

## Reproduce from scratch

1. Build the modified CLASS (`vtx_form = 1`) and hi_class (`expansion_model = depth`, `depth_form_smg = 1`) from the source tarballs or by applying the patches. Install their Python wrappers.
2. Install the likelihoods with Cobaya (`cobaya-install`): Planck 2018 low-ℓ, `planck_NPIPE_highl_CamSpec`, `act_dr6_lenslike`, DESI DR2 BAO and DES-Dovekie.
3. Run four chains per model with `vortex_pr4act_mcmc.py`. On an 8-core laptop this took 3.7–7.3 days per model; the stopping rule is described in the paper (§3.3).

Versions used: see `requirements.txt`.
