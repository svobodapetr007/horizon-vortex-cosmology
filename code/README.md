# Ancillary files: The 4D-to-3D Horizon Vortex Cosmology

These are the code, configuration files and logged results behind the numbers in the paper. Section numbers below refer to the paper.

## 1. Set up the environment

The results were produced with Python 3.14.4 and the pinned versions in `requirements.txt`.

```sh
python -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
```

## 2. Download the data

The supernova and chronometer data are not redistributed here. `fetch_data.sh` downloads them from the original public repositories, pinned to the exact commits used in the paper, and checks every file against `SHA256SUMS`:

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

The DESI DR2 BAO values and the Planck 2018 distance priors are written directly into the scripts.

The full-Planck runs (Section 5.8) also need the Planck 2018 likelihoods and the DESI and supernova likelihoods packaged for Cobaya. These are installed with Cobaya, not redistributed:

```sh
cobaya-install planck_2018_lowl.TT planck_2018_lowl.EE planck_2018_highl_plik.TTTEEE_lite_native \
  planck_2018_lensing.native bao.desi_dr2.desi_bao_all sn.pantheonplus sn.desdovekie sn.union3 \
  -p cobaya_packages
```

## 3. Run

Run every script from this directory, because they read the data folders through relative paths.

| Script | Paper section | What it does |
|---|---|---|
| `vortex_radiation.py` | 5.2 | Radiation-corrected fit: Pantheon+, DESI DR2 BAO and the Planck 2018 shift parameter R |
| `vortex_ratio_test.py` | 5.3 | Fixed ratio w_a/(1+w_0) = -3/tau_0 against free w0waCDM, and the comparison with DESI's published contours |
| `vortex_desy5.py` | 5.4 | Full DES-SN5YR and DES-Dovekie likelihoods |
| `vortex_metric_check.py` | 5.5 | SymPy audit of the 4D Berger-sphere metric, the trapping bound and the strict-bound refits |
| `vortex_5d_myers_perry.py` | 5.6 | SymPy vacuum check of the 5D equal-spin Myers-Perry metric, and the interior squashing |
| `vortex_full_tests.py` | 5.7 | Pantheon+ / DES-Dovekie / Union3, DESI DR2, Planck distance priors and chronometers |
| `vortex_mcmc.py` | 5.7 | emcee posteriors (32 walkers x 2,500 steps) |
| `vortex_planck_full.py <sn> <model>` | 5.8 | Full Planck 2018 likelihood with Cobaya + CAMB (BOBYQA minimizer) |
| `run_planck_all.sh` | 5.8 | All 12 full-Planck minimizations, plus the four w0waCDM restarts |
| `vortex_evidence.py <sn> <model>` | 5.9 | dynesty nested sampling (500 live points) |
| `run_evidence_all.sh` | 5.9 | All 16 evidence runs |
| `vortex_rescaled_torsion_test.py` | 5.10 | Rescaled observer position, and the axial-torsion fit |
| `vortex_su2_audit.py` | 5.10 | Maurer-Cartan derivation of the SU(2) triad-locked field strength, the null energy condition, and the z_cross vs z_eq check |
| `vortex_model.py`, `vortex_cmb_shift.py`, `vortex_joint_spin.py`, `vortex_unified.py`, `vortex_pantheon.py` | Appendix A | Early prototyping scripts. The spin, SMBH and 6-point SN E(z) arrays in them are hand-entered illustrative values, not measurements (see Appendix A). |

Arguments: `<sn>` is one of `pantheonplus`, `desdovekie`, `union3`, `none`. `<model>` is `lcdm`, `vortex` or `w0wa` for `vortex_planck_full.py`, and `lcdm`, `vortex`, `strict` or `w0wa` for `vortex_evidence.py`. For `vortex_planck_full.py <sn> w0wa <w0,wa>`, the optional third argument restarts the w0waCDM minimizer from a given point, taking the best of 4 runs. `run_planck_all.sh` lists the starting points that were used.

A full-Planck minimization took 12–25 minutes on one core (one CAMB thread). The 12 runs plus the 4 restarts in `run_planck_all.sh` finish in a few hours on 6 cores. Each evidence run needs about 200,000–300,000 likelihood calls.

Both run scripts call `python`. Set `PYTHON=/path/to/python` to use a different interpreter.

`vortex_pantheon.py` stores a parsed copy of the Pantheon+ covariance in `pantheon_data/pantheon_cov_cache.npz` the first time it runs.

## 4. Logged results

| Path | Contents |
|---|---|
| `planck_runs/*.minimize.input.yaml`, `*.minimize.updated.yaml` | The exact Cobaya configuration of each full-Planck run (Section 5.8) |
| `planck_runs/*.minimum.txt` | Best-fit parameters and chi^2 of each run, the values reported in Section 5.8. `*_w0wa_restart` are the restarted w0waCDM fits. |
| `evidence_runs/*.txt` | dynesty output for each evidence run, ending with the line `EVIDENCE <sn> <model> lnZ = ... +/- ...` (Section 5.9) |

MCMC chains and nested-sampling dead points were not saved. Re-running `vortex_mcmc.py` and `run_evidence_all.sh` regenerates them.

## 5. Notes

- The section references in the script comments match the paper's numbering.
- Small differences in the last digit can come from minimizer starting points and floating-point differences between platforms.
