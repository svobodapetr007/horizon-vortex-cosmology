# Paper 2: scripts, results and LaTeX source

**A Bounded One-Parameter Phantom-Crossing Law Against the 2026 Data: Lyman-α Full Shape, DES Year 6 Lensing, Neutrino Mass and Ground-Based CMB**, Petr Svoboda, 29 December 2026.

- Paper: [`paper2.pdf`](paper2.pdf), source `paper2.tex`, figures in `figures/`.
- The v3.0 paper, chains and modified CLASS / hi_class codes are in the rest of this repository and on Zenodo at [10.5281/zenodo.25750702](https://doi.org/10.5281/zenodo.25750702) (all versions: [10.5281/zenodo.24246983](https://doi.org/10.5281/zenodo.24246983)).
- The frozen DESI DR3 predictions are in [`../preregistration/`](../preregistration/).

## Quick check (about a minute, needs numpy, scipy and matplotlib)

```bash
cd paper2
python unpack_samples.py     # unpacks the posterior samples, once
python check_numbers.py      # expected: 183 of 183 checks passed
python make_figures.py       # redraws the six figures in figures/
```

`check_numbers.py` compares numbers in the text with the reports in `planck_runs/` and recomputes the main evidences from the posterior samples.

## Scripts

| Script | What it does | Needs more than this folder |
|---|---|---|
| `vortex_lya_fs.py` | DESI DR2 Lyman-α full shape | no |
| `vortex_des_y6_run.py` | lensing predictions for DES Y6 | patched CLASS and hi_class |
| `vortex_des_y6_score.py`, `vortex_des_y6_checks.py`, `vortex_kids_check.py` | scoring against DES Y6, KiDS-Legacy, HSC | no |
| `vortex_stack_sn_lya_des.py` | combined evidences of Table 1 | no |
| `vortex_cmbspa_preview.py`, `vortex_cmbspa_calib.py` | compressed CMB-SPA test | supernova data |
| `vortex_beta_final.py`, `vortex_beta_stratified.py` | braiding strength | the `beta_post_*` runs (not included) |
| `vortex_isw_unwise_measured.py` | galaxy-ISW with unWISE | patched codes; unWISE redshift files from the ACT DR6 × unWISE archive |
| `vortex_suspiciousness.py`, `vortex_one_param_benchmark.py`, `vortex_crossing_rivals.py` | §3 and Tables 2 and 3 | supernova data |
| `vortex_sn_swap.py`, `vortex_mnu_evidence.py` | supernova swaps; neutrino-mass evidence | supernova data; raw chains |

The other `vortex_*.py` files are helper modules used by these scripts. The supernova data come from `../code/fetch_data.sh`, and the patched codes from `../code/v3/patches/`. The logged output of every script is in `planck_runs/`, so each number can be traced without rerunning the heavy steps.
These scripts were written in a flat working folder. In this copy only the file paths were changed.

## Licence

Code: MIT. Paper and figures: CC BY 4.0.
