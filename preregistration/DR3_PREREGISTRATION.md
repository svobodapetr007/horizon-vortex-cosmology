# Predictions of the rational dark-energy law for DESI DR3 and Euclid

**Status: Published and frozen, 28 December 2026.** The public timestamp is the date of the GitHub commit that added this file.

Petr Svoboda. Law from *The 4D-to-3D Horizon Vortex Cosmology*, v3.0:

w(z) = −1 + 2a\*² (1 − u)/(1 + u), with u = Ω_m(1+z)³ and one parameter, a\*² ∈ [0, 1/4].

## 1. Frozen baseline

- **Source:** the v3.0 posteriors, git tag `v3.0`, commit `9632f30`. Files: `code/v3/planck_runs/mcmc/{ratppf,w0wa,lcdm}_final_samples.txt.gz`, with SHA-256 values in `code/v3/SHA256SUMS`.
- **Data in those posteriors:** Planck 2018 low-ℓ TT and EE, Planck PR4 CamSpec, ACT DR6 + Planck PR4 lensing, DESI DR2 BAO, DES-Dovekie.
- **Neutrinos:** one massive state of 0.06 eV, N_ur = 2.0328, N_eff = 3.046. Three equal states of 0.02 eV would move every distance below by less than 0.1 DESI DR2 standard deviations. The convention stays as it is here.
- **Prior knowledge:** no DESI DR3 cosmology result was used, and a literature search on 28 December 2026 found none published.

## 2. Predictions

| Quantity | Rational law |
|---|---|
| Amplitude a\*² | 0.151 ± 0.042 |
| Phantom crossing z_c = Ω_m^(−1/3) − 1 | 0.470 ± 0.007 |
| Floor, w ≥ −1 − 2a\*² at all z | −1.30 ± 0.08 |

Distances at the DESI DR2 effective redshifts (posterior mean ± standard deviation):

| z | quantity | rational law | w0waCDM | ΛCDM | expected DR3 error |
|---|---|---|---|---|---|
| 0.295 | D_V/r_d | 7.936 ± 0.029 | 7.907 ± 0.041 | 7.965 ± 0.028 | 0.059 |
| 0.510 | D_M/r_d | 13.296 ± 0.047 | 13.258 ± 0.062 | 13.356 ± 0.043 | 0.130 |
| 0.510 | D_H/r_d | 22.351 ± 0.078 | 22.375 ± 0.080 | 22.584 ± 0.047 | 0.332 |
| 0.706 | D_M/r_d | 17.437 ± 0.058 | 17.407 ± 0.068 | 17.532 ± 0.051 | 0.139 |
| 0.706 | D_H/r_d | 19.951 ± 0.044 | 20.010 ± 0.061 | 20.074 ± 0.028 | 0.259 |
| 0.934 | D_M/r_d | 21.700 ± 0.064 | 21.685 ± 0.069 | 21.810 ± 0.055 | 0.125 |
| 0.934 | D_H/r_d | 17.505 ± 0.019 | 17.569 ± 0.061 | 17.519 ± 0.015 | 0.156 |
| 1.321 | D_M/r_d | 27.791 ± 0.066 | 27.797 ± 0.067 | 27.887 ± 0.058 | 0.251 |
| 1.321 | D_H/r_d | 14.126 ± 0.023 | 14.171 ± 0.056 | 14.056 ± 0.005 | 0.174 |
| 1.484 | D_M/r_d | 29.997 ± 0.065 | 30.010 ± 0.067 | 30.080 ± 0.058 | 0.591 |
| 1.484 | D_H/r_d | 12.960 ± 0.024 | 12.996 ± 0.050 | 12.880 ± 0.005 | 0.401 |
| 2.330 | D_H/r_d | 8.688 ± 0.016 | 8.698 ± 0.021 | 8.631 ± 0.007 | 0.078 |
| 2.330 | D_M/r_d | 38.974 ± 0.060 | 39.004 ± 0.068 | 38.996 ± 0.055 | 0.412 |

The expected DR3 error is the DR2 error × √(3/5), an assumption. Full covariances are in `results/frozen_predictions.npz`. If DR3 uses other effective redshifts, `dr3_predictions.py` gives the predictions there from the same posterior draws.

## 3. Rules, fixed in advance

The rules need the repository's `code/` folder next to this one, with its data downloaded by `code/fetch_data.sh`. Then `python dr3_rules.py evaluate <mean> <covariance>` applies all five rules to the published DR3 BAO vector. DR3 contains the DR2 data that the law was fitted to, so rules 1 and 2 use only the information DR3 adds: C_new⁻¹ = C_DR3⁻¹ − C_DR2⁻¹. Both rules use the total covariance C_new + C_pred, where C_pred is each model's frozen prediction covariance from `results/frozen_predictions.npz`. Rules 3 to 5 refit DR3 together with today's DES-Dovekie supernovae and the Planck 2018 distance priors.

| # | Test | Pass | Warning | Fail |
|---|---|---|---|---|
| 1 | **Consistency:** χ² of the new data against the frozen law, nothing refitted | p ≥ 0.05 (≤ 22.4 for 13 bins) | 0.005 ≤ p < 0.05 | p < 0.005 (> 29.8) |
| 2 | **Law against ΛCDM:** G = 2 ln [p(new data given law) / p(new data given ΛCDM)], both frozen | G ≥ −3 | −6 to −3 | < −6 |
| 3 | **Lead over ΛCDM:** χ²(ΛCDM) − χ²(law), refitted; 9.3 today | ≥ 6 | 4 to 6 | < 4 |
| 4 | **Locked crossing:** χ²(law) − χ²(same shape, free crossing: u = Ω_m(1+z)³ replaced by [(1+z)/(1+z_c)]³) | ≤ 4 | 4 to 6.25 | > 6.25 (2.5σ) |
| 5 | **Ceiling:** a\*² refitted with no limits on its value | otherwise | – | best fit above 1/4 **and** χ²(a\*² = 1/4) − χ²(best fit) > 9 |

- **Any fail is reported as a failed prediction of the law.** A warning is reported as a warning. No rule or threshold changes after publication.
- **Number of bins:** if DR3 has N distance values instead of 13, the limits of rule 1 are the p = 0.05 and p = 0.005 quantiles of χ² with N degrees of freedom.
- **Rule 5** is a one-sided profile-likelihood test: all other parameters are refitted at a\*² = 1/4. The v3.0 prior a\*² ≤ 1/4 is not used in it.
- The value of G is always reported. A negative G favours ΛCDM even when rule 2 is passed.
- Rule 4 reacts mainly to an early crossing, at z ≈ 0.2 to 0.3. It is almost blind to a late one: a true crossing anywhere above z ≈ 0.65 would cost the lock only about 1 to 2 in χ², so passing rule 4 does not exclude it.
- If the DR3 bins cannot be matched one to one with DR2, or DR3 is not tighter than DR2 in every direction, rules 1 and 2 use the full DR3 vector, and the result is labelled that way.

## 4. How much these rules can decide

**Not much, and that is part of the prediction.** Each case below uses 300 mock DR3 data sets, generated on top of the real DR2, supernova and CMB data. Ranges cover DR3 errors of 0.77 and 0.66 times DR2.

| If the truth is | Mean G | P(G < −3) | Mean lead | P(lead < 6) | P(lock > 4) | Any fail | Any warning or fail |
|---|---|---|---|---|---|---|---|
| Rational law | +1.5 to +2.3 | 3–5% | 10.4 to 11.1 | 1% | 0–1% | 1% | 4–8% |
| ΛCDM | −1.2 to −1.9 | 21–39% | 7.8 to 8.3 | 10–20% | 0% | 1–7% | 27–44% |
| w0waCDM | +1.5 to +2.3 | 3–5% | 10.4 to 11.1 | 1% | 1–4% | 1–3% | 9–14% |

- **A pass is not a confirmation.** Even if ΛCDM were true, the law would avoid any fail in at least 93% of cases.
- **G is the sharpest of these tests, and it separates the law from ΛCDM by only about 1 to 1.4σ.**
- **DR3 BAO cannot separate z_c = 0.470 from w0waCDM's z_c ≈ 0.37.** No rule depends on that.
- **Lead over ΛCDM:** it would stay near 8 even if ΛCDM were true, because the supernovae and DR2 already favour the law.
- **Free crossing:** its expected error falls from ± 0.13 today to ± 0.10–0.11 with DR3.
- **What would decide more:** supernovae. Halving their errors, with DR3 BAO, would raise the expected lead from about 11 to 32 if the law is true.

## 5. Euclid

| Release | Date (ESA, tentative) | Relevance here |
|---|---|---|
| DR1 complete | June 2027 | About 1,900 deg²; little effect on the numbers above |
| DR2 | 2029 (listed as March or June) | Intermediate area; not used for any number here |
| DR3 | October 2031 | Complete survey, about 14,000 deg² |

- **BAO, full survey only:** adding it to DR3 would bring the free-crossing error to about ± 0.09. **This is optimistic:** DESI and Euclid overlap on the sky and in redshift (0.9 < z < 1.6), and they are treated here as independent.
- **Braided version of the law (β = 1.5) only, full survey only:** it predicts μ = Σ and η = 1, with Σ(z=0) − 1 = +0.059 ± 0.012. The forecast error of the complete survey, all probes combined with w held fixed, is about 0.026 (arXiv:2506.03008, reading its percentages as relative to 1). That is about 2σ, and it does not apply to DR1.
- No pass/fail rule is set for Euclid here. One will need its own registration before those data appear.

## 6. Method and limits

- **Forecast check:** the simplified likelihood gives nearly the same errors today as the v3.0 chains: w0 ± 0.059 against ± 0.057, and a\*² ± 0.047 against ± 0.042. Its best-fit a\*² is 0.135, against a v3.0 mean of 0.151.
- **DR3 errors:** the factor 0.77 is √(3/5). The factor 0.66 is a ×1.5 gain, which I also get for Ω_m from BAO alone with the DESI forecast table (arXiv:2306.06307, Table 7).
- **Euclid BAO errors:** from reconstructed mocks at z = 0.9 and 1.8 (arXiv:2605.03446, Table 5), interpolated in between, and scaled by √(1900/14000) for the full survey.
- **Not included:** systematic changes between the DR2 and DR3 analyses. A failure of rule 1 could come from those, and would then also show up against ΛCDM and w0waCDM.

## 7. Files

| File | Content |
|---|---|
| `dr3_predictions.py` | Frozen distances from the v3.0 samples |
| `dr3_rules.py` | The five rules and their calibration |
| `dr3_forecast.py` | Likelihood, fits and forecast |
| `results/` | Frozen predictions, calibration, forecast output |
| `SHA256SUMS` | Checksums of every file in this folder |
| `data/` | DESI DR2 BAO vector and covariance, as distributed with Cobaya |
