# Pre-registration: DESI DR3 and Euclid

Predictions of the rational dark-energy law, with pass/fail rules, written before any DESI DR3 cosmology result. The text is in
[DR3_PREREGISTRATION.md](DR3_PREREGISTRATION.md). It is separate from the v3.0 paper archive, and the `v3.0` tag is unchanged.

    sh ../code/fetch_data.sh                       # supernova data, once
    python dr3_predictions.py                      # frozen distances from the v3.0 samples
    python dr3_rules.py evaluate <mean> <cov>      # apply the rules to the DR3 BAO files
    shasum -a 256 -c SHA256SUMS                    # check the files
