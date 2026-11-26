"""
Nested-model check for the constant-w and thawing fits (paper v2.1, Section 5.3, Table of one-parameter models).

Both models contain LCDM (constant w = -1; thawing w0 = -1, so wa = 0). Evaluating them at the LCDM best fit with
w = -1 gives an upper bound on their true minimum chi2. Without SNe, BOBYQA stopped 0.67 (constant w) and 0.34
(thawing) above the LCDM minimum; this script shows that the models reach the LCDM chi2 exactly at w = -1, so
their true gain without SNe is >= 0.

Usage: python vortex_nested_check.py [sn ...]     (default: none)   Output: printed (planck_runs/class/nested_check.txt)
"""
import sys

from cobaya.model import get_model

from vortex_planck_class import info_for

sns = sys.argv[1:] or ["none"]
for sn in sns:
    lc_file = f"planck_runs/class/{sn}_lcdm.minimum.txt" if sn != "none" else "planck_runs/class_v2/none_lcdm.minimum.txt"
    lines = open(lc_file).read().splitlines()
    bf = dict(zip(lines[0].lstrip("#").split(), map(float, lines[1].split())))
    print(f"{sn}: LCDM best fit from {lc_file}, logged chi2 = {bf['chi2']:.4f}")
    for model, extra in [("lcdm", {}), ("wcdm", {"w0_fld": -1.0}), ("thaw", {"w0_fld": -1.0})]:
        m = get_model(info_for(sn, model))
        point = {p: bf[p] for p in m.parameterization.sampled_params() if p in bf}
        point.update(extra)
        missing = [p for p in m.parameterization.sampled_params() if p not in point]
        assert not missing, missing
        ll = m.loglike(point, return_derived=False)
        print(f"  {model:5s} at the LCDM best fit{' with w0 = -1' if extra else '':14s}: chi2 = {-2 * ll:.4f}")
