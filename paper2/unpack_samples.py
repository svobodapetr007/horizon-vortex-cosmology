"""Unpacks the posterior samples that the scripts read: the v3.0 samples from ../code/v3 and the new ones of this folder.  Run once, from this folder."""
import glob, gzip, os, shutil
for f in glob.glob("../code/v3/planck_runs/mcmc/*_final_samples.txt.gz") + glob.glob("planck_runs/mcmc/**/*.txt.gz", recursive=True):
    o = os.path.join("planck_runs/mcmc", os.path.basename(f)[:-3]) if f.startswith("..") else f[:-3]
    if not os.path.exists(o):
        with gzip.open(f) as a, open(o, "wb") as b: shutil.copyfileobj(a, b)
        print("unpacked", o)
