#!/bin/sh
# dynesty nested-sampling evidence runs (paper v2, Section 5.6; v1 Section 5.9): 4 SN choices x 5 models, 2 in parallel.
# Set PYTHON to your interpreter if it is not "python". Run from this directory after fetch_data.sh.
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"
export PY
mkdir -p evidence_runs
for sn in pantheonplus desdovekie union3 none; do
  for m in lcdm vortex depth strict w0wa; do echo "$sn $m"; done
done | xargs -P 2 -L 1 sh -c '"$PY" vortex_evidence.py "$0" "$1" > "evidence_runs/$0_$1.txt" 2>&1'
grep -h EVIDENCE evidence_runs/*.txt
