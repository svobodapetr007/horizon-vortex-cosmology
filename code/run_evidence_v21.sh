#!/bin/sh
# Additional evidence runs for paper v2.1 (Section 5.6): wCDM, calibrated thawing, and w0waCDM in a tighter prior box,
# for 4 SN choices (12 runs, 2 in parallel). Set PYTHON to your interpreter if it is not "python".
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"
export PY
mkdir -p evidence_runs
for sn in pantheonplus desdovekie union3 none; do
  for m in wcdm thaw w0wa_tight; do echo "$sn $m"; done
done | xargs -P "${JOBS:-2}" -L 1 sh -c '"$PY" vortex_evidence.py "$0" "$1" > "evidence_runs/$0_$1.txt" 2>&1'
grep -h EVIDENCE evidence_runs/*_wcdm.txt evidence_runs/*_thaw.txt evidence_runs/*_w0wa_tight.txt
