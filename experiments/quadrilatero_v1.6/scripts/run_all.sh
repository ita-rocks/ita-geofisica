#!/bin/bash
# Addendum v1.6 runs, sequential, once each.
set -e
export OMP_NUM_THREADS=2
cd /home/claude/ita/qf
for R in FE AU MN; do
  python -I scripts/qf_run.py $R work /home/claude/ita/repo/ita-geofisica /home/claude/ita/iron/in/ocorrencias_mg.geojson . > run_$R.log 2>&1
done
