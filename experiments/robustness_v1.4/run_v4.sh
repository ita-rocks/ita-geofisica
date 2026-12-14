#!/bin/bash
cd /home/claude/ita/v4
A="/home/claude/ita/data3069/grd /home/claude/ita/repo/ita-geofisica /home/claude/ita/e2t1/in/kimberlitos.geojson"
run(){ mkdir -p $1; (cd $1; env $2 python3 -u ../v4_run.py $A . > run.log 2>&1); echo "$1 $(tail -1 $1/run.log)" >> summary.log; }
run alg_gbm "MODEL=gbm"
run alg_rf "MODEL=rf"
run alg_logreg "MODEL=logreg"
run block50 "BS=500"
echo DONE >> summary.log
