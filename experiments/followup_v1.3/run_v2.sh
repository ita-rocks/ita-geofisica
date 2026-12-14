#!/bin/bash
cd /home/claude/ita/v2
A="/home/claude/ita/data3069/grd /home/claude/ita/repo/ita-geofisica /home/claude/ita/e2t1/in/kimberlitos.geojson"
export GEO=1 GEOJSON=/home/claude/ita/v2/in/geologia2.geojson LABELS=kimb
run(){ mkdir -p $1; (cd $1; env $2 python3 -u ../v2_run.py $A . > run.log 2>&1); echo "$1 $(tail -1 $1/run.log)" >> summary.log; }
run kimb_geo "SPLIT=blocks"
run kimb_geo_ns "SPLIT=NS"
run kimb_geo_ew "SPLIT=EW"
echo DONE >> summary.log
