#!/bin/bash
cd /home/claude/ita/batch
A="/home/claude/ita/data3069/grd /home/claude/ita/repo/ita-geofisica /home/claude/ita/e2t1/in/kimberlitos.geojson"
run(){ mkdir -p $1; (cd $1; env $2 python3 ../$3 $A . > run.log 2>&1); echo "$1 $(tail -1 $1/run.log)" >> summary.log; }
run geo_ns "SPLIT=NS" variant_run.py
run geo_ew "SPLIT=EW" variant_run.py
run abl_mag "DROP=log_asa,log_nss,tilt_asa,am" variant_run.py
run abl_gamma "DROP=eth,k,eu" variant_run.py
run abl_dem "DROP=mdt" variant_run.py
run seed1 "SEED=1" variant_run.py
run seed2 "SEED=2" variant_run.py
run prospective "SEED=0" prospective_run.py
echo DONE >> summary.log
