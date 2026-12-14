#!/bin/sh
A="/home/claude/ita/go3066/work /home/claude/ita/data3069/grd /home/claude/ita/repo/ita-geofisica /home/claude/ita/e2t1/in/kimberlitos.geojson /home/claude/ita/go3066"
cd /tmp
python3 -I /home/claude/ita/go3066/scripts/go3066_run.py A $A > /home/claude/ita/go3066/runA.log 2>&1
python3 -I /home/claude/ita/go3066/scripts/go3066_run.py B $A > /home/claude/ita/go3066/runB.log 2>&1
