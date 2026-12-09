#!/bin/sh
# Real-data ADMR refit, four parts in parallel (each repeats the per-T validation fits first).
cd "$(dirname "$0")"
python3 -I r2_realdata.py wrap_data --only=M0 > r2_M0.txt 2>&1 &
python3 -I r2_realdata.py wrap_data --only=M1 > r2_M1.txt 2>&1 &
python3 -I r2_realdata.py wrap_data prof_n80_all.json --only=M2 --xis=0,0.5,0.6,0.65,0.7 > r2_M2a.txt 2>&1 &
python3 -I r2_realdata.py wrap_data prof_n80_all.json --only=M2 --xis=0.55,0.8,0.9,1,1.5 > r2_M2b.txt 2>&1 &
wait
echo R2_DONE
