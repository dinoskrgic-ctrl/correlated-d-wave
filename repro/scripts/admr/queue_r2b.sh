#!/bin/sh
# Second pass of M1/M2, started at the M0 optimum.
cd "$(dirname "$0")"
python3 -I r2_realdata.py wrap_data --only=M1 > r2_M1.txt 2>&1 &
python3 -I r2_realdata.py wrap_data prof_n80_all.json --only=M2 --xis=0,0.55,0.65,1.5 > r2_M2a.txt 2>&1 &
python3 -I r2_realdata.py wrap_data prof_n80_all.json --only=M2 --xis=0.5,0.7,0.9 > r2_M2b.txt 2>&1 &
python3 -I r2_realdata.py wrap_data prof_n80_all.json --only=M2 --xis=0.6,0.8,1 > r2_M2c.txt 2>&1 &
wait
echo R2B_DONE
