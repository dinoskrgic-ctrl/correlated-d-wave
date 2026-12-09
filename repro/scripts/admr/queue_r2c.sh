#!/bin/sh
# Third pass: isotropic rate free at each T (levels absorbed), only the angle dependence decides the anisotropy.
cd "$(dirname "$0")"
python3 -I r2_joint2.py wrap_data prof_n80_all.json --model=M1p > r2c_M1p.txt 2>&1 &
python3 -I r2_joint2.py wrap_data prof_n80_all.json --model=M2p --xis=0,0.6,0.8,1.5 > r2c_M2a.txt 2>&1 &
python3 -I r2_joint2.py wrap_data prof_n80_all.json --model=M2p --xis=0.5,0.65,0.9 > r2c_M2b.txt 2>&1 &
python3 -I r2_joint2.py wrap_data prof_n80_all.json --model=M2p --xis=0.55,0.7,1 > r2c_M2c.txt 2>&1 &
wait
python3 -I r2_joint2.py wrap_data prof_n80_all.json --model=M1pA --As=-0.2,0.2,0.4,1.0 > r2c_M1pA.txt 2>&1
echo R2C_DONE
