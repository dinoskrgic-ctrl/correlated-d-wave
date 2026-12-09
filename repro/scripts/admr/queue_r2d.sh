#!/bin/sh
# Robustness of the broad T-linear anisotropy: M0 + b, and M1p leaving one temperature out.
cd "$(dirname "$0")"
python3 -I r2_joint2.py wrap_data prof_n80_all.json --model=M0b > r2d_M0b.txt 2>&1 &
for T in 6 12 20 25; do python3 -I r2_joint2.py wrap_data prof_n80_all.json --model=M1p --drop=$T > r2d_M1p_drop$T.txt 2>&1 & done
wait; echo R2D_DONE
