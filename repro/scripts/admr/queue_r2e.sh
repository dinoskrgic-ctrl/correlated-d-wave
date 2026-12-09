#!/bin/sh
# Lattice profile with the narrow term free at each T (M2f), one xi per process.
cd "$(dirname "$0")"
for X in 0.65 0.8 1 1.5; do python3 -I r2_joint2.py wrap_data prof_n80_all.json --model=M2f --xis=$X > r2e_M2f_xi$X.txt 2>&1 & done
wait; echo R2E_DONE
