#!/bin/sh
# ADMR check of the r0 scan: M2p (lattice profile, slope fixed, Gamma_iso free per T) with profiles from r0 = 0.15, 0.9, 1.8 saddles.
cd "$(dirname "$0")"
python3 -I r2_joint2.py wrap_data prof_r0scan_r0p15.json --model=M2p --xis=0,0.6,0.7,0.85 > r0scan_M2p_r0p15.txt 2>&1 &
python3 -I r2_joint2.py wrap_data prof_r0scan_r0p9.json --model=M2p --xis=0,0.6,0.7,0.85 > r0scan_M2p_r0p9.txt 2>&1 &
wait
python3 -I r2_joint2.py wrap_data prof_r0scan_r1p8.json --model=M2p --xis=0,0.6,0.7,0.85 > r0scan_M2p_r1p8.txt 2>&1
echo ADMR_R0_DONE
