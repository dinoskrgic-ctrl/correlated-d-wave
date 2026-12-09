#!/bin/sh
# Leading eigenvalues in the A1g / B1g / B2g channels on the Fig. 3 saddles (jobs in chjobs.txt). The on-site random set
# (l1x0) stalls: its B1g/B2g kernel is identically zero; skip it.
cd "$(dirname "$0")"
: > channels_out.jsonl
grep -v "l1x0 " chjobs.txt | xargs -P 3 -L 1 sh -c 'python3 -I channels.py ../runs "$@" >> channels_out.jsonl' _
