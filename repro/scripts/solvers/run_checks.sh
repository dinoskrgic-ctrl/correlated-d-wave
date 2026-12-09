#!/bin/sh
cd "$(dirname "$0")"
: > checks_out.jsonl
cat jobs.txt | xargs -P 3 -L 1 sh -c 'python3 -I check_saddle.py ../runs "$@" >> checks_out.jsonl 2>> checks_err.txt' _
echo CHECKS_DONE
