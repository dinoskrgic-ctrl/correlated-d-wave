#!/bin/sh
# Regenerates every computed number of the paper from the stored solver tables in data/.
# Takes about a minute on a laptop. The saddle-point solvers themselves (scripts/solvers)
# are not rerun here: a full rerun takes days; see README.md.
set -e
cd "$(dirname "$0")"
mkdir -p outputs ../manuscript/figures
for s in tc_lock stored_values scan_cuts analyze_gscan analyze_shape analyze_ts linked; do
  echo "running $s"
  python3 scripts/numbers/$s.py > outputs/$s.txt
done
python3 -c "import sys, numpy, scipy, matplotlib; print('python', sys.version.split()[0], 'numpy', numpy.__version__, 'scipy', scipy.__version__, 'matplotlib', matplotlib.__version__)" > outputs/ENVIRONMENT.txt
echo "making figures"
python3 scripts/figures/make_new_figs.py > /dev/null
python3 check_numbers.py > outputs/check_numbers.txt
head -5 outputs/check_numbers.txt
