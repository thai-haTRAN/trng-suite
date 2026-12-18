#!/bin/sh
# Restart test against the probability c that a sample survives a restart
# (Fig. 3 of the paper). Needs ea_restart built from SP800-90B_EntropyAssessment.
# Non-IID track from ea_restart -n; the IID-track values in restart_sweep.json
# are MCV estimates of the row and column datasets (as ea_restart -i computes them).
EA=${EA:-ea_restart}
for c in 0 0.01 0.02 0.03 0.04 0.05 0.06 0.07 0.08 0.09 0.10 0.11 0.12 0.13 0.14 0.15; do
  python3 "$(dirname "$0")/colsource.py" $c col_$c.bin
  OMP_NUM_THREADS=1 $EA -n -v col_$c.bin 8 7.9 > col_$c.bin.n.txt 2>&1 || true
done
