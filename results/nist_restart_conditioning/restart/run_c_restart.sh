#!/bin/sh
# ea_restart runs behind restart_crosscheck.txt (SP800-90B_EntropyAssessment v1.1.8, commit 68ed165).
#   SEEDED  copy with ea_seed.patch applied to cpp/shared/utils.h, built with "make restart"
#   NOFMA   the same with -ffp-contract=off appended to CXXFLAGS (IID mode only)
# Row datasets: the first 10^6 bytes of the eight sample files in bin/ that have at least 10^6 samples
#   head -c 1000000 bin/<name>.bin > rows/<name>.bin
# restart_jobs.txt: "<name> <bits per sample> <n|i> <H_I>"; H_I is the "Assessed min entropy" of
# cpp/selftest/refdata/<name>.res (non-IID) or the IID-track value of ../../nist_iid (IID).
SEEDED=${SEEDED:-$HOME/ea_seed}; NOFMA=${NOFMA:-$HOME/ea_seed_nofma}
mkdir -p ea_restart_out ea_restart_nofma_out
while read n w m h; do
  EA_SEED=20261121,1,2,3 OMP_NUM_THREADS=1 $SEEDED/cpp/ea_restart -$m -v -v rows/$n.bin $w $h > ea_restart_out/$n.$m.txt 2>&1
  [ $m = i ] && EA_SEED=20261121,1,2,3 OMP_NUM_THREADS=1 $NOFMA/cpp/ea_restart -$m -v -v rows/$n.bin $w $h > ea_restart_nofma_out/$n.$m.txt 2>&1
done < restart_jobs.txt
# then, from suite/:
#   python restart_crosscheck.py rows restart_jobs.txt ea_restart_out ea_restart_nofma_out --seed 20261121,1,2,3
