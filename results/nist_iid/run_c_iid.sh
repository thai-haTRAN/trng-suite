#!/bin/sh
# The three ea_iid runs behind iid_crosscheck.txt (SP800-90B_EntropyAssessment v1.1.8, commit 68ed165).
#   EA      the clone, built with "make iid" (unmodified Makefile: -O2 -march=native, OpenMP)
#   NOFMA   a copy built with -ffp-contract=off appended to CXXFLAGS
#   SEEDED  a copy with ea_seed.patch applied to cpp/shared/utils.h (seed() reads EA_SEED)
# On 2 cores: original 2189 s for data.pi and 1892 s for ringOsc-nist, under 25 s for the rest;
# seeded single thread 4335 s and 3844 s.
EA=${EA:-$HOME/SP800-90B_EntropyAssessment}
NOFMA=${NOFMA:-$HOME/ea_nofma}
SEEDED=${SEEDED:-$HOME/ea_seed}
B=$EA/bin
mkdir -p ea_iid_out ea_iid_nofma_out ea_iid_seed_out
for f in $B/*.bin; do n=$(basename $f .bin)
  $EA/cpp/ea_iid -i -t -v -v $f > ea_iid_out/$n.txt 2>&1
done
# nofma: only the deterministic part is compared; stop after the 19 unpermuted statistics
for f in $B/*.bin; do n=$(basename $f .bin); o=ea_iid_nofma_out/$n.txt
  stdbuf -oL $NOFMA/cpp/ea_iid -i -t -v -v $f > $o 2>&1 & p=$!
  while kill -0 $p 2>/dev/null && ! grep -qs "Unpermuted result compression" $o; do sleep 1; done
  kill $p 2>/dev/null; wait $p 2>/dev/null
done
for f in $B/*.bin; do n=$(basename $f .bin)
  EA_SEED=20261119,1,2,3 OMP_NUM_THREADS=1 $SEEDED/cpp/ea_iid -i -t -v -v $f > ea_iid_seed_out/$n.txt 2>&1
done
# then, from suite/:
#   python iid_crosscheck.py $B ea_iid_out ea_iid_nofma_out ea_iid_seed_out --seed 20261119,1,2,3 --json iid_crosscheck.json
