#!/bin/bash
# Table 4 of the paper: run time of the suite and of the NIST tools on one machine
# (Ubuntu, or Ubuntu in WSL 2).
#
#   STS_ZIP=/path/to/sts-2_1_2.zip bash bench_wsl.sh setup
#                              install, download and build everything (needs the network, ~15 min)
#   bash bench_wsl.sh check    quick test that every tool runs (~1 min)
#   bash bench_wsl.sh run      measure all rows of Table 4 (no network, ~2.5-3 h)
#   bash bench_wsl.sh threads  the NIST C tools again with their default number of threads (~10 min)
#
# STS 2.1.2 is not redistributed here. Download sts-2_1_2.zip from the NIST page
# https://csrc.nist.gov/projects/random-bit-generation/documentation-and-software
#
# Results go to out/ next to this script.  Keep the window open and the computer
# awake during "run"; other heavy work on the computer distorts the times.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
B=$HOME/bench26
T=$B/tools; R=$B/run; D=$B/data; O=$HERE/out
PY=$B/venv/bin/python
SEED=20261119,1,2,3

setup() {
  set -e
  sudo apt-get update
  sudo apt-get install -y build-essential git unzip bc python3 python3-venv python3-dev \
       libdivsufsort-dev libjsoncpp-dev libbz2-dev libssl-dev libfftw3-dev libgmp-dev libmpfr-dev libmpc-dev
  mkdir -p $T $R $D
  python3 -m venv $B/venv
  $PY -m pip install --upgrade pip
  $PY -m pip install numpy scipy matplotlib numba gmpy2
  cd $T
  [ -d ea_git ] || git clone https://github.com/usnistgov/SP800-90B_EntropyAssessment ea_git
  [ -d ea118 ] || git -C ea_git worktree add ../ea118 v1.1.8
  [ -d ea_seed ] || { git -C ea_git worktree add ../ea_seed v1.1.8; (cd ea_seed && patch -p0 < $HERE/../ea_seed.patch); }
  [ -d ea_py ] || git -C ea_git worktree add ../ea_py e078c9d
  for r in arcetri/sts:48d4987:arcetri_sts dj-on-github/sp800_22_tests:2ac6066:sp800_22_tests \
           InsaneMonster/NistRng:93e2e99:NistRng stevenang/randomness_testsuite:428f103:randomness_testsuite; do
    IFS=: read repo c dir <<< "$r"
    [ -d $dir ] || { git clone https://github.com/$repo $dir && git -C $dir checkout -q $c; }
  done
  mkdir -p sts && (cd sts && unzip -q -o "${STS_ZIP:?set STS_ZIP to sts-2_1_2.zip}")
  (cd sts/sts-2.1.2/sts-2.1.2 && make)
  (cd arcetri_sts/src && make -j"$(nproc)")
  (cd ea118/cpp && make -j"$(nproc)" non_iid iid restart conditioning)
  (cd ea_seed/cpp && make -j"$(nproc)" iid restart)
  # the suite and its data, copied so that nothing is written into the repository
  rm -rf $R/suite && cp -r "$REPO/suite" $R/suite
  cp $HERE/bench_suite.py $R/suite/
  cp $HERE/run_port22.py $R/
  cp "$REPO"/data/nist_90b/*.bin $D/
  mkdir -p $R/rows && head -c 1000000 $D/truerand_8bit.bin > $R/rows/truerand_8bit.bin
  echo "setup done"
}

check() {
  cd $B
  $T/ea118/cpp/ea_non_iid -i -t $D/rand1_short.bin 1 | tail -1
  $PY -c "import numba, numpy; print('numba', numba.__version__, 'numpy', numpy.__version__)"
  $PY $R/suite/trng_suite.py $D/truerand_1bit.bin --parts 22,90b --sample-bits 1 >/dev/null && echo "suite ok"
  ls -la $T/sts/sts-2.1.2/sts-2.1.2/assess $T/arcetri_sts/src/sts $T/ea_seed/cpp/ea_iid $T/ea_seed/cpp/ea_restart
}

w() { name=$1; shift; s=$(date +%s.%N); "$@" > $O/log_$name.txt 2>&1; rc=$?; e=$(date +%s.%N)
      echo "$name rc=$rc wall=$(echo "$e-$s" | bc)" | tee -a $O/times.txt; }

machine() {
  { echo "date: $(date)"; echo "cpu: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
    echo "logical cpus: $(nproc)"; free -h | head -2; uname -r
    $PY -c "import sys, numpy, scipy, numba; print('python', sys.version.split()[0], 'numpy', numpy.__version__, 'scipy', scipy.__version__, 'numba', numba.__version__)"
    gcc --version | head -1; } > $O/machine.txt
  cat $O/machine.txt
}

run() {
  mkdir -p $O; machine
  echo "# start $(date)" >> $O/times.txt
  export OMP_NUM_THREADS=1 PORTS=$T
  cd $R
  $PY suite/bench_suite.py --bin-dir $D --sts $T/sts/sts-2.1.2/sts-2.1.2 --ea $T/ea118/cpp --ea-seed $T/ea_seed/cpp \
      --restart-dir $R/rows --json $O/bench.json 2>&1 | tee $O/bench.txt
  rm -rf /tmp/s3t && mkdir /tmp/s3t && w stsv3 $T/arcetri_sts/src/sts -F r -i 8 -S 1000000 -T 1 -w /tmp/s3t $D/truerand_8bit.bin
  for p in dj nistrng stevenang; do w $p $PY run_port22.py $p $D/truerand_8bit.bin bin 8 $O/tim_$p.json; done
  cd $T/ea_py/python
  w py90b_noniid_1bit $PY noniid_main.py $D/truerand_1bit.bin 1 -v
  w py90b_noniid_8bit $PY noniid_main.py $D/truerand_8bit.bin 8 -v
  w py90b_iid_1bit timeout 1800 $PY iid_main.py $D/truerand_1bit.bin 1 -v
  tail -c 60 $O/log_py90b_iid_1bit.txt > $O/py90b_iid_1bit_progress.txt
  w ea_iid_ringosc env EA_SEED=$SEED $T/ea_seed/cpp/ea_iid -i -t -v $D/ringOsc-nist.bin 8
  rm -f $R/suite/__pycache__/*.nb[ic]
  w suite_iid_ringosc $PY $R/suite/trng_suite.py $D/ringOsc-nist.bin --parts iid --sample-bits 8 --seed $SEED --json $O/suite_ringosc.json
  tail -c 3000 $O/log_ea_iid_ringosc.txt > $O/log_ea_iid_ringosc_tail.txt && rm -f $O/log_ea_iid_ringosc.txt
  echo "# done $(date)" >> $O/times.txt
  echo "ALL DONE"
}

threads() {
  # The unmodified v1.1.8 build with OMP_NUM_THREADS unset, so that ea_iid and
  # ea_restart use every logical CPU as they do by default.  Unseeded, so the
  # number of shuffles before early stopping may differ from the seeded runs.
  mkdir -p $O; unset OMP_NUM_THREADS
  TT=$O/times_threads.txt
  echo "# threads start $(date), logical cpus $(nproc)" >> $TT
  wt() { name=$1; shift; s=$(date +%s.%N); "$@" > $O/thr_$name.txt 2>&1; rc=$?; e=$(date +%s.%N)
         echo "$name rc=$rc wall=$(echo "$e-$s" | bc)" | tee -a $TT; }
  E=$T/ea118/cpp
  wt ea_non_iid_1bit $E/ea_non_iid -i -t $D/truerand_1bit.bin 1
  wt ea_non_iid_8bit $E/ea_non_iid -i -t $D/truerand_8bit.bin 8
  wt ea_iid_1bit     $E/ea_iid -i -t -v $D/truerand_1bit.bin 1
  wt ea_iid_8bit     $E/ea_iid -i -t -v $D/truerand_8bit.bin 8
  wt ea_iid_normal   $E/ea_iid -i -t -v $D/normal.bin 8
  wt ea_restart      $E/ea_restart -n -v $R/rows/truerand_8bit.bin 8 7.233861455178495
  wt ea_iid_ringosc  $E/ea_iid -i -t -v $D/ringOsc-nist.bin 8
  echo "# threads done $(date)" >> $TT
  echo "THREADS DONE"
}

case "${1:-}" in
  setup) setup ;;
  check) check ;;
  run) run ;;
  threads) threads ;;
  *) echo "usage: bash bench_wsl.sh setup|check|run|threads" ;;
esac
