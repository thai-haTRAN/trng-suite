# Verification against the NIST and BSI tools

This folder holds the scripts and data behind Sec. 4 of the paper: the agreement of the
reference layer with the NIST tools (Table 3), the comparison with the BSI Java code and the
other checks of the AIS 31 part, the agreement of other SP 800-22 implementations, and the run times (Table 4). Every command is
run from the root of the repository.

## What is included

| Path | Content |
|---|---|
| `ref_vectors.json` | Values printed by STS 2.1.2 and `ea_non_iid` v1.1.8 with 17 digits on ten data sets, with the build and run options |
| `nist_outputs/` | Console output of `ea_non_iid`, `ea_iid` (three builds) and `ea_restart` (two builds) on the NIST sample files |
| `results/` | Output of every script below, as obtained for the paper, and `table3.txt` |
| `ea_seed.patch` | Five lines added to `cpp/shared/utils.h` of SP800-90B_EntropyAssessment v1.1.8, so that `seed()` reads `EA_SEED=a,b,c,d` |
| `ports/` | p-values returned by STS 3 and three Python ports of SP 800-22 on the STS sample files |
| `bench/` | Benchmark scripts and the measured run times of Table 4 |
| `../data/zero_entropy/` | Three zero-entropy sequences used in `verify_ref.py` |
| `../data/fpga/` | 2,160,000 raw bits of the ring-oscillator TRNG of Sec. 6.2 |

STS 2.1.2, SP800-90B_EntropyAssessment and the BSI Java suite are not redistributed. They are
needed only to produce the outputs again, not to compare against the outputs included here.

## Table 3 without building any NIST tool

```
python verification/verify_ref.py --detail > verify_ref.txt              # about 5 min
python verification/nist_bin_crosscheck.py data/nist_90b verification/nist_outputs/ea_non_iid
python verification/iid_crosscheck.py data/nist_90b verification/nist_outputs/ea_iid \
    verification/nist_outputs/ea_iid_nofma verification/nist_outputs/ea_iid_seed \
    --seed 20261119,1,2,3 --only truerand_1bit,truerand_8bit,normal
mkdir rows; for f in data/nist_90b/*.bin; do head -c 1000000 $f > rows/$(basename $f); done
python verification/restart_crosscheck.py rows verification/restart_jobs.txt \
    verification/nist_outputs/ea_restart verification/nist_outputs/ea_restart_nofma --seed 20261121,1,2,3
python verification/accuracy_summary.py --verify-ref verify_ref.txt \
    --nb verification/results/nist_bin_crosscheck.txt \
    --refdata verification/results/nist_refdata_crosscheck.json \
    --iid verification/results/iid_crosscheck.json \
    --restart verification/results/restart_crosscheck.txt \
    --cond verification/results/conditioning_crosscheck.json
```

The full IID comparison (all 11 files, 10,000 shuffles each) takes several hours on one core,
so the example above checks three files. Two comparisons need the NIST package itself:
`nist_refdata_crosscheck.py` reads `cpp/selftest/refdata/` of the package, and
`conditioning_crosscheck.py` runs `ea_conditioning`.

## Producing the NIST outputs again

Clone https://github.com/usnistgov/SP800-90B_EntropyAssessment at tag v1.1.8 (commit 68ed165)
and build three copies of `cpp/`:

1. unmodified, with the shipped Makefile (`make non_iid iid restart conditioning`);
2. the same with `-ffp-contract=off` appended to `CXXFLAGS`, so that GCC does not fuse
   multiply and add into FMA instructions;
3. with `ea_seed.patch` applied (`patch -p0 < ea_seed.patch` in the package root).

Then, for every file in `bin/` of the package:

```
ea_non_iid -i -t -v bin/<name>.bin                                   # copy 1
ea_iid -i -t -v -v bin/<name>.bin                                    # copies 1 and 2
EA_SEED=20261119,1,2,3 OMP_NUM_THREADS=1 ea_iid -i -t -v -v bin/<name>.bin           # copy 3
EA_SEED=20261121,1,2,3 OMP_NUM_THREADS=1 ea_restart -<n|i> -v -v rows/<name>.bin W H_I  # copy 3, and 3 with -ffp-contract=off
```

with W and H_I taken from `restart_jobs.txt`. For `ea_iid` built without the flag change, only
the deterministic part before the permutation test is compared, so that run may be stopped once
the 19 unpermuted statistics are printed.

## BSI Java suite

```
python verification/compare_bsi_java.py PATH/TO/Evaluator.java
```

`Evaluator.java` is in AIS_31_testsuit.zip from BSI. The script copies `test1()` and `test2()`
without change, compiles them with `javac`, and runs them on the 1508 blocks of 20,000 bits of
four NIST files and the FPGA file. Expected: T1 counts and all verdicts identical, largest T2
difference 7.3e-12.

## Parts of AIS 31 without reference code

```
python verification/verify_online.py
```

The script compares the exact computations of `suite/ais31_online.py` with the numbers that
AIS 31 v3.0 obtained by simulation in its Sec. 5.5. It checks the poker example of par. 1298,
the sum, mean and variance of the exact distribution of the poker test value, Tables 10 and 11,
and the alarm probabilities of Tables 12 and 13. Expected for Scenario I with P(1) = 0.525 and
0.530: 0.0592 and 0.8594, against 0.0586 and 0.8560 in Table 12. Two cells of Tables 10 and 11
(E(C) at m = 2^20, p = 0.507 and at m = 512, p = 0.54) differ from the exact values by more than
the simulation error of AIS 31. These cells are not used in the paper.

## Other SP 800-22 implementations

```
python verification/ports/cmp_ports22.py
```

Expected: STS 3 agrees in 11 of the 15 tests, the Python ports of Johnston, Pasqualini and Ang
in 7, 3 and 14 tests.

## Run times (Table 4)

`bench/bench_wsl.sh` installs and builds every tool on Ubuntu (or Ubuntu in WSL 2) and measures
all rows of Table 4:

```
STS_ZIP=/path/to/sts-2_1_2.zip bash verification/bench/bench_wsl.sh setup
bash verification/bench/bench_wsl.sh check
bash verification/bench/bench_wsl.sh run        # 2.5 to 3 h
bash verification/bench/bench_wsl.sh threads    # NIST tools with their default number of threads
```

The results for the paper, measured on an Intel Core i9-10900 at 2.8 GHz, are in
`bench/results/`.
