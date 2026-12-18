# trng-suite

A unified Python suite for the statistical evaluation of true random number
generators (TRNGs). It covers NIST SP 800-22, all four tools of NIST SP 800-90B
(non-IID, IID, restart and conditioning), the AIS 31 v3.0 battery
$T_{\mathrm{irn}}$, and the online tests of SP 800-90B and AIS 31.

Every test has two layers:

* the **reference layer** (`*_ref.py`) reproduces the NIST code bit for bit:
  STS 2.1.2 and SP800-90B_EntropyAssessment v1.1.8, commit 68ed165;
* the **corrected layer** (`*_fix.py` and options of the main modules) follows
  the text of the standard where the code departs from it, with the reason
  written next to each change.

A difference between the two layers therefore points either to the tool or to
the standard. This repository holds the code, the data and the recorded
outputs behind the paper

> Thai-Ha Tran and Khac-Hoan Pham, *Unifying the NIST SP 800-22, SP 800-90B,
> and BSI AIS 31 Test Suites: Practical Considerations for the Original Tools*,
> submitted.

## Installation

Python 3.10 or later.

```
python -m pip install -r requirements.txt
```

`numba` is optional: without it the IID permutation test runs in pure Python
and is slower. `tkinter` is needed only for the graphical interface.

## Quick start

```
python suite/trng_suite.py data/nist_90b/truerand_1bit.bin --max-seq 8 --md report.md --json report.json
python suite/trng_suite.py data/nist_90b/truerand_8bit.bin --sample-bits 8 --parts 22,90b,iid,ais31,online --seed 1,2,3,4
python suite/trng_suite_gui.py          # graphical interface
```

`--parts` selects any of `22`, `90b`, `iid`, `ais31`, `online`. A file is read
as packed bits, most significant bit first, unless `--lsb`, `--ascii` or
`--sample-bits W` (one sample of W bits per byte, as `ea_non_iid` reads it) is
given. The restart and conditioning tests take `--restart ROWFILE --h-i H_I`
and `--cond N_IN,N_OUT,NW`. Every report records the SHA-256 of the input, the
shuffle seed and the run time of each part. `python suite/trng_suite.py -h`
lists all options.

## Layout

| Path | Contents |
| --- | --- |
| `suite/` | The suite: test modules, reference and corrected layers, command line, graphical interface, and the cross-check scripts |
| `data/nist_90b/` | The eleven sample files of SP800-90B_EntropyAssessment v1.1.8 (`bin/`) and NIST's reference results (`cpp/selftest/refdata/`) |
| `data/sts/` | The five sample files of STS 2.1.2 (`data.pi`, `data.e`, `data.sqrt2`, `data.sqrt3`, `data.sha1`) |
| `data/zero_entropy/` | Three deterministic generators with zero entropy, used as extra test vectors |
| `data/fpga/` | 2,160,000 raw bits of a ring-oscillator TRNG on an Arty A7 board (Sec. 6.2 of the paper) |
| `results/` | Recorded outputs of the NIST tools and of the cross-checks, run times, and the comparison with other implementations |
| `findings/` | Scripts and results of the three findings in the original tools (Sec. 5 of the paper) |

## Reproducing the paper

The cross-checks compare the reference layer with outputs of the NIST tools
that are stored in `results/`, so the NIST tools do not have to be built.
Run them from the repository root. The times in the table were measured on two cores of a 2.1 GHz Xeon; a dash means the script was not timed for this README.

| Paper | Command | Time |
| --- | --- | --- |
| Table 3, STS 2.1.2 ($6.7\times10^{-16}$) and the binary SP 800-90B estimators | `python suite/verify_ref.py` | 8 min |
| Table 3, `ea_non_iid` on its sample files | `python suite/nist_bin_crosscheck.py data/nist_90b results/nist_non_iid/ea_non_iid_out` | 3 min |
| Table 3, NIST reference results of `ea_non_iid` | `python suite/nist_refdata_crosscheck.py data/nist_90b data/nist_90b/refdata` | 10 min |
| Table 3, `ea_iid` | `python suite/iid_crosscheck.py data/nist_90b results/nist_iid/ea_iid_out results/nist_iid/ea_iid_nofma_out results/nist_iid/ea_iid_seed_out --seed 20261119,1,2,3` | - |
| Table 3, `ea_restart` | see `results/nist_restart_conditioning/restart/run_c_restart.sh`, then `python suite/restart_crosscheck.py rows results/nist_restart_conditioning/restart/restart_jobs.txt results/nist_restart_conditioning/restart/ea_restart_out results/nist_restart_conditioning/restart/ea_restart_nofma_out --seed 20261121,1,2,3` | - |
| Table 3, `ea_conditioning` | `python suite/conditioning_crosscheck.py PATH/TO/ea_conditioning` (needs the built NIST tool) | - |
| Table 3, summary of all comparisons | `python suite/accuracy_summary.py ...` (see its docstring) | seconds |
| Table 4, run times | `python suite/bench_suite.py --bin-dir data/nist_90b --sts STS_DIR --ea EA_CPP` (needs the built NIST tools); recorded in `results/runtime/` | - |
| Comparison with other implementations | recorded in `results/ports/` | - |
| AIS 31 online tests, Tables 10 to 13 of AIS 31 | `python suite/verify_online.py` | 4 min |
| AIS 31 numbers of Secs. 4.1, 6.1 and 6.2: $T_{\mathrm{irn}}$ on five files, the online scheme on the FPGA bits, the poker distribution and Table 12 of AIS 31 | `python suite/ais31_reproduce.py` | 2.5 min |
| Sec. 4.1, T1 and T2 against the Java test suite of BSI | `python suite/compare_bsi_java.py PATH/TO/Evaluator.java` (needs a JDK and the BSI download, which is not redistributed here) | 4 s |
| SP 800-90B health tests | `python suite/verify_health.py` | 1 s |
| Graphical interface, checked without a display | `python suite/trng_suite_gui_check.py data/nist_90b OUT_DIR` | 4 min |
| Sec. 5.1 and Fig. 3, restart test against $c$ | `sh findings/restart_sweep.sh` (needs the built `ea_restart`); results in `findings/results/restart_sweep*` | 20 min |
| Sec. 5.1, restart test with dependent columns | `findings/colsource.py`, `findings/restart_columns.py`; results in `findings/results/` | 50 min |
| Sec. 5.2, rejection region of the IID permutation test | `findings/iid_seeds.py`; results in `findings/results/seeds_*.jsonl` | - |
| Sec. 5.3, class probabilities of the overlapping template test | `python findings/sts_tables.py`; results in `findings/results/sts_tables.json` | - |

The restart cross-check reads row datasets made from the first $10^6$ bytes of
the sample files:

```
mkdir rows
for f in data/nist_90b/*.bin; do head -c 1000000 "$f" > rows/$(basename "$f"); done
```

`findings/results/RESULTS.md` summarises the measurements of Sec. 5.

## The three findings in brief

1. `ea_restart` validates restart data on the IID track regardless of its own
   failed chi-square and permutation tests. For a source whose state survives
   a restart, the awarded entropy is 1.9 times that of the non-IID track. In
   v1.1.8, the latest release, line 791 of `restart_main.cpp`
   (`data_col.symbols = rdata`) also runs the column permutation test on the
   row data; this was fixed on the NIST development branch in May 2026 (issue
   244, commit 70cc7ba). Built from that branch (commit 87c104d), the tool
   fails the column permutation test on the same 8 statistics as this suite
   and still reports "Validation Test Passed"
   (`findings/results/ea_restart_master_87c104d_c005.txt`).
2. The rejection region of the IID permutation test differs between Figure 4
   (`<= 5`, `>= 9995`) and the text (`< 5`, `> 9995`) of SP 800-90B, and
   `ea_iid` follows the figure.
3. The approximate class probabilities of the overlapping template test in
   STS 2.1.2 make the proportion rule fail an ideal generator 4.7 times as
   often as the exact ones, at $m = 1000$ sequences.

## Data sources

The NIST sample files and reference results are redistributed unchanged from
<https://github.com/usnistgov/SP800-90B_EntropyAssessment> (tag v1.1.8,
commit 68ed165) and from STS 2.1.2
(<https://csrc.nist.gov/projects/random-bit-generation/documentation-and-software>).
They are works of the U.S. Government and remain subject to NIST's terms of
use. The files in `data/zero_entropy/` and `data/fpga/` were produced by the
authors.

## License

MIT, see `LICENSE`. The license covers the code and the data produced by the
authors, not the NIST files.
