# trng-suite

A Python tool for the statistical evaluation of true random number generators
(TRNGs). One data file is checked with three test suites:

* NIST SP 800-22r1a, the 15 statistical tests;
* NIST SP 800-90B, the non-IID track of entropy estimation (10 estimators);
* BSI AIS 31 v3.0, the test battery $T_{\mathrm{irn}}$.

The command line also runs the IID track, the restart test and the
conditioning calculation of SP 800-90B, and the online tests of SP 800-90B and
AIS 31. The folder `verification/` holds the scripts, the outputs of the NIST
tools and the run times behind Sec. 4 of the paper, and the folder `findings/`
holds the scripts and the results behind the three findings in the original
NIST tools reported in Sec. 5.

The SP 800-22 tests give two columns of p-values: one that reproduces NIST STS
2.1.2 bit for bit, and one with exact constants. The SP 800-90B estimators
reproduce SP800-90B_EntropyAssessment v1.1.8 (`ea_non_iid`).

The tool accompanies the paper

> Thai-Ha Tran and Khac-Hoan Pham, *Unifying the NIST SP 800-22, SP 800-90B,
> and BSI AIS 31 Test Suites: Practical Considerations for the Original Tools*,
> submitted.

## Windows program

Download `trng-suite.exe` from the
[Releases](https://github.com/thai-haTRAN/trng-suite/releases) page and run it.
No installation is needed.

1. Choose the data file and its format.
2. Tick the test suites.
3. Press **Run**.

The results appear on three tabs: a summary table with the verdict of each
test, two plots (the smallest SP 800-22 p-value per test and the SP 800-90B
estimates), and the full report. **Save plots** writes the plots as a PNG file.
**F1** (or **Help**) explains the file formats, the data each suite needs and
how to read the results, and each option shows a hint under the mouse.

## From the source

Python 3.10 or later.

```
python -m pip install -r requirements.txt
python suite/trng_suite_gui.py                  # graphical interface
python suite/trng_suite.py data/sts/data.e --ascii --md report.md
```

A file is read as packed bits, most significant bit first, unless `--lsb`,
`--ascii` or `--sample-bits W` (one sample of W bits per byte) is given.
`--parts` selects any of `22`, `90b`, `iid`, `ais31`, `online`. The restart and
conditioning tests take `--restart ROWFILE --h-i H_I` and `--cond N_IN,N_OUT,NW`.
`python suite/trng_suite.py -h` lists all options. SP 800-90B and AIS 31 need
at least 10^6 and 2,040,000 bits respectively.

`numba` compiles the IID permutation test and the MultiMMC, LZ78Y, MultiMCW
and lag predictors. Without it the same code runs in pure Python, more slowly.
`gmpy2` is needed only for `--cond`.

To build the Windows program yourself, run `build_exe.bat` on a Windows
machine with Python installed.

## Layout

| Path | Contents |
| --- | --- |
| `suite/` | The test modules, the command line `trng_suite.py` and the window `trng_suite_gui.py` |
| `data/sts/` | The five sample files of NIST STS 2.1.2 |
| `data/nist_90b/` | The eleven sample files of SP800-90B_EntropyAssessment v1.1.8 |
| `data/zero_entropy/` | Three zero-entropy sequences used in the comparison with the NIST tools |
| `data/fpga/` | 2,160,000 raw bits of the FPGA ring-oscillator TRNG of Sec. 6.2 of the paper |
| `verification/` | Comparison with the NIST and BSI tools and run times, Sec. 4 of the paper (see `verification/README.md`) |
| `findings/` | Scripts and results of the three findings of Sec. 5 of the paper |
| `build_exe.bat` | Builds `trng-suite.exe` with PyInstaller |

## The three findings (Sec. 5 of the paper)

| Finding | Script | Results |
| --- | --- | --- |
| Sec. 5.1, the restart test against the probability $c$ that a sample survives a restart (Fig. 4) | `sh findings/restart_sweep.sh` (needs `ea_restart` built from SP800-90B_EntropyAssessment) | `findings/results/restart_sweep*` |
| Sec. 5.1, the permutation test on the true column dataset | `python findings/colsource.py 0.05 col_0.05.bin`, then `python findings/restart_columns.py col_0.05.bin` (about 50 min) | `findings/results/restart_columns_c005.txt` |
| Sec. 5.1, `ea_restart` from the NIST development branch, commit 87c104d | output of `ea_restart -i -v col_0.05.bin 8 7.9` | `findings/results/ea_restart_master_87c104d_c005.txt` |
| Sec. 5.2, rejection region of the IID permutation test (Fig. 5) | `python findings/iid_seeds.py FILE W FIRST_SEED LAST_SEED OUT.jsonl` | `findings/results/seeds_*.jsonl` |
| Sec. 5.3, class probabilities of the overlapping template test (Fig. 6) | `python findings/sts_tables.py` | `findings/results/sts_tables.json` |

`python findings/figures/findings_figs.py` draws Figs. 4 to 6 into `fig/`.
`findings/results/RESULTS.md` summarises the measurements.

## Data sources

The files in `data/sts/` are redistributed unchanged from STS 2.1.2
(<https://csrc.nist.gov/projects/random-bit-generation/documentation-and-software>),
and those in `data/nist_90b/` from
<https://github.com/usnistgov/SP800-90B_EntropyAssessment> (tag v1.1.8,
commit 68ed165).
They are works of the U.S. Government and remain subject to NIST's terms of
use. The files in `data/zero_entropy/` and `data/fpga/` were produced by the
authors and are covered by the license of this repository.

## Note

Passing these tests is a sanity check, not evidence of entropy (AIS 31
par. 889, 906; SP 800-90B 4.1). The entropy claim of a physical TRNG rests on
its stochastic model.

## Authors

Thai-Ha Tran and Khac-Hoan Pham, Faculty of Radio and Electronic Engineering,
Le Quy Don Technical University, Hanoi, Vietnam. Contact:
hathaitran@lqdtu.edu.vn.

If you use this tool, please cite the paper above.

## License

MIT, see `LICENSE`. The license covers the code, not the NIST files.
