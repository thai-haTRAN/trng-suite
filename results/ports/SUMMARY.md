# Other implementations, same machine (2 vCPU Xeon 2.1 GHz, Python 3.13), 2026-12-01

## SP 800-22, truerand_8bit, 8 x 10^6 bits, wall time of a fresh process
| Tool | Version | Lang | Wall (s) | Notes |
|---|---|---|---|---|
| STS 2.1.2 assess | NIST | C | 35.5 | reference |
| STS 3 (Noll, Paccagnella; arcetri/sts) | 48d4987 | C | 11.5 | -T 1, default block-frequency M = 16384 (rejects M = 128 at n = 10^6) |
| This suite --parts 22 | | Python | 24.9 | ref + fix layers |
| sp800_22_tests (Johnston) | 2ac6066 | Python | 293.2 | LC 173.3, Serial 51.5, ApEn 49.0 |
| NistRng (Pasqualini) | 1.2.3 / 93e2e99 | Python | 689.3 | OT raises ValueError; LC 389.7, Serial 143.4, ApEn 97.1 |
| randomness_testsuite (Ang) | 428f103 | Python | 236.0 | LC 200.7; NOT gives 1 template |

## Agreement with STS 2.1.2 on the 5 NIST sample files (|dp| <= 1e-6, eligible values)
see cmp_ports22.txt. Tests with all values in agreement:
- STS 3: 11/15 (BF param, LongestRun, OT, Universal differ); LongestRun and OT equal our corrected layer to 6 digits on all 5 files
- Johnston: 7/15 (Freq, Runs, Rank, FFT, Universal, CuSum, REV); NOT one random template
- NistRng: 3/15 (Freq, Runs, Rank); OT error
- Ang: 14/15 (NOT 1 of 148 templates, value equal to template 1)
- suite ref layer: 15/15 within 6.7e-16

## SP 800-90B, NIST Python program (2016 draft, last commit e078c9d, Apr. 2018)
| Part | Data | Python draft (s) | ea_* C++ (s) | suite (s) |
|---|---|---|---|---|
| non-IID | truerand_1bit | 195.1 | 0.8 | 31.7 |
| non-IID | truerand_8bit | 443.8 | 16.0 | 44.0 |
| restart | truerand_8bit | 0.2 (sanity check only) | 57.2 | 43.9 |
results: 1bit final 0.901968 vs ea_non_iid 0.829677 (5/10 estimators equal to printed digits: MCV, MultiMCW, Lag, MultiMMC, LZ78Y);
8bit final 5.78597 vs 7.233861 (draft maps Markov to 6 bits, no bit-string rule)

## Update 2026-12-01 afternoon
- Python draft non-IID, clean rerun on idle machine: truerand_1bit 193.5 s, truerand_8bit 457.3 s (same results 0.901968 / 5.78597). Used in paper v10.
- Python draft IID truerand_1bit: timeout at 7000 s with 67.57 % of 10,000 permutations (no early stopping in permutation_tests.py, loop range(10000)); projected ~10,400 s.
- Kim & Yeom (PeerJ CS 2021) Table 1: IID test 17 h Python vs 1 h 10 min C++ (8-bit GetTickCount source).
- Fast NIST STS (Sys et al.): repo sysox/NIST-STS-optimised only has README pointing to a release ZIP that is no longer available -> not measured.
