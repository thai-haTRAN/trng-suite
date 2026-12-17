# TRNG test report

| | |
| --- | --- |
| file | truerand_1bit.bin |
| sha256 | f9ea8832af4c4205f518845b264465800921688fc2c4d566fbc087664aeb2313 |
| bits | 1000000 |
| bit_order | one 1-bit sample per byte, MSB first |
| date | 2026-11-19 07:51 |
| tool | trng_suite.py, Python 3.13.18, numpy 2.5.3 |

## SP 800-22r1a  (ref = NIST STS 2.1.2 bit-exact, fix = exact constants)
1 sequence(s) of 1000000 bits, alpha = 0.01.

Tests with several p-values (sec. 5.7: each one is a test of its own) show how many
fall below 0.01 against the number expected from a random sequence.

| Test | p-values | min p ref | min p fix | ref | fix | max abs(ref-fix) |
| --- | --- | --- | --- | --- | --- | --- |
| Frequency (monobit) | 1 | 0.386490 | 0.386490 | pass | pass | 0.0e+00 |
| Block frequency | 1 | 0.697381 | 0.697381 | pass | pass | 3.3e-13 |
| Cumulative sums | 2 | 0.278262 | 0.278262 | 0 below 0.01 (exp. 0.02) | 0 below 0.01 (exp. 0.02) | 0.0e+00 |
| Runs | 1 | 0.853033 | 0.853033 | pass | pass | 0.0e+00 |
| Longest run of ones | 1 | 0.238196 | 0.224231 | pass | pass | 1.4e-02 |
| Binary matrix rank | 1 | 0.213251 | 0.213251 | pass | pass | 9.9e-15 |
| DFT spectral | 1 | 0.163062 | 0.163062 | pass | pass | 0.0e+00 |
| Non-overlapping template | 148 | 0.014337 | 0.014337 | 0 below 0.01 (exp. 1.5) | 0 below 0.01 (exp. 1.5) | 4.4e-16 |
| Overlapping template | 1 | 0.427417 | 0.373731 | pass | pass | 5.4e-02 |
| Maurer universal | 1 | 0.341262 | 0.341262 | pass | pass | 0.0e+00 |
| Approximate entropy | 1 | 0.695322 | 0.695322 | pass | pass | 6.7e-10 |
| Random excursions | - | - | - | no sequence with J >= 500 | | |
| Random excursions variant | - | - | - | no sequence with J >= 500 | | |
| Serial | 2 | 0.059629 | 0.059629 | 0 below 0.01 (exp. 0.02) | 0 below 0.01 (exp. 0.02) | 1.3e-12 |
| Linear complexity | 1 | 0.485972 | 0.489347 | pass | pass | 3.4e-03 |

## SP 800-90B non-IID  (ea_non_iid v1.1.8 bit-exact)
| Estimator | H (bit/bit) |
| --- | --- |
| MCV (6.3.1) | 0.995043 |
| Collision (6.3.2) | 0.900936 |
| Markov (6.3.3) | 0.998486 |
| Compression (6.3.4) | 0.829677 |
| t-Tuple (6.3.5) | 0.914226 |
| LRS (6.3.6) | 0.985818 |
| MultiMCW (6.3.7) | 0.996972 |
| Lag (6.3.8) | 0.998292 |
| MultiMMC (6.3.9) | 0.996660 |
| LZ78Y (6.3.10) | 0.997050 |

**H_min = 0.829677**, set by Compression (6.3.4).

## SP 800-90B IID track  (ea_iid v1.1.8 built without FMA: bit-exact; permutation counts identical for the same seed)
1000000 samples of 1 bit(s), 2 distinct values; raw mean 0.500433, median 0.5.

| Test | statistic | result |
| --- | --- | --- |
| Chi-square independence | T = 1959.9548, df = 2046, P = 0.9121 | pass |
| Chi-square goodness of fit | T = 10.3811, df = 9, P = 0.3205 | pass |
| Longest repeated substring | W = 39, P_col = 0.5, Pr(X >= 1) = 0.5973 | pass |
| Permutation tests, 19 statistics | 1500 shuffles | pass |

Shuffle seed (xoshiro256**, 4 x 64 bit): 20261119,1,2,3; give it to --seed to repeat the run.

MCV estimate: H_original = 0.995043; assessed **H = 0.995043 bit/sample**.
All three tests pass: this sequential dataset shows no evidence against IID (sec. 3.1.2, item 2). The IID track also needs the submitter's IID claim and the restart row and column datasets to pass (items 1 and 3); only then does this H stand in for the non-IID H_min (sec. 3.1.3, 6.1).

## AIS 31 v3.0 T_irn
skipped: need 2040000 bits, have 1000000

## Online tests on this data
Entropy claim H = 0.8297 bit/bit (SP 800-90B H_min of this file); measured P(1) = 0.500433 over 1000000 bits.

| Test | cutoff | observed alarms | expected, iid with measured P(1) | expected, worst case at the claim |
| --- | --- | --- | --- | --- |
| SP 800-90B RCT | 26 | 0 | 1.49e-02 | 1.41e-01 |
| SP 800-90B APT | 652 | 0 | 0.00e+00 | 5.37e-04 |

AIS 31 sec. 5.5.2 Scenario I needs 1048576 bits per online test suite; the file is shorter.
AIS 31 sec. 5.5.2 Scenario I: 0 online test suite(s) started (a complete suite is 1048576 bits; a suite stops at its first alarm and the next starts after the failing basic test); 0 poker basic tests of 1024 bits evaluated; alarms ER1a 0, ER1b 0, ER2 0, ER3 0.
P(alarm by ER 1/2 per suite), exact: 3.56e-06 for an iid source with the measured P(1), 3.55e-06 for an ideal one (rounding half_even (AIS 31 par. 1317 does not specify)).

---
Passing these tests is a sanity check, not evidence of entropy (AIS 31 par. 889, 906).
