# TRNG test report

| | |
| --- | --- |
| file | ringOsc-nist.bin |
| sha256 | 7d37dc3795e9b2927beb779008d7f4b4630dd7f2c058a2b14cee9d41a658dd68 |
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
| Frequency (monobit) | 1 | 0.053607 | 0.053607 | pass | pass | 0.0e+00 |
| Block frequency | 1 | 0.000000 | 0.000000 | FAIL | FAIL | 0.0e+00 |
| Cumulative sums | 2 | 0.000244 | 0.000244 | 1 below 0.01 (exp. 0.02) | 1 below 0.01 (exp. 0.02) | 0.0e+00 |
| Runs | 1 | 0.000000 | 0.000000 | FAIL | FAIL | 0.0e+00 |
| Longest run of ones | 1 | 0.000000 | 0.000000 | FAIL | FAIL | 1.1e-269 |
| Binary matrix rank | 1 | 0.000000 | 0.000000 | FAIL | FAIL | 3.1e-59 |
| DFT spectral | 1 | 0.000000 | 0.000000 | FAIL | FAIL | 0.0e+00 |
| Non-overlapping template | 148 | 0.000000 | 0.000000 | 141 below 0.01 (exp. 1.5) | 141 below 0.01 (exp. 1.5) | 1.1e-16 |
| Overlapping template | 1 | 0.000000 | 0.000000 | FAIL | FAIL | 0.0e+00 |
| Maurer universal | 1 | 0.000000 | 0.000000 | FAIL | FAIL | 0.0e+00 |
| Approximate entropy | 1 | 0.000000 | 0.000000 | FAIL | FAIL | 0.0e+00 |
| Random excursions | - | - | - | no sequence with J >= 500 | | |
| Random excursions variant | - | - | - | no sequence with J >= 500 | | |
| Serial | 2 | 0.000000 | 0.000000 | 2 below 0.01 (exp. 0.02) | 2 below 0.01 (exp. 0.02) | 0.0e+00 |
| Linear complexity | 1 | 0.038125 | 0.037481 | pass | pass | 6.4e-04 |

## SP 800-90B non-IID  (ea_non_iid v1.1.8 bit-exact)
| Estimator | H (bit/bit) |
| --- | --- |
| MCV (6.3.1) | 0.993514 |
| Collision (6.3.2) | 0.126446 |
| Markov (6.3.3) | 0.257979 |
| Compression (6.3.4) | 0.159323 |
| t-Tuple (6.3.5) | 0.201709 |
| LRS (6.3.6) | 0.365799 |
| MultiMCW (6.3.7) | 0.290519 |
| Lag (6.3.8) | 0.251067 |
| MultiMMC (6.3.9) | 0.251069 |
| LZ78Y (6.3.10) | 0.251073 |

**H_min = 0.126446**, set by Collision (6.3.2).

## SP 800-90B IID track  (ea_iid v1.1.8 built without FMA: bit-exact; permutation counts identical for the same seed)
1000000 samples of 1 bit(s), 2 distinct values; raw mean 0.499035, median 0.5.

| Test | statistic | result |
| --- | --- | --- |
| Chi-square independence | T = 6626378.8267, df = 2046, P = 0 | FAIL |
| Chi-square goodness of fit | T = 81.0302, df = 9, P = 1.009e-13 | FAIL |
| Longest repeated substring | W = 103, P_col = 0.500002, Pr(X >= 1) = 5.421e-20 | FAIL |
| Permutation tests, 19 statistics | 10000 shuffles | FAIL: excursion, numDirectionalRuns, numIncreasesDecreases, numRunsMedian, lenRunsMedian, avgCollision, maxCollision, periodicity(1), periodicity(2), periodicity(8), periodicity(16), periodicity(32), covariance(1), covariance(2), covariance(16), compression |

Shuffle seed (xoshiro256**, 4 x 64 bit): 20261119,1,2,3; give it to --seed to repeat the run.

MCV estimate: H_original = 0.993514; assessed **H = 0.993514 bit/sample**.
Evidence against IID: this H does not apply and the non-IID track is used (sec. 3.1.2).

## AIS 31 v3.0 T_irn
skipped: need 2040000 bits, have 1000000

## Online tests on this data
Entropy claim H = 0.1264 bit/bit (SP 800-90B H_min of this file); measured P(1) = 0.499035 over 1000000 bits.

| Test | cutoff | observed alarms | expected, iid with measured P(1) | expected, worst case at the claim |
| --- | --- | --- | --- | --- |
| SP 800-90B RCT | 160 | 0 | 7.16e-43 | 6.82e-02 |
| SP 800-90B APT | 978 | 0 | 0.00e+00 | 6.76e-04 |

AIS 31 sec. 5.5.2 Scenario I needs 1048576 bits per online test suite; the file is shorter.
AIS 31 sec. 5.5.2 Scenario I: 0 online test suite(s) started (a complete suite is 1048576 bits; a suite stops at its first alarm and the next starts after the failing basic test); 0 poker basic tests of 1024 bits evaluated; alarms ER1a 0, ER1b 0, ER2 0, ER3 0.
P(alarm by ER 1/2 per suite), exact: 3.58e-06 for an iid source with the measured P(1), 3.55e-06 for an ideal one (rounding half_even (AIS 31 par. 1317 does not specify)).

---
Passing these tests is a sanity check, not evidence of entropy (AIS 31 par. 889, 906).
