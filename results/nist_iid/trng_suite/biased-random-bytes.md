# TRNG test report

| | |
| --- | --- |
| file | biased-random-bytes.bin |
| sha256 | 146bd7497d8e2d61a6e8559c9342ee79f6005a390ee4d776ba43500d00eb508d |
| bits | 8000000 |
| bit_order | one 8-bit sample per byte, MSB first |
| date | 2026-11-19 08:15 |
| tool | trng_suite.py, Python 3.13.18, numpy 2.5.3 |

## SP 800-22r1a  (ref = NIST STS 2.1.2 bit-exact, fix = exact constants)
8 sequence(s) of 1000000 bits, alpha = 0.01.

Proportion bound (4.2.1) and uniformity P-value_T >= 1e-4 (4.2.2, from 55 sequences).
Tests with several p-values (sec. 5.7: each is a test of its own) show how many sub-tests
fall below the proportion bound against the number expected from a good generator.

| Test | seq. used | sub-tests | worst proportion ref | fix | min P_T ref | fix | ref | fix |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Frequency (monobit) | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Block frequency | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Cumulative sums | 8 | 2 | 0.0000 | 0.0000 | n<55 | n<55 | 2 below bound (exp. 0.15) | 2 below bound (exp. 0.15) |
| Runs | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Longest run of ones | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Binary matrix rank | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| DFT spectral | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Non-overlapping template | 8 | 148 | 0.0000 | 0.0000 | n<55 | n<55 | 148 below bound (exp. 11) | 148 below bound (exp. 11) |
| Overlapping template | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Maurer universal | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Approximate entropy | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Random excursions | 0 | | no sequence with J >= 500 | | | | | |
| Random excursions variant | 0 | | no sequence with J >= 500 | | | | | |
| Serial | 8 | 2 | 0.0000 | 0.0000 | n<55 | n<55 | 2 below bound (exp. 0.15) | 2 below bound (exp. 0.15) |
| Linear complexity | 8 | 1 | 0.8750 | 0.8750 | n<55 | n<55 | FAIL | FAIL |

Proportion bound for 8 sequences: 0.8845.  Random excursions (variant) use only the sequences with J >= 500 cycles and the bound for their own count.

## SP 800-90B non-IID  (ea_non_iid v1.1.8 bit-exact)
1000000 samples of 8 bits, 256 distinct values (ea_non_iid -i -t).

| Estimator | H_original (bit/sample) | H_bitstring (bit/bit) |
| --- | --- | --- |
| MCV (6.3.1) | 0.319651 | 0.152300 |
| Collision (6.3.2) | - | 0.072609 |
| Markov (6.3.3) | - | 0.092456 |
| Compression (6.3.4) | - | 0.063209 |
| t-Tuple (6.3.5) | 0.291160 | 0.040470 |
| LRS (6.3.6) | 0.519281 | 0.083549 |
| MultiMCW (6.3.7) | 0.319646 | 0.056655 |
| Lag (6.3.8) | 0.466258 | 0.056813 |
| MultiMMC (6.3.9) | 0.320277 | 0.056655 |
| LZ78Y (6.3.10) | 0.321372 | 0.056655 |

H_original = 0.291160 (t-Tuple (6.3.5)); H_bitstring = 0.040470 (t-Tuple (6.3.5)), on 1000000 bits.

**H_min = min(H_original, 8 x H_bitstring) = 0.291160 bit/sample** (0.036395 bit/bit), set by H_original, t-Tuple (6.3.5).
Collision, Markov and Compression run on binary data only (ea_non_iid), hence - in the H_original column.

## SP 800-90B IID track  (ea_iid v1.1.8 built without FMA: bit-exact; permutation counts identical for the same seed)
1000000 samples of 8 bit(s), 256 distinct values; raw mean 25.510265, median 0.

| Test | statistic | result |
| --- | --- | --- |
| Chi-square independence | T = 4116.6134, df = 4127, P = 0.5426 | pass |
| Chi-square goodness of fit | T = 2258.5700, df = 2295, P = 0.7022 | pass |
| Longest repeated substring | W = 71, P_col = 0.640531, Pr(X >= 1) = 0.009147 | pass |
| Permutation tests, 19 statistics | 321 shuffles | pass |

Shuffle seed (xoshiro256**, 4 x 64 bit): 20261119,1,2,3; give it to --seed to repeat the run.

MCV estimate: H_original = 0.319651, H_bitstring = 0.152300; assessed **H = 0.319651 bit/sample**.
All three tests pass: this sequential dataset shows no evidence against IID (sec. 3.1.2, item 2). The IID track also needs the submitter's IID claim and the restart row and column datasets to pass (items 1 and 3); only then does this H stand in for the non-IID H_min (sec. 3.1.3, 6.1).

## AIS 31 v3.0 T_irn
| Test | value | rule | result |
| --- | --- | --- | --- |
| T1 monobit | 1888 | 9655..10345 | FAIL |
| T2 poker | 48168.09600 | 1.03 < t < 57.4 | FAIL |
| T3 MultiMMC | 0.05666 | >= 0.95 | FAIL |
| T4 LZ78Y | 0.06854 | >= 0.95 | FAIL |

T_irn **FAILED** (par. 908: one repetition allowed after a failure).

## Online tests on this data
Entropy claim H = 0.2912 bit/sample (SP 800-90B H_min of this file) for 8-bit samples; RCT and APT (W = 512) run on 1000000 samples, most frequent value 0.800234; the AIS 31 scheme runs on the 8000000-bit string, P(1) = 0.100164.

| Test | cutoff | observed alarms | expected, iid with measured frequencies | expected, worst case at the claim |
| --- | --- | --- | --- | --- |
| SP 800-90B RCT | 70 | 1 | 3.36e-02 | 1.34e-01 |
| SP 800-90B APT | 459 | 0 | 5.76e-06 | 8.86e-04 |

AIS 31 sec. 5.5.2 Scenario I: 6789 online test suite(s) started (a complete suite is 1048576 bits; a suite stops at its first alarm and the next starts after the failing basic test); 6789 poker basic tests of 1024 bits evaluated; alarms ER1a 6789, ER1b 0, ER2 0, ER3 0.
P(alarm by ER 1/2 per suite), exact: 1.00e+00 for an iid source with the measured P(1), 3.55e-06 for an ideal one (rounding half_even (AIS 31 par. 1317 does not specify)).

---
Passing these tests is a sanity check, not evidence of entropy (AIS 31 par. 889, 906).
