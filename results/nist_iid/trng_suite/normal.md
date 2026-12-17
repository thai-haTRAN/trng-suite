# TRNG test report

| | |
| --- | --- |
| file | normal.bin |
| sha256 | a70ce92a71b9b0c6dee80335ef570dea618631ee64cc735b033e9f402f14bc7d |
| bits | 8000000 |
| bit_order | one 8-bit sample per byte, MSB first |
| date | 2026-11-19 08:18 |
| tool | trng_suite.py, Python 3.13.18, numpy 2.5.3 |

## SP 800-22r1a  (ref = NIST STS 2.1.2 bit-exact, fix = exact constants)
8 sequence(s) of 1000000 bits, alpha = 0.01.

Proportion bound (4.2.1) and uniformity P-value_T >= 1e-4 (4.2.2, from 55 sequences).
Tests with several p-values (sec. 5.7: each is a test of its own) show how many sub-tests
fall below the proportion bound against the number expected from a good generator.

| Test | seq. used | sub-tests | worst proportion ref | fix | min P_T ref | fix | ref | fix |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Frequency (monobit) | 8 | 1 | 0.8750 | 0.8750 | n<55 | n<55 | FAIL | FAIL |
| Block frequency | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Cumulative sums | 8 | 2 | 0.8750 | 0.8750 | n<55 | n<55 | 1 below bound (exp. 0.15) | 1 below bound (exp. 0.15) |
| Runs | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Longest run of ones | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Binary matrix rank | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| DFT spectral | 8 | 1 | 0.7500 | 0.7500 | n<55 | n<55 | FAIL | FAIL |
| Non-overlapping template | 8 | 148 | 0.0000 | 0.0000 | n<55 | n<55 | 134 below bound (exp. 11) | 134 below bound (exp. 11) |
| Overlapping template | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Maurer universal | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Approximate entropy | 8 | 1 | 0.0000 | 0.0000 | n<55 | n<55 | FAIL | FAIL |
| Random excursions | 2 | 8 | 0.0000 | 0.0000 | n<55 | n<55 | 3 below bound (exp. 0.16) | 3 below bound (exp. 0.16) |
| Random excursions variant | 2 | 18 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.36) | 0 below bound (exp. 0.36) |
| Serial | 8 | 2 | 0.0000 | 0.0000 | n<55 | n<55 | 2 below bound (exp. 0.15) | 2 below bound (exp. 0.15) |
| Linear complexity | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |

Proportion bound for 8 sequences: 0.8845.  Random excursions (variant) use only the sequences with J >= 500 cycles and the bound for their own count.

## SP 800-90B non-IID  (ea_non_iid v1.1.8 bit-exact)
1000000 samples of 8 bits, 179 distinct values (ea_non_iid -i -t).

| Estimator | H_original (bit/sample) | H_bitstring (bit/bit) |
| --- | --- | --- |
| MCV (6.3.1) | 5.622155 | 0.994646 |
| Collision (6.3.2) | - | 1.000000 |
| Markov (6.3.3) | - | 0.990368 |
| Compression (6.3.4) | - | 0.512505 |
| t-Tuple (6.3.5) | 5.529118 | 0.775925 |
| LRS (6.3.6) | 6.105039 | 0.838097 |
| MultiMCW (6.3.7) | 5.668174 | 1.000000 |
| Lag (6.3.8) | 6.106223 | 0.995513 |
| MultiMMC (6.3.9) | 5.675758 | 0.688629 |
| LZ78Y (6.3.10) | 5.679164 | 0.986787 |

H_original = 5.529118 (t-Tuple (6.3.5)); H_bitstring = 0.512505 (Compression (6.3.4)), on 1000000 bits.

**H_min = min(H_original, 8 x H_bitstring) = 4.100041 bit/sample** (0.512505 bit/bit), set by H_bitstring x 8, Compression (6.3.4).
Collision, Markov and Compression run on binary data only (ea_non_iid), hence - in the H_original column.

## SP 800-90B IID track  (ea_iid v1.1.8 built without FMA: bit-exact; permutation counts identical for the same seed)
1000000 samples of 8 bit(s), 179 distinct values; raw mean 126.493376, median 90.

| Test | statistic | result |
| --- | --- | --- |
| Chi-square independence | T = 11031.5965, df = 11036, P = 0.51 | pass |
| Chi-square goodness of fit | T = 1304.8387, df = 1314, P = 0.566 | pass |
| Longest repeated substring | W = 6, P_col = 0.01409, Pr(X >= 1) = 0.98 | pass |
| Permutation tests, 19 statistics | 446 shuffles | pass |

Shuffle seed (xoshiro256**, 4 x 64 bit): 20261119,1,2,3; give it to --seed to repeat the run.

MCV estimate: H_original = 5.622155, H_bitstring = 0.994646; assessed **H = 5.622155 bit/sample**.
All three tests pass: this sequential dataset shows no evidence against IID (sec. 3.1.2, item 2). The IID track also needs the submitter's IID claim and the restart row and column datasets to pass (items 1 and 3); only then does this H stand in for the non-IID H_min (sec. 3.1.3, 6.1).

## AIS 31 v3.0 T_irn
| Test | value | rule | result |
| --- | --- | --- | --- |
| T1 monobit | 9896 | 9655..10345 | pass |
| T2 poker | 3335.43040 | 1.03 < t < 57.4 | FAIL |
| T3 MultiMMC | 0.68893 | >= 0.95 | FAIL |
| T4 LZ78Y | 0.99190 | >= 0.95 | pass |

T_irn **FAILED** (par. 908: one repetition allowed after a failure).

## Online tests on this data
Entropy claim H = 4.1000 bit/sample (SP 800-90B H_min of this file) for 8-bit samples; RCT and APT (W = 512) run on 1000000 samples, most frequent value 0.019943; the AIS 31 scheme runs on the 8000000-bit string, P(1) = 0.500823.

| Test | cutoff | observed alarms | expected, iid with measured frequencies | expected, worst case at the claim |
| --- | --- | --- | --- | --- |
| SP 800-90B RCT | 6 | 0 | 1.25e-03 | 3.70e-02 |
| SP 800-90B APT | 59 | 0 | 0.00e+00 | 1.52e-04 |

AIS 31 sec. 5.5.2 Scenario I: 6789 online test suite(s) started (a complete suite is 1048576 bits; a suite stops at its first alarm and the next starts after the failing basic test); 6789 poker basic tests of 1024 bits evaluated; alarms ER1a 6789, ER1b 0, ER2 0, ER3 0.
P(alarm by ER 1/2 per suite), exact: 3.57e-06 for an iid source with the measured P(1), 3.55e-06 for an ideal one (rounding half_even (AIS 31 par. 1317 does not specify)).

---
Passing these tests is a sanity check, not evidence of entropy (AIS 31 par. 889, 906).
