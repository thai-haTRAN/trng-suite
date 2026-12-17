# TRNG test report

| | |
| --- | --- |
| file | truerand_8bit.bin |
| sha256 | c7e56911d2657fa9b6e86c03d4477474d6ec698691c5f32d3918ec513713e3c3 |
| bits | 8000000 |
| bit_order | one 8-bit sample per byte, MSB first |
| date | 2026-11-19 08:11 |
| tool | trng_suite.py, Python 3.13.18, numpy 2.5.3 |

## SP 800-22r1a  (ref = NIST STS 2.1.2 bit-exact, fix = exact constants)
8 sequence(s) of 1000000 bits, alpha = 0.01.

Proportion bound (4.2.1) and uniformity P-value_T >= 1e-4 (4.2.2, from 55 sequences).
Tests with several p-values (sec. 5.7: each is a test of its own) show how many sub-tests
fall below the proportion bound against the number expected from a good generator.

| Test | seq. used | sub-tests | worst proportion ref | fix | min P_T ref | fix | ref | fix |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Frequency (monobit) | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Block frequency | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Cumulative sums | 8 | 2 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.15) | 0 below bound (exp. 0.15) |
| Runs | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Longest run of ones | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Binary matrix rank | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| DFT spectral | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Non-overlapping template | 8 | 148 | 0.8750 | 0.8750 | n<55 | n<55 | 10 below bound (exp. 11) | 10 below bound (exp. 11) |
| Overlapping template | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Maurer universal | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Approximate entropy | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Random excursions | 5 | 8 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.39) | 0 below bound (exp. 0.39) |
| Random excursions variant | 5 | 18 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.88) | 0 below bound (exp. 0.88) |
| Serial | 8 | 2 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.15) | 0 below bound (exp. 0.15) |
| Linear complexity | 8 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |

Proportion bound for 8 sequences: 0.8845.  Random excursions (variant) use only the sequences with J >= 500 cycles and the bound for their own count.

## SP 800-90B non-IID  (ea_non_iid v1.1.8 bit-exact)
1000000 samples of 8 bits, 256 distinct values (ea_non_iid -i -t).

| Estimator | H_original (bit/sample) | H_bitstring (bit/bit) |
| --- | --- | --- |
| MCV (6.3.1) | 7.865118 | 0.995722 |
| Collision (6.3.2) | - | 0.906354 |
| Markov (6.3.3) | - | 0.999466 |
| Compression (6.3.4) | - | 0.912496 |
| t-Tuple (6.3.5) | 7.865118 | 0.921623 |
| LRS (6.3.6) | 7.939199 | 0.977339 |
| MultiMCW (6.3.7) | 7.988580 | 0.996745 |
| Lag (6.3.8) | 7.939765 | 0.998540 |
| MultiMMC (6.3.9) | 7.926809 | 0.995687 |
| LZ78Y (6.3.10) | 7.926787 | 0.996690 |

H_original = 7.865118 (MCV (6.3.1)); H_bitstring = 0.906354 (Collision (6.3.2)), on 1000000 bits.

**H_min = min(H_original, 8 x H_bitstring) = 7.250830 bit/sample** (0.906354 bit/bit), set by H_bitstring x 8, Collision (6.3.2).
Collision, Markov and Compression run on binary data only (ea_non_iid), hence - in the H_original column.

## SP 800-90B IID track  (ea_iid v1.1.8 built without FMA: bit-exact; permutation counts identical for the same seed)
1000000 samples of 8 bit(s), 256 distinct values; raw mean 127.574886, median 128.

| Test | statistic | result |
| --- | --- | --- |
| Chi-square independence | T = 65643.3086, df = 65280, P = 0.1573 | pass |
| Chi-square goodness of fit | T = 2449.4756, df = 2295, P = 0.01252 | pass |
| Longest repeated substring | W = 4, P_col = 0.00390734, Pr(X >= 1) = 1 | pass |
| Permutation tests, 19 statistics | 454 shuffles | pass |

Shuffle seed (xoshiro256**, 4 x 64 bit): 20261119,1,2,3; give it to --seed to repeat the run.

MCV estimate: H_original = 7.865118, H_bitstring = 0.995722; assessed **H = 7.865118 bit/sample**.
All three tests pass: this sequential dataset shows no evidence against IID (sec. 3.1.2, item 2). The IID track also needs the submitter's IID claim and the restart row and column datasets to pass (items 1 and 3); only then does this H stand in for the non-IID H_min (sec. 3.1.3, 6.1).

## AIS 31 v3.0 T_irn
| Test | value | rule | result |
| --- | --- | --- | --- |
| T1 monobit | 9928 | 9655..10345 | pass |
| T2 poker | 11.31520 | 1.03 < t < 57.4 | pass |
| T3 MultiMMC | 0.99699 | >= 0.95 | pass |
| T4 LZ78Y | 0.99373 | >= 0.95 | pass |

T_irn **PASSED** (par. 908: one repetition allowed after a failure).

## Online tests on this data
Entropy claim H = 7.2508 bit/sample (SP 800-90B H_min of this file) for 8-bit samples; RCT and APT (W = 512) run on 1000000 samples, most frequent value 0.004124; the AIS 31 scheme runs on the 8000000-bit string, P(1) = 0.500169.

| Test | cutoff | observed alarms | expected, iid with measured frequencies | expected, worst case at the claim |
| --- | --- | --- | --- | --- |
| SP 800-90B RCT | 4 | 0 | 5.95e-02 | 6.04e-02 |
| SP 800-90B APT | 16 | 0 | 6.47e-06 | 3.53e-05 |

AIS 31 sec. 5.5.2 Scenario I: 7 online test suite(s) started (a complete suite is 1048576 bits; a suite stops at its first alarm and the next starts after the failing basic test); 7168 poker basic tests of 1024 bits evaluated; alarms ER1a 0, ER1b 0, ER2 0, ER3 0.
P(alarm by ER 1/2 per suite), exact: 3.55e-06 for an iid source with the measured P(1), 3.55e-06 for an ideal one (rounding half_even (AIS 31 par. 1317 does not specify)).

---
Passing these tests is a sanity check, not evidence of entropy (AIS 31 par. 889, 906).
