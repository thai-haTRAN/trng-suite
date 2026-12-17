# TRNG test report

| | |
| --- | --- |
| file | truerand_4bit.bin |
| sha256 | 489bc841bb364ba86da70b1617138aef76b25dd9196ad669eef40c1441b6cb88 |
| bits | 4000000 |
| bit_order | one 4-bit sample per byte, MSB first |
| date | 2026-11-19 08:02 |
| tool | trng_suite.py, Python 3.13.18, numpy 2.5.3 |

## SP 800-22r1a  (ref = NIST STS 2.1.2 bit-exact, fix = exact constants)
4 sequence(s) of 1000000 bits, alpha = 0.01.

Proportion bound (4.2.1) and uniformity P-value_T >= 1e-4 (4.2.2, from 55 sequences).
Tests with several p-values (sec. 5.7: each is a test of its own) show how many sub-tests
fall below the proportion bound against the number expected from a good generator.

| Test | seq. used | sub-tests | worst proportion ref | fix | min P_T ref | fix | ref | fix |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Frequency (monobit) | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Block frequency | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Cumulative sums | 4 | 2 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.079) | 0 below bound (exp. 0.079) |
| Runs | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Longest run of ones | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Binary matrix rank | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| DFT spectral | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Non-overlapping template | 4 | 148 | 0.7500 | 0.7500 | n<55 | n<55 | 6 below bound (exp. 5.8) | 6 below bound (exp. 5.8) |
| Overlapping template | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Maurer universal | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Approximate entropy | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |
| Random excursions | 3 | 8 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.24) | 0 below bound (exp. 0.24) |
| Random excursions variant | 3 | 18 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.53) | 0 below bound (exp. 0.53) |
| Serial | 4 | 2 | 1.0000 | 1.0000 | n<55 | n<55 | 0 below bound (exp. 0.079) | 0 below bound (exp. 0.079) |
| Linear complexity | 4 | 1 | 1.0000 | 1.0000 | n<55 | n<55 | pass | pass |

Proportion bound for 4 sequences: 0.8408.  Random excursions (variant) use only the sequences with J >= 500 cycles and the bound for their own count.

## SP 800-90B non-IID  (ea_non_iid v1.1.8 bit-exact)
1000000 samples of 4 bits, 16 distinct values (ea_non_iid -i -t).

| Estimator | H_original (bit/sample) | H_bitstring (bit/bit) |
| --- | --- | --- |
| MCV (6.3.1) | 3.971194 | 0.995877 |
| Collision (6.3.2) | - | 0.912168 |
| Markov (6.3.3) | - | 0.999187 |
| Compression (6.3.4) | - | 0.858205 |
| t-Tuple (6.3.5) | 3.687754 | 0.916625 |
| LRS (6.3.6) | 3.934966 | 0.992149 |
| MultiMCW (6.3.7) | 3.992285 | 0.998332 |
| Lag (6.3.8) | 3.976271 | 0.998447 |
| MultiMMC (6.3.9) | 3.985263 | 0.996433 |
| LZ78Y (6.3.10) | 3.984277 | 0.999007 |

H_original = 3.687754 (t-Tuple (6.3.5)); H_bitstring = 0.858205 (Compression (6.3.4)), on 1000000 bits.

**H_min = min(H_original, 4 x H_bitstring) = 3.432819 bit/sample** (0.858205 bit/bit), set by H_bitstring x 4, Compression (6.3.4).
Collision, Markov and Compression run on binary data only (ea_non_iid), hence - in the H_original column.

## SP 800-90B IID track  (ea_iid v1.1.8 built without FMA: bit-exact; permutation counts identical for the same seed)
1000000 samples of 4 bit(s), 16 distinct values; raw mean 7.506358, median 8.

| Test | statistic | result |
| --- | --- | --- |
| Chi-square independence | T = 234.1250, df = 240, P = 0.5948 | pass |
| Chi-square goodness of fit | T = 161.5218, df = 135, P = 0.0595 | pass |
| Longest repeated substring | W = 9, P_col = 0.0625008, Pr(X >= 1) = 0.9993 | pass |
| Permutation tests, 19 statistics | 2461 shuffles | pass |

Shuffle seed (xoshiro256**, 4 x 64 bit): 20261119,1,2,3; give it to --seed to repeat the run.

MCV estimate: H_original = 3.971194, H_bitstring = 0.995877; assessed **H = 3.971194 bit/sample**.
All three tests pass: this sequential dataset shows no evidence against IID (sec. 3.1.2, item 2). The IID track also needs the submitter's IID claim and the restart row and column datasets to pass (items 1 and 3); only then does this H stand in for the non-IID H_min (sec. 3.1.3, 6.1).

## AIS 31 v3.0 T_irn
| Test | value | rule | result |
| --- | --- | --- | --- |
| T1 monobit | 10013 | 9655..10345 | pass |
| T2 poker | 15.89120 | 1.03 < t < 57.4 | pass |
| T3 MultiMMC | 0.99766 | >= 0.95 | pass |
| T4 LZ78Y | 0.99839 | >= 0.95 | pass |

T_irn **PASSED** (par. 908: one repetition allowed after a failure).

## Online tests on this data
Entropy claim H = 3.4328 bit/sample (SP 800-90B H_min of this file) for 4-bit samples; RCT and APT (W = 512) run on 1000000 samples, most frequent value 0.063134; the AIS 31 scheme runs on the 4000000-bit string, P(1) = 0.500143.

| Test | cutoff | observed alarms | expected, iid with measured frequencies | expected, worst case at the claim |
| --- | --- | --- | --- | --- |
| SP 800-90B RCT | 7 | 0 | 5.59e-02 | 9.48e-02 |
| SP 800-90B APT | 82 | 0 | 4.04e-11 | 2.75e-04 |

AIS 31 sec. 5.5.2 Scenario I: 3 online test suite(s) started (a complete suite is 1048576 bits; a suite stops at its first alarm and the next starts after the failing basic test); 3072 poker basic tests of 1024 bits evaluated; alarms ER1a 0, ER1b 0, ER2 0, ER3 0.
P(alarm by ER 1/2 per suite), exact: 3.55e-06 for an iid source with the measured P(1), 3.55e-06 for an ideal one (rounding half_even (AIS 31 par. 1317 does not specify)).

---
Passing these tests is a sanity check, not evidence of entropy (AIS 31 par. 889, 906).
