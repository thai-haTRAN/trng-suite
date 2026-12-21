# Measurements behind Sec. 5 of the paper (2026-12-03)

Machine: 2-core Xeon 2.1 GHz cloud VM, Python 3.13. NIST tools: SP800-90B_EntropyAssessment v1.1.8 (68ed165), STS 2.1.2.

## M1. STS class probabilities vs exact ones, ideal source (`sts_tables.py`, `sts_tables.json`)

Class counts drawn from Multinomial(N, pi_exact), 10^7 sequences of 10^6 bits per table; second level by exact binomial (proportion) and 5x10^6 MC draws (uniformity, fail if P_T < 1e-4).

| Test | Table | P(p<0.01), one sequence | Proportion rule fails, m=100 | m=1000 | Uniformity fails, m=1000 |
|---|---|---|---|---|---|
| Longest run (M=10^4, N=100) | STS | 0.01054 | 0.0217 | 0.0058 | 1.2e-4 |
| | exact | 0.01041 | 0.0209 | 0.0051 | 1.2e-4 |
| Overlapping template (M=1032, N=968) | STS (Poisson) | 0.01162 | 0.0297 | 0.0152 | 3.9e-4 |
| | exact | 0.00997 | 0.0182 | 0.0032 | 1.1e-4 |

- Longest run: the inexact table changes single-sequence and second-level verdicts negligibly at n = 10^6 (N = 100 blocks); it is detectable only in pooled tests (4000 sequences, p = 2.8e-3).
- Overlapping template: STS rejects an ideal sequence 16.5 % more often than with the exact table (1.16 % vs 1.00 %); the proportion rule at m = 1000 fails an ideal generator 4.7 times as often (1.52 % vs 0.32 %); uniformity rule 3.6 times as often.

## M2. Fig. 4 (<= 5, >= 9995) vs text (< 5, > 9995) of SP 800-90B 5.1

- Continuous statistic, no ties, uniform rank among 10,001 values: per statistic 12/10001 = 0.120 % vs 10/10001 = 0.100 % (figure rejects 20 % more often). Over 19 statistics if independent: 2.26 % vs 1.88 % per run.
- Empirical (seeded port, bit-exact with ea_iid): see M4.

## M3. Restart test with column dependence (`colsource.py`, `restart_*.txt`)

Rows IID uniform 8-bit; sample j after restart r repeats that after restart r-1 with probability c. ea_restart v1.1.8, one thread, H_I = 7.9.

| c | X_max / cutoff | ea_restart -i (IID track) | column chi2 independence | ea_restart -n (non-IID): H_r, H_c | verdict -n |
|---|---|---|---|---|---|
| 0.05 | 16 / 19 | PASS, H = 7.879 | p = 0.000000, printed "Failed chi square tests" | 7.334, 4.205 | pass, H = 4.205 |
| 0.10 | 19 / 19 | PASS, H = 7.859 | p = 0.000000, printed "Failed chi square tests" | 6.991, 3.266 | FAIL (min < H_I/2) |
| 0.15 | 20 / 19 | sanity check fails | | | |
| 0.25 | 23 / 19 | sanity check fails | | | |

- On the IID track, ea_restart prints the failed chi-square tests but still validates the source, because the IID verdicts do not enter the result (and the column permutation test reruns the rows). The same data on the non-IID track give H_c = 3.27 (c = 0.10) and fail. For c = 0.05 the IID track overstates the restart entropy by 7.88 / 4.20 = 1.9.

## M4. Seed dependence of the IID permutation test (`iid_seeds.py`, `seeds_*.jsonl`)

Seeded port (bit-exact with ea_iid, one thread), early stopping as in ea_iid, seeds k = 0..99.

| File | Runs | Rejected (Fig. 4 rule) | Rejected (text rule) | Mean shuffles | Closest statistic, tail fraction q | P(reject per seed) = P(Bin(10^4, q) <= 5) |
|---|---|---|---|---|---|---|
| normal | 100 | 0 | 0 | 432 | periodicity(8), 0.0139 | 9e-53 |
| truerand_8bit | 100 | 0 | 0 | 684 | periodicity(32), 0.0088 | 3e-31 |
| truerand_1bit | 100 | 0 | 0 | 1200 | periodicity(32), 0.0057 | 1e-18 |
| truerand_4bit | 94 (stopped by time limit) | 0 | 0 | 1621 | lenRunsMedian, 0.0037 | 5e-11 |

- On these four files the verdict never changes with the seed: the closest statistic lies at a tail fraction of 0.4-1.4 %, far from the 6/10,001 = 0.06 % boundary.
- The seed matters only for a file whose statistic lies near the boundary (tail fraction below about 0.1 %); for such a file, the verdict of ea_iid (seeded from /dev/urandom) is not repeatable. Over an ideal IID source, the analytic per-run rejection rate of M2 (about 2 %) is exactly this seed-dependent fraction.
- The reproducibility point rests on the seed not being recorded, not on frequent flips.

## M3, column dataset (2026-12-16)

`findings/restart_columns.py` on `col_0.05.bin` with the permutation test on the true column dataset: the row dataset passes all 19 statistics (183 shuffles); the column dataset fails 8 of 19 (numDirectionalRuns, numIncreasesDecreases, numRunsMedian, avgCollision, periodicity(1), periodicity(2), covariance(1), compression). Output: `restart_columns_c005.txt`.

## M3 on the NIST development branch (2026-12-17)

`ea_restart` built from commit 87c104d of usnistgov/SP800-90B_EntropyAssessment (line 791 fixed by commit 70cc7ba, issue 244), run as `ea_restart -i -v col_0.05.bin 8 7.9` with two threads: "Failed chi square tests", "Failed IID permutation tests" (columns fail the same 8 statistics as the suite), H_r = H_c = 7.878907, "Validation Test Passed". Output: `ea_restart_master_87c104d_c005.txt`.

## M3 against c (2026-12-17, Fig. 4)

`findings/restart_sweep.sh` for c = 0 to 0.15, `ea_restart -n` from commit 87c104d; outputs in `restart_sweep/`, summary with the IID-track MCV values and the true column min-entropy -log2(c + (1-c)/256) in `restart_sweep.json`. The IID track stays at 7.86 to 7.89 bits; the non-IID H_c follows the true value and fails the validation from c = 0.06. `findings/figures/findings_figs.py` draws Figs. 4 to 6.
