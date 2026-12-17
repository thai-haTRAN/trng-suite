#!/usr/bin/env python3
"""compare_fix.py - what the 'fix' column changes, and whether it is right.

    python compare_fix.py                   part 1 only (STS sample files, ~1 min)
    python compare_fix.py --mc 1000         part 1, then part 2 on 1000 sequences
    python compare_fix.py --mc 1000 --only-mc --jobs 4

PART 1 - THE SAME DATA, THREE COLUMNS

On the five STS sample files (10^6 bits each), for every SP800-22 test:
max |fix - ref| and max |now - ref| over the p-values, and whether the
decision at alpha = 0.01 changes anywhere.  'ref' is sp80022_ref.py (bit-exact
with STS 2.1.2, see verify_ref.py), 'fix' is sp80022_fix.py, 'now' is
sp80022.py with Block frequency M = 128.

PART 2 - WHICH CONSTANTS ARE RIGHT

A difference between columns says nothing about which column is correct.
SP800-22 sec. 4.2 gives the criterion: on many sequences from a good
generator the p-values of a test must be uniform on [0, 1].  Part 2 draws
--mc sequences of 10^6 bits from numpy's PCG64 (seed --seed + i, so the run
is reproducible), computes the counts of the five tests whose constants
differ ONCE per sequence, and turns the same counts into three p-values with
the three sets of constants.  For each column it reports the proportion of
p-values >= 0.01 and the uniformity P-value_T of sec. 4.2.2 (10 bins,
igamc(9/2, chi^2/2)); the publication calls a test uniform when
P-value_T >= 0.0001.

Before the loop, part 2 checks on three sequences that its p-values from
counts equal the p-values of the three modules' own functions to 1e-12 (a
few ulp differ between np.exp and math.exp), so that what it reports is what
those functions would report.

Random excursions: a sequence with fewer than 500 cycles is excluded, as the
publication does (sec. 2.14.7); the eight states are pooled.

RESULT OF 2026-11-09 (4000 sequences, compare_fix_2026-11-09.txt)

    p-value uniformity and proportion: every column passes for all five
    tests; 4000 sequences are too few for sec. 4.2 to see these constants.
    Pooled counts:
      Overlapping template  ref (STS Poisson pi) rejected, p = 5.2e-72;
                            fix and now (Hamano-Kaneko / exact) p = 5.6e-2
      Longest run           ref and now (printed table) p = 2.8e-3;
                            fix (exact) p = 0.15
      Rank, Linear compl.   all columns accepted; the differences (3.6e-5,
                            5.3e-5 in pi) are below what 4e6 blocks resolve
      Random excursions     ALL columns give p ~ 2.7e-5 in the worst of the
                            eight states, so the constants are not the cause.
                            Answered 2026-11-10 in re_finite_n.py: a finite-n
                            effect (long cycles rarely fit in n steps), the
                            class-5 deficit falls like n^(-1/2), -0.5 % at
                            n = 10^6; i.i.d. cycles accept the exact pi_k(x).
"""
import argparse
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from scipy.special import gammaincc  # noqa: E402

ALPHA = 0.01
STATES = (-4, -3, -2, -1, 1, 2, 3, 4)


# ------------------------------------------------------------------ part 1
def part1():
    import verify_ref as V
    import sp80022 as S
    import sp80022_ref as R
    import sp80022_fix as F
    now = {"Frequency": lambda b: [S.frequency(b)],
           "BlockFrequency": lambda b: [S.block_frequency(b, M=128)],
           "CumulativeSums": S.cumulative_sums, "Runs": lambda b: [S.runs(b)],
           "LongestRun": lambda b: [S.longest_run(b)], "Rank": lambda b: [S.matrix_rank(b)],
           "FFT": lambda b: [S.dft_spectral(b)],
           "NonOverlappingTemplate": S.nonoverlapping_template,
           "OverlappingTemplate": lambda b: [S.overlapping_template(b)],
           "Universal": lambda b: [S.universal(b)],
           "ApproximateEntropy": lambda b: [S.approximate_entropy(b)],
           "RandomExcursions": lambda b: S.random_excursions(b) or [0.0] * 8,
           "RandomExcursionsVariant": lambda b: S.random_excursions_variant(b) or [0.0] * 18,
           "Serial": S.serial, "LinearComplexity": lambda b: [S.linear_complexity(b)]}
    agg = {}
    for s in V.STS_SETS:
        try:
            b = V.load_set(s)
        except V.Missing as e:
            print('  %-8s MISSING  %s' % (s, e))
            return 2
        for (name, fr), (_, ff), sts in zip(R.TESTS, F.TESTS, R.STS_DIRS):
            pr = np.ravel(fr(b)).astype(float)
            pf = np.ravel(ff(b)).astype(float)
            pn = np.ravel(now[sts](b)).astype(float)
            g = agg.setdefault(name, [0.0, 0.0, 0, 0, 0])
            g[0] = max(g[0], float(np.abs(pf - pr).max()))
            g[1] = max(g[1], float(np.abs(pn - pr).max()))
            g[2] += int(((pf >= ALPHA) != (pr >= ALPHA)).sum())
            g[3] += int(((pn >= ALPHA) != (pr >= ALPHA)).sum())
            g[4] += pr.size
    print('PART 1  five STS sample files, 10^6 bits each')
    print('  %-28s %10s %10s   %s' % ('test', '|fix-ref|', '|now-ref|', 'decisions changed (fix / now, of n)'))
    for name, (df, dn, cf, cn, n) in agg.items():
        print('  %-28s %10.1e %10.1e   %d / %d of %d' % (name, df, dn, cf, cn, n))
    print()
    return 0


# ------------------------------------------------------------------ part 2
def _counts(b):
    """Counts of the five tests whose constants differ."""
    import sp80022 as S
    import sp80022_ref as R
    out = {}
    # longest run, M = 10^4, classes <= 10 .. >= 16
    M = 10000
    v = np.zeros(7, dtype=np.int64)
    for i in range(len(b) // M):
        z = np.flatnonzero(np.concatenate(([0], b[i * M:(i + 1) * M].astype(np.int8), [0])) == 0)
        v[min(max(int((np.diff(z) - 1).max()) - 10, 0), 6)] += 1
    out['LongestRun'] = v
    N, F = R._rank_counts(b)
    out['Rank'] = np.array(F)
    M, m = 1032, 9
    v = np.zeros(6, dtype=np.int64)
    t = np.ones(m, dtype=np.uint8)
    for i in range(len(b) // M):
        win = np.lib.stride_tricks.sliding_window_view(b[i * M:(i + 1) * M].astype(np.uint8), m)
        v[min(int((win == t).all(axis=1).sum()), 5)] += 1
    out['OverlappingTemplate'] = v
    M = 500
    mu = M / 2.0 + (9.0 + (-1) ** (M + 1)) / 36.0 - (M / 3.0 + 2.0 / 9.0) / 2 ** M
    v = np.zeros(7, dtype=np.int64)
    edges = (-2.5, -1.5, -0.5, 0.5, 1.5, 2.5)
    for i in range(len(b) // M):
        l = S._berlekamp_massey(b[i * M:(i + 1) * M].tolist())
        tt = (-1) ** M * (l - mu) + 2.0 / 9.0
        v[next((j for j, e in enumerate(edges) if tt <= e), 6)] += 1
    out['LinearComplexity'] = v
    s = np.cumsum(2 * b.astype(np.int64) - 1)
    s = np.concatenate(([0], s, [0]))
    J = int((s == 0).sum()) - 1
    if J >= 500:
        cyc = np.cumsum(s == 0) - 1
        ex = {}
        for x in STATES:
            per = np.bincount(cyc[s == x], minlength=J)[:J]
            ex[x] = np.bincount(np.minimum(per, 5), minlength=6)
        out['RandomExcursions'] = (J, ex)
    else:
        out['RandomExcursions'] = None
    return out


def _tables():
    """The three constant sets and igamc of each column."""
    import sp80022 as S
    import sp80022_ref as R
    import sp80022_fix as F
    import cephes_ref as CE
    p32, p31, p30 = R._rank_probabilities()
    lam = (1032 - 9 + 1) / 2.0 ** 9
    ov = [R._Pr(i, lam / 2.0) for i in range(5)]
    ov.append(1 - sum(ov))
    pub_lr = [0.0882, 0.2092, 0.2483, 0.1933, 0.1208, 0.0675, 0.0727]
    pub_ov = [0.364091, 0.185659, 0.139381, 0.100571, 0.070432, 0.139865]
    pub_lc = [0.010417, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833]
    return {
        'ref': dict(igamc=CE.igamc, LongestRun=pub_lr, Rank=[p32, p31, p30],
                    OverlappingTemplate=ov,
                    LinearComplexity=[0.01047, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833],
                    RandomExcursions={x: R._EXC_PI_STS[x] for x in range(1, 5)}),
        'fix': dict(igamc=lambda a, x: float(gammaincc(a, x)), LongestRun=F.PI_LONGEST,
                    Rank=F.PI_RANK, OverlappingTemplate=F.PI_OVERLAP,
                    LinearComplexity=F.PI_LINEAR, RandomExcursions=F.PI_EXCURSION),
        'now': dict(igamc=lambda a, x: float(gammaincc(a, x)), LongestRun=pub_lr,
                    Rank=[0.2888, 0.5776, 0.1336], OverlappingTemplate=pub_ov,
                    LinearComplexity=pub_lc,
                    RandomExcursions={k: v for k, v in S._EXC_PI.items() if k <= 4}),
    }


def _chi(v, N, pi):
    return sum((float(v[i]) - N * pi[i]) ** 2 / (N * pi[i]) for i in range(len(pi)))


def _pvalues(c, T):
    """{test: [p, ...]} from the counts c and one column's constants T."""
    g = T['igamc']
    out = {}
    v = c['LongestRun']
    out['LongestRun'] = [g(3.0, _chi(v, int(v.sum()), T['LongestRun']) / 2.0)]
    v = c['Rank']
    out['Rank'] = [math.exp(-_chi(v, int(v.sum()), T['Rank']) / 2.0)]
    v = c['OverlappingTemplate']
    out['OverlappingTemplate'] = [g(2.5, _chi(v, int(v.sum()), T['OverlappingTemplate']) / 2.0)]
    v = c['LinearComplexity']
    out['LinearComplexity'] = [g(3.0, _chi(v, int(v.sum()), T['LinearComplexity']) / 2.0)]
    if c['RandomExcursions'] is not None:
        J, ex = c['RandomExcursions']
        out['RandomExcursions'] = [g(2.5, _chi(ex[x], J, T['RandomExcursions'][abs(x)]) / 2.0)
                                   for x in STATES]
    else:
        out['RandomExcursions'] = []
    return out


MC_TESTS = ['LongestRun', 'Rank', 'OverlappingTemplate', 'LinearComplexity', 'RandomExcursions']


def _one(args):
    seed, = args
    b = (np.random.default_rng(seed).integers(0, 2, 10 ** 6, dtype=np.uint8))
    c = _counts(b)
    T = _tables()
    r = {col: _pvalues(c, T[col]) for col in ('ref', 'fix', 'now')}
    r['counts'] = c
    return r


def _selfcheck(seed):
    """p-values from counts must equal the modules' own functions."""
    import sp80022 as S
    import sp80022_ref as R
    import sp80022_fix as F
    b = np.random.default_rng(seed).integers(0, 2, 10 ** 6, dtype=np.uint8)
    got = _one((seed,))
    fr, ff = dict(zip(R.STS_DIRS, [f for _, f in R.TESTS])), dict(zip(F.STS_DIRS, [f for _, f in F.TESTS]))
    fn = {'LongestRun': lambda b: [S.longest_run(b)], 'Rank': lambda b: [S.matrix_rank(b)],
          'OverlappingTemplate': lambda b: [S.overlapping_template(b)],
          'LinearComplexity': lambda b: [S.linear_complexity(b)],
          'RandomExcursions': S.random_excursions}
    worst = 0.0
    for t in MC_TESTS:
        for col, f in (('ref', fr[t]), ('fix', ff[t]), ('now', fn[t])):
            want = [x for x in np.ravel(f(b))]
            if t == 'RandomExcursions' and not got[col][t]:
                want = []
            if len(want) != len(got[col][t]):
                return None
            if want:
                worst = max(worst, float(np.abs(np.array(want) - np.array(got[col][t])).max()))
    return worst


def _uniformity(p):
    """sec. 4.2.2: 10 bins, chi^2 with 9 degrees of freedom."""
    p = np.asarray(p)
    h = np.bincount(np.minimum((p * 10).astype(int), 9), minlength=10)
    e = p.size / 10.0
    return float(gammaincc(4.5, ((h - e) ** 2 / e).sum() / 2.0))


def part2(n, seed0, jobs):
    print('PART 2  %d sequences of 10^6 bits from PCG64, seeds %d .. %d' % (n, seed0, seed0 + n - 1))
    worst = [_selfcheck(seed0 + k) for k in range(3)]
    if any(w is None for w in worst) or max(worst) > 1e-12:
        print('  self-check FAILED: p-values from counts differ from the modules (%s)' % worst)
        return 1
    print('  self-check: p-values from counts = the three modules, max |delta| %.1e' % max(worst))
    t0 = time.time()
    if jobs > 1:
        from multiprocessing import Pool
        with Pool(jobs) as pool:
            res = pool.map(_one, [(seed0 + i,) for i in range(n)], chunksize=4)
    else:
        res = [_one((seed0 + i,)) for i in range(n)]
    print('  %.0f s\n' % (time.time() - t0))
    lo = 1 - ALPHA - 3 * math.sqrt(ALPHA * (1 - ALPHA) / n)
    print('  proportion >= 0.01 should be >= %.4f (sec. 4.2.1, for %d sequences)' % (lo, n))
    print('  P-value_T should be >= 0.0001 (sec. 4.2.2)\n')
    print('  %-22s %6s   %-21s %-21s %-21s' % ('test', 'n', 'ref: prop  P_T', 'fix: prop  P_T', 'now: prop  P_T'))
    rows = {}
    for t in MC_TESTS:
        line = []
        for col in ('ref', 'fix', 'now'):
            p = [x for r in res for x in r[col][t]]
            prop = float(np.mean(np.array(p) >= ALPHA))
            pt = _uniformity(p)
            rows[(t, col)] = (len(p), prop, pt)
            line.append('%.4f  %-11s' % (prop, ('%.1e' % pt) + (' NONU' if pt < 1e-4 else '')))
        print('  %-22s %6d   %s %s %s' % (t, rows[(t, 'ref')][0], *line))
    print('\n  NONU = not uniform by the publication\'s own criterion')
    _pooled(res)
    return 0


def _pooled(res):
    """Pool the class counts of all sequences and test them against each
    column's probabilities directly.  Far more blocks than any one sequence
    has, so a constant that is off by 1e-3 shows up here long before it moves
    the uniformity of the p-values."""
    T = _tables()
    df = {'LongestRun': 6, 'Rank': 2, 'OverlappingTemplate': 5, 'LinearComplexity': 6}
    print()
    print('  POOLED COUNTS against each column\'s probabilities: chi^2 p-value')
    print('  (a column whose constants are right gives a p-value that is not small)')
    print('  %-22s %10s   %10s %10s %10s' % ('test', 'blocks', 'ref', 'fix', 'now'))
    for t, k in df.items():
        v = np.sum([r['counts'][t] for r in res], axis=0)
        N = int(v.sum())
        ps = [float(gammaincc(k / 2.0, _chi(v, N, T[col][t]) / 2.0)) for col in ('ref', 'fix', 'now')]
        print('  %-22s %10d   %10.1e %10.1e %10.1e' % (t, N, *ps))
    ex = [r['counts']['RandomExcursions'] for r in res if r['counts']['RandomExcursions']]
    worst = {col: 1.0 for col in ('ref', 'fix', 'now')}
    J = sum(e[0] for e in ex)
    for x in STATES:
        v = np.sum([e[1][x] for e in ex], axis=0)
        for col in worst:
            worst[col] = min(worst[col], float(gammaincc(2.5, _chi(v, J, T[col]['RandomExcursions'][abs(x)]) / 2.0)))
    print('  %-22s %10d   %10.1e %10.1e %10.1e   (smallest of the 8 states)' % (
        'RandomExcursions', J, worst['ref'], worst['fix'], worst['now']))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--mc', type=int, default=0)
    ap.add_argument('--seed', type=int, default=20261109)
    ap.add_argument('--jobs', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--only-mc', action='store_true')
    a = ap.parse_args()
    st = 0
    if not a.only_mc:
        st = part1()
    if a.mc:
        st = max(st, part2(a.mc, a.seed, a.jobs))
    return st


if __name__ == '__main__':
    sys.exit(main())
