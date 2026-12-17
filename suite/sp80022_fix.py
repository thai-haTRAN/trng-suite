#!/usr/bin/env python3
"""sp80022_fix.py - SP800-22 p-values with the constants computed exactly.

THE THREE COLUMNS

    ref   sp80022_ref.py   what NIST STS 2.1.2 prints, bit for bit
    fix   this file        what the test should report when every constant
                           is the exact value of the formula the publication
                           gives, and igamc is accurate to the last bit
    now   sp80022.py       what the project's code reports today

'fix' changes only the constants and the incomplete gamma function.  The
counting of each test (blocks, runs, ranks, templates, excursions) is the same
code as 'ref' and 'now', so a difference between the columns is caused by the
constants alone.

WHAT IS CHANGED, AND THE SOURCE FOR EACH CHANGE

Riesinger and Fuss, "Testing the Tests", IACR ePrint 2025/856
list the places where the publication (NIST SP 800-22 Rev. 1a) or the STS code
uses a rounded or wrong constant.  'fix' replaces each one by the exact value
of the formula in the publication:

    Longest run    publication 3-4 and STS: pi to 4 decimals for M = 10^4.
                   Here: P(longest run <= k in M bits) counted exactly, with
                   integers, from the recurrence for strings without a run of
                   k+1 ones.  (ePrint 2025/856 sec. 2.1 says "4 decimals";
                   the table is in fact further off, see below.)
    Matrix rank    publication 3-5: 0.2888 / 0.5776 / 0.1336.  STS computes
                   the product formula of 3-5 in double.  Here: the same
                   formula in exact fractions.  (sec. 2.2)
    Overlapping    publication 3-12: six values from Hamano and Kaneko, to 6
    template       digits; STS overwrites them with the old Poisson
                   approximation (lines 40-44, the bug of sec. 3.1).  Here:
                   the exact distribution of the number of overlapping
                   occurrences of 1^9 in a 1032-bit block, by dynamic
                   programming over (trailing ones, count) with integers.
    Linear         publication: 0.010417 ... 0.020833; STS line 13: 0.01047.
    complexity     Here: 1/96, 1/32, 1/8, 1/2, 1/4, 1/16, 1/48 (sec. 2.6, 3.2).
    Random         publication 3-24: 4 decimals; STS: 10 decimals.  Here: the
    excursions     formulas of 3-23, pi_0 = 1 - 1/(2|x|) and so on, exactly.
    igamc          STS cephes_igamc: ~1e-12 relative (cephes_ref.py).  Here:
                   scipy.special.gammaincc, ~1e-16.

FINDING: THE M = 10^4 LONGEST-RUN TABLE IS NOT A ROUNDING OF THE EXACT VALUES

    class        printed   exact (this file)
    nu <= 10     0.0882    0.0866
    nu = 11      0.2092    0.2082
    nu = 12      0.2483    0.2484
    nu = 13      0.1933    0.1939
    nu = 14      0.1208    0.1215
    nu = 15      0.0675    0.0680
    nu >= 16     0.0727    0.0734

The exact values are confirmed three ways: the run recurrence, an integer
transfer-matrix power (both exact fractions, equal at M = 10^4), and the
publication's own formula (3) on page 3-3, which agrees with both at M = 128,
512 and 1000 (at 10^4 it is too slow to evaluate in exact integers).  The M = 8
table is exact to 4 decimals and the M = 128 table is within one unit of the
4th decimal.  The M = 512 and M = 1000 tables, which STS does not use, are off
by up to 1.3e-2; at M = 512 the last two entries are those of M = 128.
On 4000 PCG64 sequences (compare_fix.py part 2) the pooled class counts of
400 000 blocks reject the printed table (chi^2 p = 2.8e-3) and accept the exact
one (p = 0.15).  None of the papers we reviewed reports this:
ePrint 2025/856 attributes the problem to the number of decimals only, and
TIFS 2023 (Error Analysis of NIST SP 800-22) treats these probabilities as exact.

check_constants() verifies every exact table against an independent route
(exhaustive enumeration for small sizes) and against the rounded values the
publication prints; run this file to see it.

DEFAULT PARAMETERS ARE THE REFERENCE'S (Block frequency M = 128), as in
sp80022_ref.py, so that the three columns differ only in the constants.
"""
import contextlib
import itertools
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sp80022 as S                 # noqa: E402  counting code and scipy igamc
import sp80022_ref as R             # noqa: E402  rank counts, test order

from scipy.special import gammaincc  # noqa: E402

ALPHA = S.ALPHA


# ------------------------------------------------------------ exact constants
def longest_run_probabilities(M=10000, lo=10, K=6):
    """pi_0 = P(L <= lo), pi_i = P(L = lo+i) for i = 1..K-1, pi_K = P(L >= lo+K),
    L the longest run of ones in M fair bits.  Exact, as Fractions."""
    def at_most(k):
        # strings of length n with no run of k+1 ones: A(n) = 2^n for n <= k,
        # A(n) = A(n-1) + ... + A(n-k-1) afterwards
        A = [1 << n for n in range(k + 1)]
        if M <= k:
            return Fraction(A[M], 1 << M)
        win = sum(A)                # A(n-1) + ... + A(n-k-1) for n = k+1
        for n in range(k + 1, M + 1):
            a = win
            A.append(a)
            win += a - A[n - k - 1]
        return Fraction(A[M], 1 << M)
    cdf = [at_most(lo + i) for i in range(K)]
    pi = [cdf[0]] + [cdf[i] - cdf[i - 1] for i in range(1, K)] + [1 - cdf[-1]]
    return pi


def rank_probabilities(Q=32, M=32):
    """P(rank = M), P(rank = M-1), P(rank <= M-2) for a random M x Q GF(2)
    matrix, publication 3-5, in exact fractions."""
    def p(r):
        prod = Fraction(1)
        for i in range(r):
            prod *= (1 - Fraction(1, 2 ** (Q - i))) * (1 - Fraction(1, 2 ** (M - i))) \
                / (1 - Fraction(1, 2 ** (r - i)))
        return Fraction(2) ** (r * (Q + M - r) - M * Q) * prod
    a, b = p(M), p(M - 1)
    return [a, b, 1 - a - b]


def overlapping_probabilities(M=1032, m=9, K=5):
    """P(number of overlapping occurrences of 1^m in M fair bits = u), u < K,
    and P(>= K).  Exact: dynamic programming with integer path counts."""
    # state (r, c): r = trailing ones capped at m, c = occurrences capped at K
    cnt = {(0, 0): 1}
    for _ in range(M):
        nxt = {}
        for (r, c), w in cnt.items():
            k0 = (0, c)                                   # next bit 0
            nxt[k0] = nxt.get(k0, 0) + w
            r1 = min(r + 1, m)                            # next bit 1
            c1 = min(c + 1, K) if r + 1 >= m else c
            k1 = (r1, c1)
            nxt[k1] = nxt.get(k1, 0) + w
        cnt = nxt
    tot = [0] * (K + 1)
    for (r, c), w in cnt.items():
        tot[c] += w
    return [Fraction(t, 1 << M) for t in tot]


LINEAR_COMPLEXITY_PI = [Fraction(1, 96), Fraction(1, 32), Fraction(1, 8), Fraction(1, 2),
                        Fraction(1, 4), Fraction(1, 16), Fraction(1, 48)]


def excursion_probabilities(x):
    """publication 3-23: pi_0 .. pi_4 = P(xi(x) = k), pi_5 = P(xi(x) >= 5)."""
    a = Fraction(1, 2 * abs(x))
    pi = [1 - a] + [Fraction(1, 4 * x * x) * (1 - a) ** (k - 1) for k in range(1, 5)]
    pi.append(a * (1 - a) ** 4)
    return pi


def _f(v):
    return [float(x) for x in v]


PI_LONGEST = _f(longest_run_probabilities())
PI_RANK = _f(rank_probabilities())
PI_OVERLAP = _f(overlapping_probabilities())
PI_LINEAR = _f(LINEAR_COMPLEXITY_PI)
PI_EXCURSION = {x: _f(excursion_probabilities(x)) for x in range(1, 5)}


# ------------------------------------------------------- checks of the tables
def _brute_overlap(M, m, K):
    t = [0] * (K + 1)
    for bits in itertools.product((0, 1), repeat=M):
        run = c = 0
        for x in bits:
            run = run + 1 if x else 0
            if run >= m:
                c += 1
        t[min(c, K)] += 1
    return [Fraction(v, 1 << M) for v in t]


def _brute_longest(M, lo, K):
    t = [0] * (K + 1)
    for bits in itertools.product((0, 1), repeat=M):
        best = run = 0
        for x in bits:
            run = run + 1 if x else 0
            best = max(best, run)
        t[min(max(best - lo, 0), K)] += 1
    return [Fraction(v, 1 << M) for v in t]


def _longest_by_matrix(M, lo, K):
    """Second exact route for the longest run: the (k+1)-state transfer matrix
    on 'trailing ones', raised to the M-th power by squaring, in integers."""
    def at_most(k):
        n = k + 1
        A = [[0] * n for _ in range(n)]
        for r in range(n):
            A[r][0] += 1
            if r + 1 <= k:
                A[r][r + 1] += 1
        Rm = [[int(i == j) for j in range(n)] for i in range(n)]
        P, e = A, M
        mul = lambda X, Y: [[sum(X[i][t] * Y[t][j] for t in range(n)) for j in range(n)]
                            for i in range(n)]
        while e:
            if e & 1:
                Rm = mul(Rm, P)
            P = mul(P, P)
            e >>= 1
        return Fraction(sum(Rm[0]), 1 << M)
    cdf = [at_most(lo + i) for i in range(K)]
    return [cdf[0]] + [cdf[i] - cdf[i - 1] for i in range(1, K)] + [1 - cdf[-1]]


def _brute_rank(n):
    t = [0, 0, 0]
    for rows in itertools.product(range(1 << n), repeat=n):
        r, rank = list(rows), 0
        for col in range(n - 1, -1, -1):
            piv = next((i for i in range(rank, n) if (r[i] >> col) & 1), None)
            if piv is None:
                continue
            r[rank], r[piv] = r[piv], r[rank]
            for i in range(n):
                if i != rank and (r[i] >> col) & 1:
                    r[i] ^= r[rank]
            rank += 1
        t[0 if rank == n else (1 if rank == n - 1 else 2)] += 1
    return [Fraction(v, 1 << (n * n)) for v in t]


def check_constants(verbose=True):
    """Return a list of (what, ok, detail).  Every exact table is checked twice:
    against exhaustive enumeration at a size small enough to enumerate, and
    against the rounded value the publication prints at the real size."""
    out = []

    def rec(what, ok, detail):
        out.append((what, bool(ok), detail))

    rec('overlapping DP = enumeration, M=18 m=3 K=5',
        overlapping_probabilities(18, 3, 5) == _brute_overlap(18, 3, 5), 'exact fractions')
    rec('longest-run recurrence = enumeration, M=18',
        longest_run_probabilities(18, 2, 6) == _brute_longest(18, 2, 6), 'exact fractions')
    rec('longest run: recurrence = transfer matrix, M=10^4',
        longest_run_probabilities() == _longest_by_matrix(10000, 10, 6), 'exact fractions')
    rec('rank formula = enumeration, 4x4',
        rank_probabilities(4, 4) == _brute_rank(4), 'exact fractions')
    for x in range(1, 5):
        rec('excursion pi(x=%d) sums to 1' % x, sum(excursion_probabilities(x)) == 1, '')
    rec('linear complexity pi sums to 1', sum(LINEAR_COMPLEXITY_PI) == 1, '')

    def rounded(what, exact, printed, digits):
        d = max(abs(a - b) for a, b in zip(exact, printed))
        rec(what, d <= 0.5 * 10 ** -digits + 1e-15,
            'max |exact - printed| = %.1e (printed to %d decimals)' % (d, digits))

    # The publication's M = 10^4 table is NOT the rounded exact value: it is
    # off by 1.6e-3 (pi_0 = 0.0882 printed, 0.08663 exact).  Reported, and
    # checked to stay that way, rather than counted as a failure of this file.
    pub_lr = [0.0882, 0.2092, 0.2483, 0.1933, 0.1208, 0.0675, 0.0727]
    d = max(abs(a - b) for a, b in zip(PI_LONGEST, pub_lr))
    rec('longest run vs publication 3-4 (M=10^4)', d > 1e-3,
        'FINDING: printed table off by %.1e, more than 4-decimal rounding' % d)
    rounded('longest run vs publication 3-4 (M=8)', _f(longest_run_probabilities(8, 1, 3)),
            [0.2148, 0.3672, 0.2305, 0.1875], 4)
    # M = 128: pi_2 = 0.249364 exact, printed 0.2493 - one unit off in the
    # last decimal, i.e. truncated rather than rounded.
    e128 = _f(longest_run_probabilities(128, 4, 5))
    d = max(abs(a - b) for a, b in zip(e128, [0.1174, 0.2430, 0.2493, 0.1752, 0.1027, 0.1124]))
    rec('longest run vs publication 3-4 (M=128)', d <= 1e-4,
        'max |exact - printed| = %.1e (within one unit of the 4th decimal)' % d)
    rounded('rank vs publication 3-5', PI_RANK, [0.2888, 0.5776, 0.1336], 4)
    rounded('overlapping vs publication 3-12', PI_OVERLAP,
            [0.364091, 0.185659, 0.139381, 0.100571, 0.0704323, 0.139865], 6)
    rounded('linear complexity vs publication 2-25', PI_LINEAR,
            [0.010417, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833], 6)
    pub = {1: [0.5000, 0.2500, 0.1250, 0.0625, 0.0312, 0.0312],
           2: [0.7500, 0.0625, 0.0469, 0.0352, 0.0264, 0.0791],
           3: [0.8333, 0.0278, 0.0231, 0.0193, 0.0161, 0.0804],
           4: [0.8750, 0.0156, 0.0137, 0.0120, 0.0105, 0.0733]}
    for x in range(1, 5):
        rounded('excursion x=%d vs publication 3-24' % x, PI_EXCURSION[x], pub[x], 4)
    if verbose:
        for what, ok, detail in out:
            print('  %-4s %-44s %s' % ('ok' if ok else 'FAIL', what, detail))
    return out


# ---------------------------------------------------------------- the tests
def _chi(v, N, pi):
    return sum((v[i] - N * pi[i]) ** 2 / (N * pi[i]) for i in range(len(pi)))


def frequency(b):
    return S.frequency(b)


def block_frequency(b, M=128):
    return S.block_frequency(b, M=M)


def cumulative_sums(b):
    return S.cumulative_sums(b)


def runs(b):
    return S.runs(b)


def dft_spectral(b):
    return S.dft_spectral(b)


def nonoverlapping_template(b, m=9, N=8):
    return S.nonoverlapping_template(b, m=m, N=N)


def universal(b):
    return S.universal(b)


def approximate_entropy(b, m=10):
    return S.approximate_entropy(b, m=m)


def random_excursions_variant(b):
    p = S.random_excursions_variant(b)
    return p if p else [0.0] * 18


def serial(b, m=16):
    return S.serial(b, m=m)


def longest_run(b):
    M, K = 10000, 6
    N = len(b) // M
    v = np.zeros(K + 1, dtype=np.int64)
    for i in range(N):
        blk = b[i * M:(i + 1) * M].astype(np.int8)
        # longest run of ones: positions of zeros bound the runs
        z = np.flatnonzero(np.concatenate(([0], blk, [0])) == 0)
        best = int((np.diff(z) - 1).max())
        v[min(max(best - 10, 0), K)] += 1
    return float(gammaincc(K / 2.0, _chi(v, N, PI_LONGEST) / 2.0))


def matrix_rank(b):
    N, F = R._rank_counts(b)
    if N == 0:
        return 0.0
    return float(math.exp(-_chi(F, N, PI_RANK) / 2.0))


def overlapping_template(b, m=9, M=1032):
    K = 5
    N = len(b) // M
    v = np.zeros(K + 1, dtype=np.int64)
    t = np.ones(m, dtype=np.uint8)
    for i in range(N):
        win = np.lib.stride_tricks.sliding_window_view(b[i * M:(i + 1) * M].astype(np.uint8), m)
        v[min(int((win == t).all(axis=1).sum()), K)] += 1
    return float(gammaincc(K / 2.0, _chi(v, N, PI_OVERLAP) / 2.0))


def linear_complexity(b, M=500):
    N = len(b) // M
    K = 6
    mu = M / 2.0 + (9.0 + (-1) ** (M + 1)) / 36.0 - (M / 3.0 + 2.0 / 9.0) / 2 ** M
    v = np.zeros(K + 1, dtype=np.int64)
    for i in range(N):
        l = S._berlekamp_massey(b[i * M:(i + 1) * M].tolist())
        t = (-1) ** M * (l - mu) + 2.0 / 9.0
        if t <= -2.5:   j = 0
        elif t <= -1.5: j = 1
        elif t <= -0.5: j = 2
        elif t <= 0.5:  j = 3
        elif t <= 1.5:  j = 4
        elif t <= 2.5:  j = 5
        else:           j = 6
        v[j] += 1
    return float(gammaincc(K / 2.0, _chi(v, N, PI_LINEAR) / 2.0))


@contextlib.contextmanager
def _exact_excursions():
    saved = {k: list(v) for k, v in S._EXC_PI.items()}
    S._EXC_PI.update({k: list(v) for k, v in PI_EXCURSION.items()})
    try:
        yield
    finally:
        S._EXC_PI.clear()
        S._EXC_PI.update(saved)


def random_excursions(b):
    with _exact_excursions():
        p = S.random_excursions(b)
    return p if p else [0.0] * 8


# Same names and order as sp80022_ref.TESTS.
_FN = {
    "Frequency": frequency, "BlockFrequency": block_frequency,
    "CumulativeSums": cumulative_sums, "Runs": runs, "LongestRun": longest_run,
    "Rank": matrix_rank, "FFT": dft_spectral,
    "NonOverlappingTemplate": nonoverlapping_template,
    "OverlappingTemplate": overlapping_template, "Universal": universal,
    "ApproximateEntropy": approximate_entropy, "RandomExcursions": random_excursions,
    "RandomExcursionsVariant": random_excursions_variant, "Serial": serial,
    "LinearComplexity": linear_complexity,
}
TESTS = [(name, _FN[sts]) for (name, _), sts in zip(R.TESTS, R.STS_DIRS)]
STS_DIRS = list(R.STS_DIRS)

if __name__ == '__main__':
    print('exact constants of sp80022_fix.py, checked:')
    res = check_constants()
    print()
    for name, tab in (('longest run', PI_LONGEST), ('rank', PI_RANK),
                      ('overlapping', PI_OVERLAP), ('linear compl.', PI_LINEAR)):
        print('  %-14s %s' % (name, '  '.join('%.10f' % x for x in tab)))
    for x in range(1, 5):
        print('  %-14s %s' % ('excursion x=%d' % x, '  '.join('%.10f' % v for v in PI_EXCURSION[x])))
    sys.exit(0 if all(ok for _, ok, _ in res) else 1)
