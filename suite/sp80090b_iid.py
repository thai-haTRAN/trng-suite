#!/usr/bin/env python3
"""sp80090b_iid.py - the IID track of SP 800-90B, ported from ea_iid v1.1.8.

    python sp80090b_iid.py FILE [--word-size W] [--seed S] [--all-bits]

ea_iid (cpp/iid_main.cpp) does four things on a file of one sample per byte:

1. reads it as ea_non_iid does (shared/utils.h read_file_subset): word size
   from the highest bit set unless given, symbols masked to the word size and
   mapped down to 0 .. k-1, raw values kept for the excursion, covariance
   (non-binary) and compression statistics;
2. H_original = MCV estimate (6.3.1) on the symbols and, for k > 2,
   H_bitstring = MCV on the bit string (first 10^6 bits with -t);
   the assessed entropy is min(word size, H_original, W x H_bitstring);
3. three IID tests (5.1, 5.2): the chi-square independence and goodness-of-fit
   tests (iid/chi_square_tests.h, cephes igamc as shipped there, pass if both
   p-values >= 0.001), the length of the longest repeated substring test
   (shared/lrs_test.h, long double, pass if Pr(X >= 1) >= 0.001), and the
   permutation tests (iid/permutation_tests.h): 19 statistics on the data and
   on up to 10 000 Fisher-Yates shuffles; a statistic fails if the original
   value ranks in the top or bottom 5 + ties.

Every arithmetic step follows the C code, including calc_proportions adding
1/n once per sample (np.cumsum adds left to right, as the loop does) and the
128-bit multiply of randomRange64 (Lemire's method) driving xoshiro256**.

ea_iid seeds xoshiro256** from /dev/urandom and splits the 10 000 shuffles
over OpenMP threads, so its permutation counts differ from run to run.  This
port reproduces a run with one thread: given the same 4 x 64-bit seed it
draws the same shuffles and gives the same counts C[i][0..2].  iid_crosscheck.py
checks that against ea_iid built with a fixed seed and OMP_NUM_THREADS=1, and
checks everything deterministic (MCV, chi-square, LRS, the 19 unpermuted
statistics) against the unmodified ea_iid.

numba is used for the permutation statistics when installed.  A shuffle of
10^6 samples then takes about 0.3 s while the compression statistic is still
unsettled, most of it in bz2, and a few hundredths of a second after; as in
ea_iid, a settled statistic is no longer computed (bench_suite.py).  A file
whose compression statistic fails needs all 10 000 shuffles with bz2, about an
hour.  Without numba the same code runs as plain Python, correct but far slower.
"""
import argparse
import bz2
import math
import os
import struct
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

try:
    from numba import njit
    HAVE_NUMBA = True
except ImportError:                       # pragma: no cover
    HAVE_NUMBA = False

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

ZALPHA = 2.5758293035489008
MIN_SIZE = 1000000
PERMS = 10000
TEST_NAMES = ['excursion', 'numDirectionalRuns', 'lenDirectionalRuns', 'numIncreasesDecreases',
              'numRunsMedian', 'lenRunsMedian', 'avgCollision', 'maxCollision',
              'periodicity(1)', 'periodicity(2)', 'periodicity(8)', 'periodicity(16)', 'periodicity(32)',
              'covariance(1)', 'covariance(2)', 'covariance(8)', 'covariance(16)', 'covariance(32)',
              'compression']
DBL_EPSILON = 2.220446049250313e-16
DBL_MIN = 2.2250738585072014e-308


# ------------------------------------------------------------------ reading
class Data:
    pass


def read_data(raw, word_size=0):
    """read_file_subset: returns a Data with symbols (mapped), rawsymbols,
    bsymbols, word_size, alph_size, maxsymbol."""
    raw = np.asarray(raw, dtype=np.uint8)
    d = Data()
    mask_all = int(np.bitwise_or.reduce(raw)) if raw.size else 0
    i = 8
    curbit = 0x80
    while i > 0 and (mask_all & curbit) == 0:
        curbit >>= 1
        i -= 1
    if word_size == 0:
        word_size = i
    elif i > word_size:
        raise ValueError('data (%d bits) does not fit within %d bits' % (i, word_size))
    d.word_size = word_size
    d.rawsymbols = raw.copy()
    sym = raw & ((1 << word_size) - 1)
    d.maxsymbol = int(sym.max())
    vals = np.unique(sym)
    d.alph_size = int(vals.size)
    if word_size == 1:
        d.bsymbols = sym.copy()
    else:
        d.bsymbols = ((sym[:, None] >> np.arange(word_size - 1, -1, -1)) & 1).astype(np.uint8).ravel()
    if d.alph_size < d.maxsymbol + 1:
        table = np.zeros(256, dtype=np.uint8)
        table[vals] = np.arange(vals.size, dtype=np.uint8)
        sym = table[sym]
    d.symbols = sym.astype(np.uint8)
    d.len = int(raw.size)
    return d


def calc_stats(d):
    rawmean = int(d.rawsymbols.astype(np.int64).sum()) / float(d.len)
    if d.alph_size == 2:
        median = 0.5
    else:
        v = np.sort(d.symbols)
        half = d.len // 2
        median = float(v[half]) if d.len & 1 else (int(v[half]) + int(v[half - 1])) / 2.0
    return rawmean, median


def most_common(s, k=None):
    n = s.size
    mode = int(np.bincount(s).max())
    pmax = mode / float(n)
    ub = min(1.0, pmax + ZALPHA * math.sqrt(pmax * (1.0 - pmax) / (n - 1.0)))
    return -math.log2(ub), mode, pmax, ub


def calc_proportions(s, k):
    """p[x] += 1.0/n once per sample, in sample order (each p[x] sees its own
    additions in order; other symbols' additions do not touch it)."""
    n = s.size
    c = 1.0 / n
    cnt = np.bincount(s, minlength=k)
    return [float(np.cumsum(np.full(m, c))[-1]) if m else 0.0 for m in cnt]


# ------------------------------------------------------------- cephes (ea)
def _releq(A, B, maxabs=DBL_EPSILON, maxrel=DBL_EPSILON, maxulp=4):
    if math.isnan(A) or math.isnan(B):
        return False
    if A == B:
        return True
    if math.isinf(A) or math.isinf(B):
        return False
    absA, absB = abs(A), abs(B)
    if absA > absB:
        A, B, absA, absB = B, A, absB, absA
    diff = abs(B - A)
    if absA < DBL_MIN or diff < DBL_MIN or math.isinf(diff) or absB * maxrel < DBL_MIN:
        return diff <= maxabs
    if diff <= absB * maxrel:
        return True
    if math.copysign(1, A) != math.copysign(1, B):
        return False
    ai = struct.unpack('<Q', struct.pack('<d', absA))[0]
    bi = struct.unpack('<Q', struct.pack('<d', absB))[0]
    return bi - ai <= maxulp


MACHEP = 1.11022302462515654042E-16
MAXLOG = 7.09782712893383996732224E2
MAXNUM = 1.7976931348623158E308
PI = 3.14159265358979323846
BIG = 4.503599627370496e15
BIGINV = 2.22044604925031308085e-16
_A = [8.11614167470508450300E-4, -5.95061904284301438324E-4, 7.93650340457716943945E-4,
      -2.77777777730099687205E-3, 8.33333333333331927722E-2]
_B = [-1.37825152569120859100E3, -3.88016315134637840924E4, -3.31612992738871184744E5,
      -1.16237097492762307383E6, -1.72173700820839662146E6, -8.53555664245765465627E5]
_C = [-3.51815701436523470549E2, -1.70642106651881159223E4, -2.20528590553854454839E5,
      -1.13933444367982507207E6, -2.53252307177582951285E6, -2.01889141433532773231E6]
MAXLGM = 2.556348e305


def _polevl(x, coef, N):
    ans = coef[0]
    for i in range(1, N + 1):
        ans = ans * x + coef[i]
    return ans


def _p1evl(x, coef, N):
    ans = x + coef[0]
    for i in range(1, N):
        ans = ans * x + coef[i]
    return ans


def _lgam(x):
    if x < -34.0:
        raise ValueError('lgam of x < -34 not needed here')
    if x < 13.0:
        z = 1.0
        p = 0.0
        u = x
        while u >= 3.0:
            p -= 1.0
            u = x + p
            z *= u
        while u < 2.0:
            if _releq(u, 0.0):
                return MAXNUM
            z /= u
            p += 1.0
            u = x + p
        if z < 0.0:
            z = -z
        if _releq(u, 2.0):
            return math.log(z)
        p -= 2.0
        x = x + p
        p = x * _polevl(x, _B, 5) / _p1evl(x, _C, 6)
        return math.log(z) + p
    if x > MAXLGM:
        return MAXNUM
    q = (x - 0.5) * math.log(x) - x + math.log(math.sqrt(2 * PI))
    if x > 1.0e8:
        return q
    p = 1.0 / (x * x)
    if x >= 1000.0:
        q += ((7.9365079365079365079365e-4 * p - 2.7777777777777777777778e-3) * p
              + 0.0833333333333333333333) / x
    else:
        q += _polevl(p, _A, 4) / x
    return q


def _igam(a, x):
    if x <= 0 or a <= 0:
        return 0.0
    if x > 1.0 and x > a:
        return 1.0 - igamc(a, x)
    ax = a * math.log(x) - x - _lgam(a)
    if ax < -MAXLOG:
        return 0.0
    ax = math.exp(ax)
    r = a
    c = 1.0
    ans = 1.0
    while True:
        r += 1.0
        c *= x / r
        ans += c
        if not (c / ans > MACHEP):
            break
    return ans * ax / a


def igamc(a, x):
    if x <= 0 or a <= 0:
        return 1.0
    if x < 1.0 or x < a:
        return 1.0 - _igam(a, x)
    ax = a * math.log(x) - x - _lgam(a)
    if ax < -MAXLOG:
        return 0.0
    ax = math.exp(ax)
    y = 1.0 - a
    z = x + y + 1.0
    c = 0.0
    pkm2 = 1.0
    qkm2 = x
    pkm1 = x + 1.0
    qkm1 = z * x
    ans = pkm1 / qkm1
    while True:
        c += 1.0
        y += 1.0
        z += 2.0
        yc = y * c
        pk = pkm1 * z - pkm2 * yc
        qk = qkm1 * z - qkm2 * yc
        if not _releq(qk, 0.0):
            r = pk / qk
            t = abs((ans - r) / r)
            ans = r
        else:
            t = 1.0
        pkm2, pkm1, qkm2, qkm1 = pkm1, pk, qkm1, qk
        if abs(pk) > BIG:
            pkm2 *= BIGINV
            pkm1 *= BIGINV
            qkm2 *= BIGINV
            qkm1 *= BIGINV
        if not (t > MACHEP):
            break
    return ans * ax


def chi_square_pvalue(x, k):
    return igamc(k / 2.0, x / 2.0)


# --------------------------------------------------------------- chi-square
def _allocate_bins(e):
    """e: list of [tuple, expectation, bin] sorted by (expectation, tuple)."""
    bins = []
    cur_bin = 0
    cur = 0.0
    for ent in e:
        if cur >= 5.0:
            bins.append(cur)
            cur_bin += 1
            cur = 0.0
        ent[2] = cur_bin
        cur += ent[1]
    if cur_bin != 0 and cur < 5.0:
        i = len(e) - 1
        while e[i][2] == cur_bin:
            e[i][2] = cur_bin - 1
            i -= 1
        bins[cur_bin - 1] += cur
    else:
        bins.append(cur)
    return bins


def _calc_T(bins, o):
    T = 0.0
    for b, oo in zip(bins, o):
        T += (oo - b) ** 2 / b
    return T


def binary_chi_square_independence(s):
    n = s.size
    p1 = float(np.cumsum(s.astype(np.float64))[-1])
    p1 /= n
    p0 = 1.0 - p1
    min_p = min(p0, p1)
    m = 11
    while m > 1:
        if min_p ** m * (n // m) >= 5:
            break
        m -= 1
    if m < 2:
        return 0.0, 0
    bc = n // m
    blocks = s[:bc * m].reshape(bc, m).astype(np.int64)
    sym = (blocks << np.arange(m - 1, -1, -1)).sum(axis=1)
    occ = np.bincount(sym, minlength=1 << m)
    T = 0.0
    for i in range(1 << m):
        w = bin(i).count('1')
        e = (p1 ** w) * (p0 ** (m - w)) * bc
        T += (int(occ[i]) - e) ** 2 / e
    return T, 2 ** m - 2


def chi_square_independence(s, k):
    n = s.size
    p = calc_proportions(s, k)
    half = math.floor(n * 0.5)
    e = [[i * k + j, p[i] * p[j] * half, -1] for i in range(k) for j in range(k)]
    e.sort(key=lambda t: (t[1], t[0]))
    bins = _allocate_bins(e)
    e.sort(key=lambda t: t[0])
    binof = np.array([t[2] for t in e], dtype=np.int64)
    pairs = s[:(n // 2) * 2].reshape(-1, 2).astype(np.int64)
    idx = pairs[:, 0] * k + pairs[:, 1]
    o = np.bincount(binof[idx], minlength=len(bins))
    return _calc_T(bins, [int(x) for x in o]), len(bins) - k


def binary_goodness_of_fit(s):
    n = s.size
    sub = n // 10
    ones = int(s.sum())
    p = ones / float(n)
    T = 0.0
    e0 = (1.0 - p) * sub
    e1 = p * sub
    for i in range(10):
        o1 = int(s[i * sub:(i + 1) * sub].sum())
        o0 = sub - o1
        T += ((o0 - e0) ** 2 / e0) + ((o1 - e1) ** 2 / e1)
    return T, 9


def goodness_of_fit(s, k):
    n = s.size
    p = calc_proportions(s, k)
    f = math.floor(n / 10.0)
    e = [[j, p[j] * f, -1] for j in range(k)]
    e.sort(key=lambda t: (t[1], t[0]))
    bins = _allocate_bins(e)
    e.sort(key=lambda t: t[0])
    binof = np.array([t[2] for t in e], dtype=np.int64)
    bs = n // 10
    T = 0.0
    for j in range(10):
        o = np.bincount(binof[s[j * bs:(j + 1) * bs]], minlength=len(bins))
        T += _calc_T(bins, [int(x) for x in o])
    return T, 9 * (len(bins) - 1)


def chi_square_tests(s, k):
    if k == 2:
        T1, df1 = binary_chi_square_independence(s)
        T2, df2 = binary_goodness_of_fit(s)
    else:
        T1, df1 = chi_square_independence(s, k)
        T2, df2 = goodness_of_fit(s, k)
    p1, p2 = chi_square_pvalue(T1, df1), chi_square_pvalue(T2, df2)
    return {'independence': {'T': T1, 'df': df1, 'p': p1},
            'goodness_of_fit': {'T': T2, 'df': df2, 'p': p2},
            'pass': not (p1 < 0.001) and not (p2 < 0.001)}


# ----------------------------------------------------------------------- LRS
def len_LRS_test(s, k):
    import suffix_est as X
    LD = np.longdouble
    p = calc_proportions(s, k)
    pcol = LD(0)
    for v in p:
        pcol += np.power(LD(v), LD(2))
    eps = np.finfo(LD).eps
    if pcol > LD(1) - eps:
        return {'P_col': pcol, 'W': None, 'Pr': LD(1), 'pass': True}
    sa = X.suffix_array(s)
    W = int(X.lcp_array(s, sa).max())
    pw = np.power(pcol, LD(W))
    lp = np.log1p(-pw)
    L = s.size
    N = ((L - W + 1) * (L - W + 1) - (L - W + 1)) // 2
    pr = LD(1) - np.exp(LD(N) * lp)
    return {'P_col': pcol, 'W': W, 'Pr': pr, 'pass': bool(np.log(LD('0.999')) >= LD(N) * lp)}


# ------------------------------------------------------- permutation tests
@njit(cache=True)
def _xoshiro(s):
    result = (((s[1] * np.uint64(5)) << np.uint64(7)) | ((s[1] * np.uint64(5)) >> np.uint64(57))) * np.uint64(9)
    t = s[1] << np.uint64(17)
    s[2] ^= s[0]
    s[3] ^= s[1]
    s[1] ^= s[2]
    s[0] ^= s[3]
    s[2] ^= t
    s[3] = (s[3] << np.uint64(45)) | (s[3] >> np.uint64(19))
    return result


@njit(cache=True)
def _mul128(x, y):
    """(high, low) 64-bit words of x * y."""
    m32 = np.uint64(0xFFFFFFFF)
    s32 = np.uint64(32)
    x0 = x & m32
    x1 = x >> s32
    y0 = y & m32
    y1 = y >> s32
    p00 = x0 * y0
    p01 = x0 * y1
    p10 = x1 * y0
    p11 = x1 * y1
    mid = (p00 >> s32) + (p01 & m32) + (p10 & m32)
    hi = p11 + (p01 >> s32) + (p10 >> s32) + (mid >> s32)
    lo = (mid << s32) | (p00 & m32)
    return hi, lo


@njit(cache=True)
def _random_range(s_in, st):
    """randomRange64: uniform integer in [0, s_in], Lemire's method."""
    x = _xoshiro(st)
    s = s_in + np.uint64(1)
    hi, lo = _mul128(x, s)
    if lo < s:
        t = (np.uint64(0) - s) % s
        while lo < t:
            x = _xoshiro(st)
            hi, lo = _mul128(x, s)
    return hi


@njit(cache=True)
def _fy_shuffle(data, raw, st):
    for i in range(data.size - 1, 0, -1):
        r = np.int64(_random_range(np.uint64(i), st))
        tmp = data[r]
        data[r] = data[i]
        data[i] = tmp
        tmp = raw[r]
        raw[r] = raw[i]
        raw[i] = tmp


@njit(cache=True)
def _runs(alt):
    n = alt.size
    num = 1 if n > 0 else 0
    mx = 0
    run = 1
    for i in range(1, n):
        if alt[i] != alt[i - 1]:
            num += 1
            if run > mx:
                mx = run
            run = 1
        else:
            run += 1
    if run > mx:
        mx = run
    return num, mx


@njit(cache=True)
def _collisions(d, k):
    n = d.size
    dups = np.zeros(k, dtype=np.bool_)
    total = 0
    cnt = 0
    mx = 0
    i = 0
    j = 0
    while i + j < n:
        for q in range(k):
            dups[q] = False
        while i + j < n:
            if dups[d[i + j]]:
                v = j + 1
                total += v
                cnt += 1
                if v > mx:
                    mx = v
                i += j
                j = 0
                break
            else:
                dups[d[i + j]] = True
                j += 1
        i += 1
    return total, cnt, mx


@njit(cache=True)
def _stats_core(data, raw, rawmean, median, alph, out):
    """Statistics 0-17 (all but compression) into out, as run_tests does."""
    n = data.size
    # 0 excursion on raw
    rs = 0.0
    mx = 0.0
    for i in range(n):
        rs += raw[i]
        di = abs(rs - ((i + 1) * rawmean))
        if di > mx:
            mx = di
    out[0] = mx
    if alph == 2:
        nb = n // 8 + (1 if n % 8 else 0)
        cs1 = np.zeros(nb, dtype=np.uint8)
        cs2 = np.zeros(nb, dtype=np.uint8)
        for i in range(n):
            cs1[i // 8] += data[i]
            cs2[i // 8] += data[i] << (7 - i % 8)
        seq = cs1
        coll = cs2
        kk = 256
        cov = cs1
    else:
        seq = data
        coll = data
        kk = alph
        cov = raw
    # 1-3 directional runs
    m = seq.size - 1
    alt = np.empty(m, dtype=np.int8)
    pos = 0
    for i in range(m):
        alt[i] = -1 if seq[i] > seq[i + 1] else 1
        if alt[i] == 1:
            pos += 1
    num, ln = _runs(alt)
    out[1] = num
    out[2] = ln
    out[3] = max(pos, m - pos)
    # 4-5 runs about the median (binary: 0.5)
    med = 0.5 if alph == 2 else median
    alt2 = np.empty(n, dtype=np.int8)
    for i in range(n):
        alt2[i] = -1 if data[i] < med else 1
    num, ln = _runs(alt2)
    out[4] = num
    out[5] = ln
    # 6-7 collisions
    total, cnt, cmax = _collisions(coll, kk)
    out[6] = np.float64(np.uint32(total)) / np.float64(cnt)
    out[7] = cmax
    # 8-12 periodicity, 13-17 covariance
    lags = (1, 2, 8, 16, 32)
    for li in range(5):
        p = lags[li]
        T = 0
        C = 0
        for i in range(seq.size - p):
            if seq[i] == seq[i + p]:
                T += 1
        for i in range(cov.size - p):
            C += np.int64(cov[i]) * np.int64(cov[i + p])
        out[8 + li] = T
        out[13 + li] = C


_TXT = np.zeros((256, 4), dtype=np.uint8)          # '%u ' of each value, 0-padded
for _v in range(256):
    _b = ('%u ' % _v).encode()
    _TXT[_v, :len(_b)] = np.frombuffer(_b, dtype=np.uint8)


def compression_stat(raw):
    """5.1.11: length of the bzip2 (level 5) compression of the samples written
    as '%u' separated by single spaces, as permutation_tests.h compression()."""
    t = _TXT[raw].ravel()
    msg = t[t != 0].tobytes()[:-1]
    return len(bz2.compress(msg, 5))


def run_tests(data, raw, rawmean, median, alph, compression=True):
    """The 19 statistics.  compression=False leaves out[18] at 0: the
    permutation loop asks for it only while that statistic is unsettled, as
    ea_iid computes a statistic only while its test_status is set
    (permutation_tests.h).  bz2 is most of the time of a shuffle."""
    out = np.zeros(19, dtype=np.float64)
    _stats_core(data, raw, rawmean, median, alph, out)
    if compression:
        out[18] = compression_stat(raw)
    return out


def seed_state(seed=None):
    """4 x uint64 as ea_iid reads them from /dev/urandom (little endian)."""
    if seed is None:
        b = os.urandom(32)
    elif isinstance(seed, (bytes, bytearray)):
        b = bytes(seed)
    else:
        b = struct.pack('<4Q', *seed)
    return np.array(struct.unpack('<4Q', b), dtype=np.uint64)


def permutation_tests(d, rawmean, median, seed=None, perms=PERMS, log=None):
    st = seed_state(seed)
    seed_used = [int(x) for x in st]
    t = run_tests(d.symbols, d.rawsymbols, rawmean, median, d.alph_size)
    C = np.zeros((19, 3), dtype=np.int64)
    status = np.ones(19, dtype=bool)
    data = d.symbols.copy()
    raw = d.rawsymbols.copy()
    done = 0
    for _ in range(perms):
        if (~status).sum() >= 19:
            break
        _fy_shuffle(data, raw, st)
        tp = run_tests(data, raw, rawmean, median, d.alph_size, bool(status[18]))
        for j in range(19):
            if status[j]:
                if tp[j] > t[j]:
                    C[j, 0] += 1
                elif tp[j] == t[j]:
                    C[j, 1] += 1
                else:
                    C[j, 2] += 1
                if C[j, 0] + C[j, 1] > 5 and C[j, 1] + C[j, 2] > 5:
                    status[j] = False
        done += 1
        if log and done % 500 == 0:
            log('    %d shuffles, %d of 19 statistics settled' % (done, int((~status).sum())))
    passed = all(not (C[j, 0] + C[j, 1] <= 5 or C[j, 1] + C[j, 2] <= 5) for j in range(19))
    return {'unpermuted': {TEST_NAMES[j]: float(t[j]) for j in range(19)},
            'counts': {TEST_NAMES[j]: [int(c) for c in C[j]] for j in range(19)},
            'shuffles': done, 'seed': seed_used, 'pass': passed}


# ------------------------------------------------------------------- driver
def assess(raw, word_size=0, all_bits=False, seed=None, perms=PERMS, log=None):
    d = read_data(raw, word_size)
    if d.alph_size <= 1:
        raise ValueError('one symbol only: no entropy')
    rawmean, median = calc_stats(d)
    H_orig, mode, phat, pu = most_common(d.symbols)
    out = {'word_size': d.word_size, 'alphabet': d.alph_size, 'samples': d.len,
           'raw_mean': rawmean, 'median': median,
           'MCV_original': {'mode': mode, 'p_hat': phat, 'p_u': pu, 'H': H_orig}}
    h = min(float(d.word_size), H_orig)
    if d.alph_size > 2:
        bits = d.bsymbols if all_bits else d.bsymbols[:MIN_SIZE]
        Hb, mode, phat, pu = most_common(bits)
        out['MCV_bitstring'] = {'mode': mode, 'p_hat': phat, 'p_u': pu, 'H': Hb, 'bits': int(bits.size)}
        h = min(h, d.word_size * Hb)
    out['h_assessed'] = h
    out['chi_square'] = chi_square_tests(d.symbols, d.alph_size)
    out['LRS'] = len_LRS_test(d.symbols, d.alph_size)
    out['permutation'] = permutation_tests(d, rawmean, median, seed, perms, log)
    out['iid'] = bool(out['chi_square']['pass'] and out['LRS']['pass'] and out['permutation']['pass'])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('file')
    ap.add_argument('--word-size', type=int, default=0)
    ap.add_argument('--all-bits', action='store_true')
    ap.add_argument('--seed', help='4 comma-separated uint64 (default: os.urandom)')
    a = ap.parse_args()
    seed = [int(x, 0) for x in a.seed.split(',')] if a.seed else None
    r = assess(np.fromfile(a.file, dtype=np.uint8), a.word_size, a.all_bits, seed,
               log=lambda s: print(s, file=sys.stderr))
    print('word size %d, %d symbols, %d samples' % (r['word_size'], r['alphabet'], r['samples']))
    print('H_original (MCV) = %.17g' % r['MCV_original']['H'])
    if 'MCV_bitstring' in r:
        print('H_bitstring (MCV) = %.17g' % r['MCV_bitstring']['H'])
    print('assessed min-entropy = %.17g' % r['h_assessed'])
    c = r['chi_square']
    print('chi-square independence T = %.17g df = %d p = %.17g' % (c['independence']['T'], c['independence']['df'], c['independence']['p']))
    print('chi-square goodness of fit T = %.17g df = %d p = %.17g' % (c['goodness_of_fit']['T'], c['goodness_of_fit']['df'], c['goodness_of_fit']['p']))
    print('chi-square tests: %s' % ('pass' if c['pass'] else 'FAIL'))
    L = r['LRS']
    ld = lambda x: np.format_float_positional(x, precision=22, unique=False, trim='-')
    print('LRS: P_col = %s, W = %s, Pr(X >= 1) = %s: %s' % (ld(L['P_col']), L['W'], ld(L['Pr']), 'pass' if L['pass'] else 'FAIL'))
    p = r['permutation']
    print('permutation tests (%d shuffles, seed %s): %s' % (p['shuffles'], ','.join('0x%016x' % s for s in p['seed']),
                                                            'pass' if p['pass'] else 'FAIL'))
    for nme in TEST_NAMES:
        print('   %-22s %-24.17g %s' % (nme, p['unpermuted'][nme], p['counts'][nme]))
    print('IID: %s' % ('yes' if r['iid'] else 'no'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
