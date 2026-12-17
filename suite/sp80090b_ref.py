#!/usr/bin/env python3
"""sp80090b_ref.py - SP800-90B non-IID estimators exactly as ea_non_iid computes them.

WHY THIS FILE EXISTS

The reference implementation of SP800-90B is NIST's
SP800-90B_EntropyAssessment, tag v1.1.8, commit 68ed165 (2024-07-12),
https://github.com/usnistgov/SP800-90B_EntropyAssessment.
This file reproduces that program's per-estimator output for a binary source,
so that every new number the suite reports can sit next to the number the
reference would have reported.

Measured 2026-11-06 on ten binary sets of 10^6 samples (the five STS sample
files, the three zero-entropy generators, a memoryless p = 0.3 source and a
Markov source with P(repeat) = 0.8), max |H_project - H_ea_non_iid|:

    estimator     sp80090b.py etc.   this file   cause
    MCV           2.5e-7             0           Z = 2.576; the reference uses
    Collision     3.6e-6             0             ZALPHA = 2.5758293035489008
    t-Tuple       2.4e-7             1.1e-16       (cpp/shared/utils.h line 40)
    LRS           2.5e-7             0
    Markov        5.2e-3             0           sp80090b.markov_bits adds Z*sigma
                                                 to the transition probabilities.
                                                 Sec. 6.3.3 uses the plain
                                                 estimates, and so does
                                                 non_iid/markov_test.h.  This is
                                                 a bug against BOTH the standard
                                                 and the reference.
    MultiMCW      2.1e-3             0           (1) warm-up: the standard starts
    Lag           1.2e-1 (data.pi)   0             at i = w1+1 (MultiMCW) and i = 2
                                                   (Lag) with N = L-w1 and N = L-1;
                                                   a sub-predictor without enough
                                                   history predicts Null, which
                                                   counts as WRONG.  The project
                                                   skipped the first 4095 / 128
                                                   samples and dropped abstentions.
                                                 (2) the winner: the reference
                                                   moves the winner only to a
                                                   sub-predictor that has JUST
                                                   scored and now has
                                                   score >= the winner's
                                                   (multi_mcw_test.h line 58,
                                                   lag_test.h line 88).  The
                                                   project took the largest index
                                                   among all sub-predictors at
                                                   the maximum.
    MultiMMC      0                  0           already bit-exact (ais31_v3.py)
    LZ78Y         0                  0           already bit-exact (ais31_v3.py)
    Compression   (missing)          0           ported 2026-11-08, see below

P_LOCAL IS COMPUTED IN LONG DOUBLE

utils.h prediction_estimate_function() iterates in long double and
calc_p_local() runs a bisection on the logarithm with its own stopping rule.
Both are ported below with numpy.longdouble.  On x86-64 Linux that is the same
80-bit type, and the result is bit-exact.  On Windows numpy.longdouble is a
plain double, and P_local - only when it decides the result - can then differ
in about the tenth decimal.  verify_ref.py prints which case it is running in.

COMPRESSION (6.3.4)

compression_test.h is ported line for line: b = 6, d = 1000, Kahan sums,
sigma-hat = 0.5907 * sqrt(...), the long double G() with its underflow cut,
and the same bisection with its invariants.  The long double terms of G()
are built as numpy arrays (cumprod keeps the order of the multiplications),
so like P_local the result is bit-exact only where numpy.longdouble is the
80-bit type.  The project had no Compression estimator before; it is the
minimum estimator on six of the ten sets above, so a minimum taken without
it is only an upper bound.
"""
import contextlib
import math
import os
import struct
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sp80090b as S                # noqa: E402
import suffix_est as X              # noqa: E402
import ais31_v3 as A                # noqa: E402

ZALPHA = 2.5758293035489008         # cpp/shared/utils.h line 40
LONGDOUBLE_IS_EXTENDED = np.finfo(np.longdouble).nmant > np.finfo(np.float64).nmant

_DBL_MIN = 2.2250738585072014e-308
_DBL_EPSILON = 2.220446049250313e-16
_ITERMAX = 1076
_LOG_ALPHA = math.log(0.99)


# ------------------------------------------------------------ P_local, utils.h
def _rel_epsilon_equal(A_, B_, max_abs, max_rel, max_ulp):
    """utils.h relEpsilonEqual()."""
    if math.isnan(A_) or math.isnan(B_):
        return False
    if A_ == B_:
        return True
    if math.isinf(A_) or math.isinf(B_):
        return False
    absA, absB = abs(A_), abs(B_)
    if absA > absB:
        A_, B_ = B_, A_
        absA, absB = absB, absA
    diff = abs(B_ - A_)
    if absA < _DBL_MIN or diff < _DBL_MIN or math.isinf(diff) or absB * max_rel < _DBL_MIN:
        return diff <= max_abs
    if diff <= absB * max_rel:
        return True
    if math.copysign(1.0, A_) != math.copysign(1.0, B_):
        return False
    ai = struct.unpack('<Q', struct.pack('<d', absA))[0]
    bi = struct.unpack('<Q', struct.pack('<d', absB))[0]
    return bi - ai <= max_ulp


def _pef(p, r, N):
    """utils.h prediction_estimate_function(), in long double."""
    LD = np.longdouble
    p = LD(p)
    one = LD(1)
    q = one - p
    x = one
    xlast = LD(0)
    eps = np.finfo(np.longdouble).eps
    i = 0
    while i <= 65 and (x - xlast) > eps * x:
        xlast = x
        x = one + q * np.power(p, LD(r)) * np.power(x, LD(r) + one)
        i += 1
    return float(np.log(one - p * x) - np.log((LD(r) + one - LD(r) * x) * q)
                 - (LD(N) + one) * np.log(x))


def _in_closed(x, a, b):
    return (b <= x <= a) if a > b else (a <= x <= b)


def _in_open(x, a, b):
    return (b < x < a) if a > b else (a < x < b)


def _calc_p_local(max_run_len, N, ldomain):
    """utils.h calc_p_local()."""
    hdomain = 1.0
    lbound, hbound = ldomain, hdomain
    lvalue, hvalue = math.inf, -math.inf
    p = (lbound + hbound) / 2.0
    pval = _pef(p, max_run_len + 1, N)
    for _ in range(_ITERMAX):
        if _rel_epsilon_equal(pval, _LOG_ALPHA, _DBL_MIN, _DBL_EPSILON, 4):
            break
        if _LOG_ALPHA < pval:
            lbound, lvalue = p, pval
        else:
            hbound, hvalue = p, pval
        if lbound >= hbound:
            p = min(max(lbound, hbound), hdomain)
            break
        if not (_in_closed(lbound, ldomain, hdomain) and _in_closed(hbound, ldomain, hdomain)):
            p = hdomain
            break
        if not _in_closed(_LOG_ALPHA, lvalue, hvalue):
            p = hdomain
            break
        lastp = p
        p = (lbound + hbound) / 2.0
        if not _in_open(p, lbound, hbound):
            p = hbound
            break
        if lastp == p:
            p = hbound
            break
        pval = _pef(p, max_run_len + 1, N)
        if not _in_closed(pval, lvalue, hvalue):
            p = hbound
            break
    return p


def prediction_estimate(C, N, max_run_len, k=2):
    """utils.h predictionEstimate().  Returns (H, P_global', P_local or None)."""
    cur = 1.0 / k
    pg = C / N
    if pg > 0:
        pgp = min(1.0, pg + ZALPHA * math.sqrt((pg * (1.0 - pg)) / (N - 1.0)))
    else:
        pgp = 1.0 - 0.01 ** (1.0 / N)
    cur = max(cur, pgp)
    pl = None
    if cur < 1.0 and _pef(cur, max_run_len + 1, N) > _LOG_ALPHA:
        pl = _calc_p_local(max_run_len, N, cur)
        cur = max(cur, pl)
    return -math.log2(cur), pgp, pl


def _score_from_counts(C, N, max_run, k):
    h, pgp, pl = prediction_estimate(C, N, max_run, k)
    return h, pgp, (pl if pl is not None else 0.0)


def _score_from_correct(correct, k):
    c = np.asarray(correct, dtype=np.int8)
    C = int(c.sum())
    if C == 0:
        run = 0
    else:
        d = np.diff(np.concatenate(([0], c, [0])))
        run = int((np.flatnonzero(d == -1) - np.flatnonzero(d == 1)).max())
    return _score_from_counts(C, c.size, run, k)


@contextlib.contextmanager
def _reference_numerics():
    """Run the project's own estimators with the reference's Z and P_local."""
    saved = (S.Z, X.Z, A._score, A._score_counts)
    S.Z = ZALPHA
    X.Z = ZALPHA
    A._score = _score_from_correct
    A._score_counts = _score_from_counts
    try:
        yield
    finally:
        S.Z, X.Z, A._score, A._score_counts = saved


# ------------------------------------------------------------------ 6.3.1-6.3.6
def mcv(b):
    with _reference_numerics():
        return float(S.mcv(b, 2))


def collision(b):
    with _reference_numerics():
        return float(S.collision_bits(b))


def markov(b):
    """non_iid/markov_test.h, line for line."""
    b = np.asarray(b, dtype=np.uint8)
    L = b.size
    x0, x1 = b[:-1], b[1:]
    C_0 = int((x0 == 0).sum())
    C_00 = int(((x0 == 0) & (x1 == 0)).sum())
    C_10 = int(((x0 == 1) & (x1 == 0)).sum())
    C_1 = L - 1 - C_0
    if C_0 > 0:
        P_00 = C_00 / C_0
        P_01 = 1.0 - P_00
    else:
        P_00 = P_01 = 0.0
    if C_1 > 0:
        P_10 = C_10 / C_1
        P_11 = 1.0 - P_10
    else:
        P_10 = P_11 = 0.0
    if b[-1] == 0:
        C_0 += 1
    P_0 = C_0 / L
    P_1 = 1.0 - P_0
    lg = math.log2
    H = 128.0
    if P_00 > 0.0:
        H = min(H, -lg(P_0) - 127.0 * lg(P_00))
    if P_01 > 0.0 and P_10 > 0.0:
        H = min(H, -lg(P_0) - 64.0 * lg(P_01) - 63.0 * lg(P_10))
    if P_01 > 0.0 and P_11 > 0.0:
        H = min(H, -lg(P_0) - lg(P_01) - 126.0 * lg(P_11))
    if P_10 > 0.0 and P_00 > 0.0:
        H = min(H, -lg(P_1) - lg(P_10) - 126.0 * lg(P_00))
    if P_10 > 0.0 and P_01 > 0.0:
        H = min(H, -lg(P_1) - 64.0 * lg(P_10) - 63.0 * lg(P_01))
    if P_11 > 0.0:
        H = min(H, -lg(P_1) - 127.0 * lg(P_11))
    return min(H / 128.0, 1.0)


def t_tuple_lrs(b):
    """6.3.5 and 6.3.6 through suffix_est.py, with the reference's Z.

    One suffix array and one pass over the LCP intervals give the tuple
    counts for every length (suffix_est.tuple_tables).  Until 2026-11-16 the
    counts were found by a scan of the LCP array per length, O(n * t): a
    near-periodic stream (zero_entropy_psgrid, t = 916 224) or oversampled raw
    bits did not finish.  raw_crosscheck.py checks the new path against
    t_tuple_slow / lrs_slow and against ea_non_iid.
    """
    b = np.asarray(b, dtype=np.uint8)
    with _reference_numerics():
        tab = X.tuple_tables(b)
        h, t = X.t_tuple(b, tables=tab)
        h2, _ = X.lrs(b, max(t + 1, 2), tables=tab)
    return (float(h) if h is not None else None,
            float(h2) if h2 is not None else None)


# --------------------------------------------------------------- 6.3.7, 6.3.8
def _scoreboard_reference(C, start, chunk=1 << 15):
    """Sequential scoreboard of multi_mcw_test.h / lag_test.h, without a C loop.

    C is (nsub, n): 1 = sub-predictor d was right at sample i, 0 = wrong,
    2 = Null.  From column `start` on every column is a prediction (N = n -
    start), and the acting winner's Null counts as wrong.

    The reference visits d = 0..nsub-1 and, for each d that was right,
    increments its score and makes it the winner if score[d] >= score[winner].
    The winner's score only rises along that chain, so after the column the
    winner is the LARGEST d that was right AND attains the maximum score among
    the d that were right - provided that maximum is >= the old winner's score
    before the column; otherwise the winner does not move.  The cumulative
    scores are computed for a whole chunk at once; only that scalar rule runs
    per column.
    """
    nsub, n = C.shape
    hit = (C == 1)
    score = np.zeros(nsub, dtype=np.int64)
    winner = 0
    correct = 0
    run = 0
    maxrun = 0
    i0 = start
    neg = np.int64(-1)
    while i0 < n:
        i1 = min(i0 + chunk, n)
        h = hit[:, i0:i1]
        cum = score[:, None] + np.cumsum(h, axis=1, dtype=np.int64)
        masked = np.where(h, cum, neg)
        mh = masked.max(axis=0)
        lastd = (nsub - 1) - np.argmax(masked[::-1, :] == mh[None, :], axis=0)
        prev = np.empty_like(cum)
        prev[:, 0] = score
        prev[:, 1:] = cum[:, :-1]
        hl = h.tolist() if nsub <= 8 else None
        mh_l = mh.tolist()
        lastd_l = lastd.tolist()
        for j in range(i1 - i0):
            ok = hl[winner][j] if hl is not None else bool(h[winner, j])
            if ok:
                correct += 1
                run += 1
                if run > maxrun:
                    maxrun = run
            else:
                run = 0
            m = mh_l[j]
            if m >= 0 and m >= prev[winner, j]:
                winner = lastd_l[j]
        score = cum[:, -1].copy()
        i0 = i1
    return correct, n - start, maxrun


def multimcw(b):
    """6.3.7, as non_iid/multi_mcw_test.h does it for binary input."""
    W = (63, 255, 1023, 4095)
    b = np.asarray(b, dtype=np.uint8)
    n = b.size
    cs = np.concatenate(([0], np.cumsum(b, dtype=np.int64)))
    C = np.full((len(W), n), 2, dtype=np.uint8)
    for d, w in enumerate(W):
        idx = np.arange(w, n)
        ones = cs[idx] - cs[idx - w]
        # w is odd, so a binary window never ties
        C[d, idx] = (np.where(ones * 2 > w, 1, 0) == b[idx]).astype(np.uint8)
    c, N, r = _scoreboard_reference(C, W[0])
    return prediction_estimate(c, N, r, 2)[0]


def lag(b, D=128):
    """6.3.8, as non_iid/lag_test.h does it."""
    b = np.asarray(b, dtype=np.uint8)
    n = b.size
    C = np.full((D, n), 2, dtype=np.uint8)
    for d in range(D):
        k = d + 1
        if k < n:
            C[d, k:] = (b[:-k] == b[k:]).astype(np.uint8)
    c, N, r = _scoreboard_reference(C, 1)
    return prediction_estimate(c, N, r, 2)[0]


# ------------------------------------------------------------- 6.3.9, 6.3.10
def multimmc(b):
    with _reference_numerics():
        return float(A.t3_multimmc(np.asarray(b, dtype=np.uint8))[0])


def lz78y(b):
    with _reference_numerics():
        return float(A.t4_lz78y(np.asarray(b, dtype=np.uint8))[0])


# ------------------------------------------------------- Compression, 6.3.4
_LOG2_I = {}


def _log2l_table(n):
    """log2l(i) for i = 0..n, in long double (numpy calls the C library's log2l)."""
    t = _LOG2_I.get(n)
    if t is None:
        with np.errstate(divide='ignore'):
            t = np.log2(np.arange(n + 1, dtype=np.longdouble))
        _LOG2_I.clear()
        _LOG2_I[n] = t
    return t


def _kahan(values, s=0.0, c=0.0):
    """compression_test.h kahan_add(), applied in order.  Python floats are
    IEEE doubles and every step below is one rounded double operation, as in
    the C (no FMA: the reference is built with -std=c++11, so contraction is off)."""
    for x in values:
        y = x - c
        t = s + y
        c = (t - s) - y
        s = t
    return s, c


def _G(z, d, num_blocks):
    """compression_test.h G().

    The long double parts - B_i = (1 - z)^(i-1) by repeated multiplication,
    a_i = log2l(i) * B_i and (num_blocks - i) * a_i - are formed as numpy
    long double arrays: cumprod multiplies in the same order as the loop.
    Only the Kahan sums, which are sequential, run element by element.
    """
    LD = np.longdouble
    v = num_blocks - d
    lg = _log2l_table(num_blocks)
    Bterm = LD(1) - LD(z)
    # B_i for i = 2 .. num_blocks
    B = np.cumprod(np.full(num_blocks - 1, Bterm, dtype=LD))
    a = lg[2:num_blocks + 1] * B                      # a_i, i = 2 .. num_blocks

    Ai, Ai_c = _kahan(a[:d - 1].astype(np.float64).tolist())
    Ad1 = Ai

    mid = a[d - 1:num_blocks - 2]                     # a_i, i = d+1 .. num_blocks-1
    scaled = (np.arange(num_blocks - d - 1, 0, -1).astype(LD) * mid).astype(np.float64)
    bad = np.flatnonzero(~(scaled > 0.0))
    stop = mid.size if bad.size == 0 else int(bad[0])
    truncated = bad.size > 0
    # a_i enters A even at the index where the scaled term underflows
    Ai, Ai_c = _kahan(mid[:stop + (1 if truncated else 0)].astype(np.float64).tolist(), Ai, Ai_c)
    fs, fs_c = _kahan(scaled[:stop].tolist())
    fs, fs_c = _kahan([float(num_blocks - d) * Ad1], fs, fs_c)
    if not truncated:
        Ai, Ai_c = _kahan([float(a[num_blocks - 2])], Ai, Ai_c)
    return 1.0 / float(v) * z * (z * fs + (Ai - Ad1))


def _com_exp(p, alph_size, d, num_blocks):
    q = (1.0 - p) / (float(alph_size) - 1.0)
    return _G(p, d, num_blocks) + (float(alph_size) - 1.0) * _G(q, d, num_blocks)


def compression(b):
    """compression_test.h compression_test(): b = 6, d = 1000, bit string in.

    Returns -1.0, like the C, when there are not more than d blocks.
    """
    bsz, d = 6, 1000
    alph_size = 1 << bsz
    b = np.asarray(b, dtype=np.uint8) & 1
    num_blocks = b.size // bsz
    if num_blocks <= d:
        return -1.0
    blk = b[:num_blocks * bsz].reshape(num_blocks, bsz).astype(np.int64)
    blk = blk @ (1 << np.arange(bsz - 1, -1, -1))     # MSB first, as the C
    # distance to the previous block with the same value (dict[] = index + 1,
    # 0 if never seen, so a first occurrence at i gives i + 1)
    dist = np.empty(num_blocks, dtype=np.int64)
    for s in range(alph_size):
        pos = np.flatnonzero(blk == s)
        if pos.size:
            dist[pos[0]] = pos[0] + 1
            dist[pos[1:]] = np.diff(pos)
    dist = dist[d:]
    v = num_blocks - d
    lt = {k: math.log2(k) for k in np.unique(dist).tolist()}   # C log2()
    lv = [lt[k] for k in dist.tolist()]
    X, _ = _kahan(lv)
    sigma, _ = _kahan([x * x for x in lv])
    X /= v
    sigma = 0.5907 * math.sqrt(sigma / (v - 1.0) - X * X)
    X -= ZALPHA * sigma / math.sqrt(v)

    ldomain = 1.0 / float(alph_size)
    if _com_exp(ldomain, alph_size, d, num_blocks) > X:
        hdomain = 1.0
        lbound, hbound = ldomain, hdomain
        lvalue, hvalue = math.inf, -math.inf
        p = (lbound + hbound) / 2.0
        pVal = _com_exp(p, alph_size, d, num_blocks)
        for _ in range(_ITERMAX):
            if _rel_epsilon_equal(pVal, X, _DBL_MIN, _DBL_EPSILON, 4):
                break
            if X < pVal:
                lbound, lvalue = p, pVal
            else:
                hbound, hvalue = p, pVal
            if lbound >= hbound:
                p = min(max(lbound, hbound), hdomain)
                break
            if not (_in_closed(lbound, ldomain, hdomain) and _in_closed(hbound, ldomain, hdomain)):
                p = ldomain
                break
            if not _in_closed(X, lvalue, hvalue):
                p = ldomain
                break
            lastP = p
            p = (lbound + hbound) / 2.0
            if not _in_open(p, lbound, hbound):
                p = hbound
                break
            if lastP == p:
                p = hbound
                break
            pVal = _com_exp(p, alph_size, d, num_blocks)
            if not _in_closed(pVal, lvalue, hvalue):
                p = hbound
                break
    else:
        p = -1.0
    if p > 1.0 / float(alph_size):
        return -math.log2(p) / bsz
    return 1.0


# ----------------------------------------------------------------------- all
NAMES = ['MCV (6.3.1)', 'Collision (6.3.2)', 'Markov (6.3.3)', 'Compression (6.3.4)',
         't-Tuple (6.3.5)', 'LRS (6.3.6)', 'MultiMCW (6.3.7)', 'Lag (6.3.8)',
         'MultiMMC (6.3.9)', 'LZ78Y (6.3.10)']


def assess(b, skip_tuple=False):
    """All ten, in the reference's order.  Compression is None when there are
    not more than d = 1000 six-bit blocks, which the reference also skips.

    skip_tuple=True leaves t-Tuple and LRS as None, for near-periodic input
    where suffix_est.py is too slow (see t_tuple_lrs).
    """
    b = np.asarray(b, dtype=np.uint8)
    r = dict.fromkeys(NAMES)
    r['MCV (6.3.1)'] = mcv(b)
    r['Collision (6.3.2)'] = collision(b)
    r['Markov (6.3.3)'] = markov(b)
    h = compression(b)
    r['Compression (6.3.4)'] = None if h < 0 else h
    if not skip_tuple:
        r['t-Tuple (6.3.5)'], r['LRS (6.3.6)'] = t_tuple_lrs(b)
    r['MultiMCW (6.3.7)'] = multimcw(b)
    r['Lag (6.3.8)'] = lag(b)
    r['MultiMMC (6.3.9)'] = multimmc(b)
    r['LZ78Y (6.3.10)'] = lz78y(b)
    return r
