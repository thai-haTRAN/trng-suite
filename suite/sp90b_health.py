#!/usr/bin/env python3
"""sp90b_health.py - exact false-alarm and detection probabilities of the two
approved continuous health tests of SP 800-90B (sec. 4.4).

WHY

AIS 31 par. 1301 asks for the failure probabilities of an online test on the
good parameters (A_real) and on the bad ones (A_bad).  SP 800-90B gives the
Repetition Count Test (RCT) and the Adaptive Proportion Test (APT) with a
false-positive target alpha per sample or per window, and in sec. 4.5 two
detection criteria that a developer-defined replacement must meet.  This
module computes, exactly, what RCT and APT themselves achieve, so that both
families of online tests in the combined suite (AIS 31 sec. 5.5 in
ais31_online.py, SP 800-90B sec. 4.4 here) are judged by the same yardstick.

MODELS

    iid      a source whose symbols are independent; the distribution is
             given as classes (probability, number of symbols with it), e.g.
             one symbol with P* and K-1 symbols sharing 1-P*.
    markov2  a binary Markov chain with P(1|0) = a, P(0|1) = b.

WHAT IS EXACT

    rct_cutoff, apt_cutoff         the formulas of 4.4.1 and 4.4.2
    rct_alarm_within(n)            P(RCT alarm within n samples): Markov chain
                                   on (symbol class, run length), matrix power
    rct_mean_time                  expected samples until the first alarm
    apt_window_alarm               P(alarm in one window): sum over the first
                                   sample's class of 1 - Binom(W-1, p).cdf(C-2)
    apt_alarm_within(n)            1 - (1 - P_window)^(n // W), disjoint windows
    *_markov2                      the same for the binary Markov source, by
                                   dynamic programming over (bit, count)

NOTE ON THE APT CUTOFF

4.4.2 computes C from Binom(W, 2^-H) ("=1+CRITBINOM(W, power(2,-H), 1-alpha)")
while the test itself counts B = 1 + (matches among the next W-1 samples).
The false-alarm probability per window is therefore not alpha; it is
reported by apt_window_alarm.
"""
import math

import numpy as np
from scipy.stats import binom


# ------------------------------------------------------------------ cutoffs
def rct_cutoff(H, alpha_log2=20):
    """4.4.1: C = 1 + ceil(-log2(alpha) / H)."""
    return 1 + math.ceil(alpha_log2 / H - 1e-12)


def apt_cutoff(H, W, alpha_log2=20):
    """4.4.2: C = 1 + CRITBINOM(W, 2^-H, 1 - alpha).  CRITBINOM(n, p, a) is
    the smallest k with Binom(n, p).cdf(k) >= a."""
    a = 1.0 - 2.0 ** -alpha_log2
    k = int(binom.ppf(a, W, 2.0 ** -H))
    while binom.cdf(k, W, 2.0 ** -H) < a:          # guard against ppf rounding
        k += 1
    while k > 0 and binom.cdf(k - 1, W, 2.0 ** -H) >= a:
        k -= 1
    return 1 + k


# --------------------------------------------------------------- iid models
def iid_classes(H, K, degraded_to=None):
    """Worst-case source with min-entropy H over K symbols: one symbol with
    P = 2^-H, the others sharing the rest equally.  degraded_to replaces P
    (e.g. 2^-(H/2) for criterion (b) of 4.5)."""
    P = 2.0 ** -H if degraded_to is None else degraded_to
    if K == 2:
        return [(P, 1), (1.0 - P, 1)]
    return [(P, 1), ((1.0 - P) / (K - 1), K - 1)]


def _rct_matrix(classes, C):
    """Transient states (class c, run r), r = 1..C-1, plus ALARM."""
    nc = len(classes)
    S = nc * (C - 1)
    T = np.zeros((S + 1, S + 1))
    T[S, S] = 1.0
    for c, (pc, mc) in enumerate(classes):
        for r in range(1, C):
            src = c * (C - 1) + (r - 1)
            if r + 1 >= C:
                T[src, S] += pc
            else:
                T[src, c * (C - 1) + r] += pc
            for d, (pd, md) in enumerate(classes):
                other = md - (1 if d == c else 0)
                if other > 0:
                    T[src, d * (C - 1)] += pd * other
    start = np.zeros(S + 1)
    for c, (pc, mc) in enumerate(classes):
        start[c * (C - 1)] = pc * mc
    return T, start


def rct_alarm_within(classes, C, n):
    """P(at least one RCT alarm within the first n samples)."""
    T, x = _rct_matrix(classes, C)
    steps = n - 1
    M = T.copy()
    while steps:
        if steps & 1:
            x = x @ M
        M = M @ M
        steps >>= 1
    return float(x[-1])


def rct_mean_time(classes, C):
    """Expected number of samples until the first RCT alarm (C identical
    samples in a row, any symbol), iid source:

        E[T] = 1 / sum_i p_i^C (1 - p_i) / (1 - p_i^C).

    Until 2026-11-16 this solved (I - Q) t = 1 on the transient chain of
    _rct_matrix.  That system is ill-conditioned once E[T] passes about 1e7:
    for 16 symbols and C = 9 it gave 4 581 298 466.07 against the exact
    (16^9 - 1)/15 = 4 581 298 449, and for C in the hundreds (claimed H of
    0.02 to 0.05 on raw bits) it returned negative times.  The two agree to
    1e-9 below 1e7 (_rct_mean_time_matrix keeps the old route).
    """
    s = 0.0
    for p, m in classes:
        if p <= 0.0:
            continue
        if p >= 1.0:
            return float(C)
        pc = p ** C
        s += m * pc * (1.0 - p) / (1.0 - pc)
    return 1.0 / s if s > 0.0 else math.inf


def _rct_mean_time_matrix(classes, C):
    T, start = _rct_matrix(classes, C)
    Q = T[:-1, :-1]
    t = np.linalg.solve(np.eye(len(Q)) - Q, np.ones(len(Q)))
    return float(1.0 + start[:-1] @ t)


def apt_window_alarm(classes, C, W, binary_ext=False):
    """P(APT alarm in one window of W samples).  B counts the first sample
    plus its matches among the next W-1; alarm if B >= C (and, for binary
    with the 4.4.2 extension, if W - B >= C)."""
    tot = 0.0
    for pc, mc in classes:
        q = 1.0 - binom.cdf(C - 2, W - 1, pc)       # 1 + X >= C
        if binary_ext:
            q += binom.cdf(W - C - 1, W - 1, pc)    # 1 + X <= W - C
        tot += pc * mc * min(q, 1.0)
    return tot


def apt_alarm_within(p_window, W, n):
    return 1.0 - (1.0 - p_window) ** (n // W)


# ------------------------------------------------------- binary Markov chain
def markov2_entropy(a, b):
    """Stationary distribution, Shannon entropy rate and the min-entropy bound
    -log2(max transition probability) of the binary chain."""
    pi1 = a / (a + b)
    h = lambda x: 0.0 if x in (0.0, 1.0) else -x * math.log2(x) - (1 - x) * math.log2(1 - x)
    H = (1 - pi1) * h(a) + pi1 * h(b)
    Hmin = -math.log2(max(a, 1 - a, b, 1 - b))
    return pi1, H, Hmin


def rct_mean_time_markov2(a, b, C):
    """Expected samples until C identical bits in a row, stationary start."""
    pi1 = a / (a + b)
    stay = (1 - a, 1 - b)                             # P(same bit) from 0, from 1
    # states (bit, run r) r = 1..C-1
    S = 2 * (C - 1)
    Q = np.zeros((S, S))
    for bit in (0, 1):
        for r in range(1, C):
            src = bit * (C - 1) + r - 1
            if r + 1 < C:
                Q[src, bit * (C - 1) + r] += stay[bit]
            Q[src, (1 - bit) * (C - 1)] += 1 - stay[bit]
    t = np.linalg.solve(np.eye(S) - Q, np.ones(S))
    return float(1.0 + (1 - pi1) * t[0] + pi1 * t[C - 1])


def apt_window_alarm_markov2(a, b, C, W, binary_ext=True):
    """Exact P(APT alarm in one window) for the binary Markov chain, the
    window starting in the stationary distribution."""
    pi1 = a / (a + b)
    P = np.array([[1 - a, a], [b, 1 - b]])
    tot = 0.0
    for first, pf in ((0, 1 - pi1), (1, pi1)):
        # D[s, k]: current bit s, k matches of `first` so far (incl. itself)
        D = np.zeros((2, W + 1))
        D[first, 1] = 1.0
        for _ in range(W - 1):
            N = np.zeros_like(D)
            for s in (0, 1):
                for s2 in (0, 1):
                    w = P[s, s2]
                    if s2 == first:
                        N[s2, 1:] += w * D[s, :-1]
                    else:
                        N[s2, :] += w * D[s, :]
            D = N
        cnt = D.sum(axis=0)
        k = np.arange(W + 1)
        bad = (k >= C) | ((W - k >= C) if binary_ext else False)
        tot += pf * cnt[bad].sum()
    return float(tot)
