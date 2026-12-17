#!/usr/bin/env python3
"""sp80022_ref.py - SP800-22 p-values exactly as NIST STS 2.1.2 computes them.

WHY THIS FILE EXISTS

A unified test suite is only believable if, before it reports anything new, it
reproduces the reference implementation everybody else uses.  The reference for
SP800-22 is the C code of STS 2.1.2 (sts-2_1_2.zip from NIST), read together
with the publication, NIST SP 800-22 Rev. 1a.

sp80022.py was written from the PUBLICATION.  Run on the five STS sample files
(data.pi, data.e, data.sqrt2, data.sqrt3, data.sha1, 10^6 bits each) it
disagrees with the C code in four tests by more than rounding, and in three
more by ~1e-12.  Measured 2026-11-06, max |p_py - p_STS| over the five files:

    test                    sp80022.py   this file   cause
    Binary matrix rank      1.8e-3       0           publication gives 0.2888 /
                                                     0.5776 / 0.1336; rank.c
                                                     lines 27-39 computes them
    Overlapping template    9.0e-2       0           publication sec.3.8 table;
                                                     the C recomputes pi with
                                                     Pr(u, eta), lines 40-44, 96-110
    Linear complexity       8.6e-3       0           linearComplexity.c line 13:
                                                     pi[0] = 0.01047, not 1/96
    Random excursions       8.0e-3       0           publication sec.3.14 has 4
                                                     decimals; the C has 10
    Block frequency         2.8e-12      0           cephes_igamc, see cephes_ref.py
    Approximate entropy     7.3e-10      0           order of summation, then
                                                     cephes_igamc (see the function)
    Serial                  3.7e-12      0           cephes_igamc
    the other eight         <= 7.2e-16   <= 7.2e-16  already agree

THE DIRECTION OF EACH DIFFERENCE IS NOT THE SAME

This file reproduces the reference.  It does not claim the reference is right:

    * Overlapping template, Linear complexity: the PUBLICATION is right and the
      C is wrong (Riesinger & Fuss, IACR ePrint 2025/856).
    * Binary matrix rank, Random excursions: the C is MORE accurate than the
      publication, so sp80022.py should take the C's values in its 'fix' branch
      too.  This was not expected; it is the reason both columns are reported.
    * cephes_igamc is accurate to ~1e-12 where scipy is accurate to ~1e-16.

FORMAT DIFFERENCE KEPT ON PURPOSE

When the number of cycles J is below max(0.005*sqrt(n), 500), the C writes
eight (Random excursions) or eighteen (variant) p-values of 0.0
(randomExcursions.c line 69, randomExcursionsVariant.c line 47).  sp80022.py
returns an empty list.  'ref' writes the zeros, because that is what the
reference's own finalAnalysisReport then counts.

DEFAULT PARAMETERS ARE THE REFERENCE'S

Block frequency M = 128 here (STS default), not the M = 20000 sp80022.py uses.
Everything else already matches STS: m = 9 for both template tests, m = 10 for
Approximate entropy, m = 16 for Serial, M = 500 for Linear complexity.

RUN
    python verify_ref.py            checks this file against the stored reference output
"""
import contextlib
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sp80022 as S                 # noqa: E402  the 'fix' implementation
import cephes_ref as CE             # noqa: E402

ALPHA = S.ALPHA

_igamc_vec = np.vectorize(CE.igamc, otypes=[np.float64])

# randomExcursions.c lines 20-24
_EXC_PI_STS = {
    1: [0.5000000000, 0.25000000000, 0.12500000000, 0.06250000000, 0.03125000000, 0.0312500000],
    2: [0.7500000000, 0.06250000000, 0.04687500000, 0.03515625000, 0.02636718750, 0.0791015625],
    3: [0.8333333333, 0.02777777778, 0.02314814815, 0.01929012346, 0.01607510288, 0.0803755143],
    4: [0.8750000000, 0.01562500000, 0.01367187500, 0.01196289063, 0.01046752930, 0.0732727051],
}


@contextlib.contextmanager
def _reference_numerics():
    """Run sp80022.py's own code with the reference's igamc and excursion table.

    The chi-square statistics are then computed by the same lines as the 'fix'
    branch, so the only thing that differs between the two columns is the thing
    the reference does differently.
    """
    saved_g = S.gammaincc
    saved_pi = {k: list(v) for k, v in S._EXC_PI.items()}
    S.gammaincc = _igamc_vec
    S._EXC_PI.update({k: list(v) for k, v in _EXC_PI_STS.items()})
    try:
        yield
    finally:
        S.gammaincc = saved_g
        S._EXC_PI.clear()
        S._EXC_PI.update(saved_pi)


# ------------------------------------------------------------ unchanged tests
def frequency(b):
    return S.frequency(b)


def runs(b):
    return S.runs(b)


def dft_spectral(b):
    return S.dft_spectral(b)


def cumulative_sums(b):
    return S.cumulative_sums(b)


def universal(b):
    return S.universal(b)


def random_excursions_variant(b):
    p = S.random_excursions_variant(b)
    return p if p else [0.0] * 18


# ------------------------------------------- same statistic, reference igamc
def block_frequency(b, M=128):
    with _reference_numerics():
        return S.block_frequency(b, M=M)


def longest_run(b):
    with _reference_numerics():
        return S.longest_run(b)


def nonoverlapping_template(b, m=9, N=8):
    with _reference_numerics():
        return S.nonoverlapping_template(b, m=m, N=N)


def approximate_entropy(b, m=10):
    """approximateEntropy.c lines 29-69.

    Not routed through sp80022.approximate_entropy: that one sums c*log(c) with
    numpy's pairwise sum, the C sums P*log(P/n) left to right and divides by n
    afterwards.  The two differ by a few ulp, and chi = 2n(log 2 - ApEn)
    multiplies that by n: 7.3e-10 in the p-value on data.pi.
    """
    n = len(b)
    ap = []
    for mm in (m, m + 1):
        if mm == 0:
            ap.append(0.0)
            continue
        x = np.concatenate([b, b[:mm - 1]]).astype(np.int64)
        win = np.lib.stride_tricks.sliding_window_view(x, mm)[:n]
        v = np.zeros(n, dtype=np.int64)
        for i in range(mm):
            v = (v << 1) | win[:, i]
        P = np.bincount(v, minlength=1 << mm)
        s = 0.0
        nb = float(n)
        for c in P.tolist():
            if c > 0:
                s += c * math.log(c / nb)
        ap.append(s / nb)
    apen = ap[0] - ap[1]
    chi = 2.0 * n * (math.log(2) - apen)
    return float(CE.igamc(2.0 ** (m - 1), chi / 2.0))


def serial(b, m=16):
    with _reference_numerics():
        return S.serial(b, m=m)


def random_excursions(b):
    with _reference_numerics():
        p = S.random_excursions(b)
    return p if p else [0.0] * 8


# ------------------------------------------------ different constants in the C
def _rank_probabilities():
    """rank.c lines 26-39, in the same order of operations."""
    out = []
    for r in (32, 31):
        product = 1.0
        for i in range(r):
            product *= ((1.0 - 2.0 ** (i - 32)) * (1.0 - 2.0 ** (i - 32))) / (1.0 - 2.0 ** (i - r))
        out.append(2.0 ** (r * (32 + 32 - r) - 32 * 32) * product)
    return out[0], out[1], 1 - (out[0] + out[1])


def _rank_counts(b, Q=32, M=32):
    """The elimination of sp80022.matrix_rank, returning the three counts."""
    N = len(b) // (M * Q)
    blocks = b[:N * M * Q].reshape(N * M, Q).astype(np.uint32)
    rows_i = np.zeros(N * M, dtype=np.uint32)
    for i in range(Q):
        rows_i = (rows_i << np.uint32(1)) | blocks[:, i]
    rows_i = rows_i.reshape(N, M)
    counts = [0, 0, 0]
    for k in range(N):
        r = [int(x) for x in rows_i[k]]
        rank = 0
        for col in range(Q - 1, -1, -1):
            piv = None
            for i in range(rank, M):
                if (r[i] >> col) & 1:
                    piv = i
                    break
            if piv is None:
                continue
            r[rank], r[piv] = r[piv], r[rank]
            for i in range(rank + 1, M):
                if (r[i] >> col) & 1:
                    r[i] ^= r[rank]
            rank += 1
        counts[0 if rank == M else (1 if rank == M - 1 else 2)] += 1
    return N, counts


def matrix_rank(b):
    N, F = _rank_counts(b)
    if N == 0:
        return 0.0
    p32, p31, p30 = _rank_probabilities()
    chi = ((F[0] - N * p32) ** 2 / (N * p32) + (F[1] - N * p31) ** 2 / (N * p31)
           + (F[2] - N * p30) ** 2 / (N * p30))
    return float(math.exp(-chi / 2.0))


def _Pr(u, eta):
    """overlappingTemplateMatchings.c lines 96-110, with cephes lgam."""
    if u == 0:
        return math.exp(-eta)
    s = 0.0
    for l in range(1, u + 1):
        s += math.exp(-eta - u * math.log(2) + l * math.log(eta) - CE.lgam(l + 1)
                      + CE.lgam(u) - CE.lgam(l) - CE.lgam(u - l + 1))
    return s


def overlapping_template(b, m=9, M=1032):
    K = 5
    N = len(b) // M
    lam = (M - m + 1) / 2.0 ** m
    eta = lam / 2.0
    pi = [_Pr(i, eta) for i in range(K)]
    pi.append(1 - sum(pi))
    v = np.zeros(K + 1, dtype=np.int64)
    t = np.ones(m, dtype=np.uint8)
    for i in range(N):
        win = np.lib.stride_tricks.sliding_window_view(b[i * M:(i + 1) * M].astype(np.uint8), m)
        v[min(int((win == t).all(axis=1).sum()), K)] += 1
    chi = sum((v[i] - N * pi[i]) ** 2 / (N * pi[i]) for i in range(K + 1))
    return float(CE.igamc(K / 2.0, chi / 2.0))


def linear_complexity(b, M=500):
    """sp80022.linear_complexity with linearComplexity.c line 13: pi[0] = 0.01047."""
    N = len(b) // M
    K = 6
    pi = [0.01047, 0.03125, 0.12500, 0.50000, 0.25000, 0.06250, 0.020833]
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
    chi = sum((v[i] - N * pi[i]) ** 2 / (N * pi[i]) for i in range(K + 1))
    return float(CE.igamc(K / 2.0, chi / 2.0))


# Same names and order as sp80022.TESTS, so the two columns line up.
TESTS = [
    ("Frequency (monobit)",        lambda b: [frequency(b)]),
    ("Block frequency",            lambda b: [block_frequency(b)]),
    ("Cumulative sums",            cumulative_sums),
    ("Runs",                       lambda b: [runs(b)]),
    ("Longest run of ones",        lambda b: [longest_run(b)]),
    ("Binary matrix rank",         lambda b: [matrix_rank(b)]),
    ("DFT spectral",               lambda b: [dft_spectral(b)]),
    ("Non-overlapping template",   nonoverlapping_template),
    ("Overlapping template",       lambda b: [overlapping_template(b)]),
    ("Maurer universal",           lambda b: [universal(b)]),
    ("Approximate entropy",        lambda b: [approximate_entropy(b)]),
    ("Random excursions",          random_excursions),
    ("Random excursions variant",  random_excursions_variant),
    ("Serial",                     serial),
    ("Linear complexity",          lambda b: [linear_complexity(b)]),
]

# The names STS uses for its result directories, in the order of TESTS.
STS_DIRS = ["Frequency", "BlockFrequency", "CumulativeSums", "Runs", "LongestRun",
            "Rank", "FFT", "NonOverlappingTemplate", "OverlappingTemplate",
            "Universal", "ApproximateEntropy", "RandomExcursions",
            "RandomExcursionsVariant", "Serial", "LinearComplexity"]
