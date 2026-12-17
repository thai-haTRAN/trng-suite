#!/usr/bin/env python3
"""
NIST SP800-22 Rev 1a, the fifteen tests, on a bit stream.

Written to answer one question: which of these tests notice that a stream has no
entropy in it?  Thresholds and constants are from the publication.  The whole
file self-tests on os.urandom, which must pass everything - an implementation
that fails its own control proves nothing about the streams under test.

Reported per test: the number of 1 000 000-bit sequences whose p-value >= 0.01,
which is the usual convention for reporting SP 800-22 results.
"""
import numpy as np
from scipy.special import erfc, gammaincc

ALPHA = 0.01


# --------------------------------------------------------------------- helpers
def _pm1(b):
    return 2.0 * b.astype(np.float64) - 1.0


def frequency(b):
    s = abs(_pm1(b).sum()) / np.sqrt(len(b))
    return float(erfc(s / np.sqrt(2)))


def block_frequency(b, M=20000):
    N = len(b) // M
    pi = b[:N * M].reshape(N, M).mean(axis=1)
    chi = 4.0 * M * ((pi - 0.5) ** 2).sum()
    return float(gammaincc(N / 2.0, chi / 2.0))


def runs(b):
    n = len(b)
    pi = b.mean()
    if abs(pi - 0.5) >= 2.0 / np.sqrt(n):
        return 0.0
    v = int((b[1:] != b[:-1]).sum()) + 1
    num = abs(v - 2.0 * n * pi * (1 - pi))
    den = 2.0 * np.sqrt(2.0 * n) * pi * (1 - pi)
    return float(erfc(num / den))


def longest_run(b):
    M, K, N = 10000, 6, len(b) // 10000
    pi = [0.0882, 0.2092, 0.2483, 0.1933, 0.1208, 0.0675, 0.0727]
    v = np.zeros(K + 1, dtype=np.int64)
    for i in range(N):
        blk = b[i * M:(i + 1) * M]
        best = cur = 0
        for x in blk:
            cur = cur + 1 if x else 0
            if cur > best:
                best = cur
        j = min(max(best - 10, 0), K)
        v[j] += 1
    chi = sum((v[i] - N * pi[i]) ** 2 / (N * pi[i]) for i in range(K + 1))
    return float(gammaincc(K / 2.0, chi / 2.0))


def matrix_rank(b, Q=32, M=32):
    """Rows packed into 32-bit integers - elimination is then a few XORs."""
    N = len(b) // (M * Q)
    if N == 0:
        return 0.0
    blocks = b[:N * M * Q].reshape(N * M, Q).astype(np.uint32)
    rows_i = np.zeros(N * M, dtype=np.uint32)
    for i in range(Q):
        rows_i = (rows_i << np.uint32(1)) | blocks[:, i]
    rows_i = rows_i.reshape(N, M)
    counts = np.zeros(3, dtype=np.int64)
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
    p = [0.2888, 0.5776, 0.1336]
    chi = sum((counts[i] - N * p[i]) ** 2 / (N * p[i]) for i in range(3))
    return float(np.exp(-chi / 2.0))


def dft_spectral(b):
    n = len(b)
    s = np.abs(np.fft.rfft(_pm1(b)))[:n // 2]
    t = np.sqrt(np.log(1.0 / 0.05) * n)
    n0 = 0.95 * n / 2.0
    n1 = float((s < t).sum())
    d = (n1 - n0) / np.sqrt(n * 0.95 * 0.05 / 4.0)
    return float(erfc(abs(d) / np.sqrt(2)))


def _templates(m=9):
    """Aperiodic templates of length m, the standard construction."""
    out = []
    for v in range(1 << m):
        bits = [(v >> (m - 1 - i)) & 1 for i in range(m)]
        periodic = False
        for p in range(1, m):
            if bits[:m - p] == bits[p:]:
                periodic = True
                break
        if not periodic:
            out.append(bits)
    return out


_TPL = None


def nonoverlapping_template(b, m=9, N=8):
    """All 148 templates in one pass.

    The templates are APERIODIC by construction - no proper prefix equals a
    proper suffix - so an occurrence cannot overlap another occurrence of the
    same template.  Counting match positions therefore already counts
    non-overlapping occurrences, and one bincount over the rolling m-bit codes
    gives every template's count at once.
    """
    global _TPL
    if _TPL is None:
        _TPL = _templates(m)[:148]
    codes_t = np.array([int("".join(map(str, t)), 2) for t in _TPL])
    M = len(b) // N
    mu = (M - m + 1) / 2.0 ** m
    var = M * (1.0 / 2.0 ** m - (2.0 * m - 1.0) / 2.0 ** (2 * m))

    w = np.zeros((len(codes_t), N))
    for i in range(N):
        blk = b[i * M:(i + 1) * M].astype(np.int64)
        code = np.zeros(len(blk) - m + 1, dtype=np.int64)
        for j in range(m):
            code = (code << 1) | blk[j:len(blk) - m + 1 + j]
        cnt = np.bincount(code, minlength=1 << m)
        w[:, i] = cnt[codes_t]
    chi = ((w - mu) ** 2 / var).sum(axis=1)
    return [float(x) for x in gammaincc(N / 2.0, chi / 2.0)]


def overlapping_template(b, m=9, M=1032):
    N = len(b) // M
    pi = [0.364091, 0.185659, 0.139381, 0.100571, 0.070432, 0.139865]
    t = np.ones(m, dtype=np.uint8)
    v = np.zeros(6, dtype=np.int64)
    for i in range(N):
        blk = b[i * M:(i + 1) * M].astype(np.uint8)
        win = np.lib.stride_tricks.sliding_window_view(blk, m)
        cnt = int((win == t).all(axis=1).sum())
        v[min(cnt, 5)] += 1
    chi = sum((v[i] - N * pi[i]) ** 2 / (N * pi[i]) for i in range(6))
    return float(gammaincc(5 / 2.0, chi / 2.0))


_UNI = {6: (5.2177052, 2.954), 7: (6.1962507, 3.125), 8: (7.1836656, 3.238),
        9: (8.1764248, 3.311), 10: (9.1723243, 3.356), 11: (10.170032, 3.384),
        12: (11.168765, 3.401), 13: (12.168070, 3.410), 14: (13.167693, 3.416),
        15: (14.167488, 3.419), 16: (15.167379, 3.421)}


def universal(b, L=7, Q=1280):
    n = len(b)
    K = n // L - Q
    blocks = b[:(Q + K) * L].reshape(Q + K, L)
    w = np.zeros(Q + K, dtype=np.int64)
    for i in range(L):
        w = (w << 1) | blocks[:, i]
    table = np.zeros(1 << L, dtype=np.int64)
    for i in range(Q):
        table[w[i]] = i + 1
    total = 0.0
    for i in range(Q, Q + K):
        total += np.log2(i + 1 - table[w[i]])
        table[w[i]] = i + 1
    fn = total / K
    exp, var = _UNI[L]
    c = 0.7 - 0.8 / L + (4 + 32.0 / L) * (K ** (-3.0 / L)) / 15
    sigma = c * np.sqrt(var / K)
    return float(erfc(abs((fn - exp) / (np.sqrt(2) * sigma))))


def approximate_entropy(b, m=10):
    n = len(b)

    def phi(mm):
        if mm == 0:
            return 0.0
        x = np.concatenate([b, b[:mm - 1]]).astype(np.int64)
        win = np.lib.stride_tricks.sliding_window_view(x, mm)[:n]
        v = np.zeros(n, dtype=np.int64)
        for i in range(mm):
            v = (v << 1) | win[:, i]
        c = np.bincount(v, minlength=1 << mm) / n
        c = c[c > 0]
        return float((c * np.log(c)).sum())

    ap = phi(m) - phi(m + 1)
    chi = 2.0 * n * (np.log(2) - ap)
    return float(gammaincc(2.0 ** (m - 1), chi / 2.0))


def cumulative_sums(b):
    x = _pm1(b)
    out = []
    for s in (np.cumsum(x), np.cumsum(x[::-1])):
        z = np.abs(s).max()
        n = len(b)
        from scipy.stats import norm
        k1 = np.arange(int((-n / z + 1) / 4), int((n / z - 1) / 4) + 1)
        t1 = (norm.cdf((4 * k1 + 1) * z / np.sqrt(n))
              - norm.cdf((4 * k1 - 1) * z / np.sqrt(n))).sum()
        k2 = np.arange(int((-n / z - 3) / 4), int((n / z - 1) / 4) + 1)
        t2 = (norm.cdf((4 * k2 + 3) * z / np.sqrt(n))
              - norm.cdf((4 * k2 + 1) * z / np.sqrt(n))).sum()
        out.append(float(1.0 - t1 + t2))
    return out


_EXC_PI = {
    1: [0.5000, 0.2500, 0.1250, 0.0625, 0.0312, 0.0312],
    2: [0.7500, 0.0625, 0.0469, 0.0352, 0.0264, 0.0791],
    3: [0.8333, 0.0278, 0.0231, 0.0193, 0.0161, 0.0804],
    4: [0.8750, 0.0156, 0.0137, 0.0120, 0.0105, 0.0733],
    5: [0.9000, 0.0100, 0.0090, 0.0081, 0.0073, 0.0656],
    6: [0.9167, 0.0069, 0.0064, 0.0058, 0.0053, 0.0588],
    7: [0.9286, 0.0051, 0.0047, 0.0044, 0.0041, 0.0531],
}


def random_excursions(b):
    s = np.cumsum(_pm1(b)).astype(np.int64)
    s = np.concatenate(([0], s, [0]))
    zeros = np.flatnonzero(s == 0)
    J = len(zeros) - 1
    if J < 500:
        return []
    cyc = np.cumsum(s == 0) - 1          # cycle index of every position
    ps = []
    for x in (-4, -3, -2, -1, 1, 2, 3, 4):
        hits = cyc[s == x]
        per = np.bincount(hits, minlength=J)[:J]
        v = np.bincount(np.minimum(per, 5), minlength=6)
        pi = _EXC_PI[abs(x)]
        chi = sum((v[k] - J * pi[k]) ** 2 / (J * pi[k]) for k in range(6))
        ps.append(float(gammaincc(5 / 2.0, chi / 2.0)))
    return ps


def random_excursions_variant(b):
    s = np.cumsum(_pm1(b)).astype(np.int64)
    s = np.concatenate(([0], s, [0]))
    J = int((s == 0).sum()) - 1
    if J < 500:
        return []
    ps = []
    for x in list(range(-9, 0)) + list(range(1, 10)):
        xi = int((s == x).sum())
        p = erfc(abs(xi - J) / np.sqrt(2.0 * J * (4 * abs(x) - 2)))
        ps.append(float(p))
    return ps


def serial(b, m=16):
    n = len(b)

    def psi2(mm):
        if mm <= 0:
            return 0.0
        x = np.concatenate([b, b[:mm - 1]]).astype(np.int64)
        win = np.lib.stride_tricks.sliding_window_view(x, mm)[:n]
        v = np.zeros(n, dtype=np.int64)
        for i in range(mm):
            v = (v << 1) | win[:, i]
        c = np.bincount(v, minlength=1 << mm).astype(np.float64)
        return float((c ** 2).sum() * (2 ** mm) / n - n)

    p0, p1, p2 = psi2(m), psi2(m - 1), psi2(m - 2)
    d1, d2 = p0 - p1, p0 - 2 * p1 + p2
    return [float(gammaincc(2 ** (m - 2), d1 / 2.0)),
            float(gammaincc(2 ** (m - 3), d2 / 2.0))]


def _berlekamp_massey(seq):
    """Polynomials as Python ints - one XOR per step instead of a loop."""
    c, b_ = 1, 1
    l, m = 0, -1
    hist = 0                       # bit j holds s[i-1-j]
    for i, si in enumerate(seq):
        d = si ^ (bin((c >> 1) & hist).count("1") & 1)
        if d:
            t = c
            c ^= b_ << (i - m)
            if l <= i // 2:
                l = i + 1 - l
                m = i
                b_ = t
        hist = (hist << 1) | int(si)
    return l


def linear_complexity(b, M=500):
    N = len(b) // M
    K = 6
    pi = [0.010417, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833]
    mu = M / 2.0 + (9.0 + (-1) ** (M + 1)) / 36.0 - (M / 3.0 + 2.0 / 9.0) / 2 ** M
    v = np.zeros(K + 1, dtype=np.int64)
    for i in range(N):
        l = _berlekamp_massey(b[i * M:(i + 1) * M].tolist())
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
    return float(gammaincc(K / 2.0, chi / 2.0))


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


def run(name, data, nseq=12, seqbits=1000000, quiet=False):
    bits = np.unpackbits(np.frombuffer(data, dtype=np.uint8))
    nseq = min(nseq, len(bits) // seqbits)
    results = {}
    for tname, fn in TESTS:
        ok = 0
        tot = 0
        worst = 1.0
        for i in range(nseq):
            ps = fn(bits[i * seqbits:(i + 1) * seqbits])
            for p in ps:
                tot += 1
                if p >= ALPHA:
                    ok += 1
                worst = min(worst, p)
        results[tname] = (ok, tot, worst)
        if not quiet:
            print("    %-28s %4d/%-4d   worst p = %.4g"
                  % (tname, ok, tot, worst))
    return results


if __name__ == "__main__":
    import os
    print("SP800-22 self-test on os.urandom (12 x 1 Mbit)")
    run("control", os.urandom(1600000))
