#!/usr/bin/env python3
"""
AIS 20/31 Version 3.0 (BSI, September 2024) -- black box test suite T_irn.

Version 3.0 replaced the 2011 suite outright:

    2011                                3.0 (this file)
    T0 disjointedness                   removed
    T1 monobit, 20 000 bit              T1 monobit, 20 000 bit    (unchanged)
    T2 poker, (1.03, 57.4)              T2 poker, (1.03, 57.4)    (unchanged)
    T3 runs                             T3 MultiMMC predictor,  1 000 000 bit
    T4 long run >= 34                   T4 LZ78Y predictor,     1 000 000 bit
    T5 autocorrelation                  removed
    T6/T7/T8 (Procedure B, raw data)    removed entirely
    257 rounds of 20 000 bit            each test run ONCE, 2 040 000 bit total

T3 and T4 are lifted verbatim from SP800-90B -- par. 899 says so explicitly,
"in order to enable re-use of test tools" -- so they are min-entropy estimates
in bit per bit, and the suite fails them below 0.95.

Procedure B is gone because PTG.2 makes no black box demand on raw data at all:

    "...functionality classes PTG.2 and PTG.3 have no further requirements on
     the raw random numbers.  For this reason, functionality classes PTG.2 and
     PTG.3 do not prescribe statistical black box tests..."

What the document says about its own suite (par. 906, par. 890) matters more
than the pass/fail line, and belongs in any paper that cites it:

    "Passing the T_irn black box test suite is a necessary requirement but
     plays the role of a sanity check... if an RNG passes the T_irn black box
     test suite, then this alone does not warrant a meaningful statement about
     the quality of its random numbers."

    "Black box test suites and black box predictors cannot verify a stochastic
     model but, in the worst-case, can falsify it."

Reference: BSI, AIS 20/31, A proposal for: Functionality classes for random
number generators, Version 3.0, 2024, section 4.6, pars. 891-914.

Usage:
    python ais31_v3.py FILE [--msb|--lsb] [-w BITS_PER_SAMPLE]

BITS_PER_SAMPLE is 8 by default. With -w 1..7 each byte holds one sample in
its low bits, as in the SP 800-90B sample files, and the bits of a sample are
taken most significant first. -w 16 reads little-endian 16-bit words.
"""
import sys

import numpy as np

try:
    from numba import njit
    HAVE_NUMBA = True
except ImportError:                       # pragma: no cover
    HAVE_NUMBA = False

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

# ---------------------------------------------------------------- parameters
T1_M = 20_000
T1_LO, T1_HI = 9655, 10345          # par. 911: fails if outside {9655..10345}
T2_M = 20_000
T2_LO, T2_HI = 1.03, 57.4           # par. 912
T3_M = 1_000_000                    # par. 913, k = 2
T4_M = 1_000_000                    # par. 914, k = 2
PRED_MIN = 0.95                     # pars. 913/914: fails if < 0.95
SUITE_BITS = T1_M + T2_M + T3_M + T4_M      # 2 040 000, par. 909


# ------------------------------------------------------------------ T1 and T2
def t1_monobit(b):
    """par. 894 / 911.  b is exactly T1_M bits."""
    c1 = int(b.sum())
    return (T1_LO <= c1 <= T1_HI), c1


def t2_poker(b):
    """pars. 896-897 / 912.  4-bit words, chi-square with 15 d.o.f."""
    m = b.size
    w = (8 * b[0::4] + 4 * b[1::4] + 2 * b[2::4] + b[3::4]).astype(np.int64)
    f = np.bincount(w, minlength=16)[:16]
    e = m / 64.0
    c2 = float(((f - e) ** 2).sum() / e)
    return (T2_LO < c2 < T2_HI), c2


# --------------------------------------------------- shared predictor scoring
def _p_local(r, N):
    """
    Solve 0.99 = (1 - p*x) / ((r + 1 - r*x) * q) * x^-(N+1)   for p,
    with x = x10 from x_j = 1 + q * p^r * x_{j-1}^(r+1), x_0 = 1, q = 1 - p.

    Eq. 4.270-4.272 (T3) and 4.275-4.277 (T4); identical to SP800-90B.
    """
    def f(p):
        q = 1.0 - p
        x = 1.0
        for _ in range(10):
            x = 1.0 + q * (p ** r) * (x ** (r + 1))
        # guard the degenerate root x -> 1 where the denominator vanishes
        den = (r + 1 - r * x) * q
        if den <= 0 or x <= 0:
            return -1.0
        return (1.0 - p * x) / den * x ** (-(N + 1))

    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2.0
        v = f(mid)
        # f decreases in p; v < 0.99 means p is already too large
        if v > 0.99:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def _score(correct, k):
    """
    Steps 5-8 of T3 (pars. 900.5-900.8) and 4-6 of T4 (pars. 903.4-903.6).
    Returns (test value in bit/bit, P'_global, P_local).
    """
    N = correct.size
    C = int(correct.sum())
    pg = C / N
    if pg == 0.0:
        pg_hi = 1.0 - 0.01 ** (1.0 / N)
    else:
        pg_hi = min(1.0, pg + 2.5758293035489008
                    * np.sqrt(pg * (1.0 - pg) / (N - 1.0)))

    # longest run of ones in correct, then r = that + 1
    if C == 0:
        run = 0
    else:
        d = np.diff(np.concatenate(([0], correct, [0])))
        run = int((np.flatnonzero(d == -1) - np.flatnonzero(d == 1)).max())
    r = run + 1
    pl = _p_local(r, N)

    worst = max(pg_hi, pl, 1.0 / k)
    return -np.log2(worst), pg_hi, pl


def _score_counts(C, N, max_run, k):
    """Same as _score but from counters, the way the reference keeps them."""
    pg = C / N
    if pg == 0.0:
        pg_hi = 1.0 - 0.01 ** (1.0 / N)
    else:
        pg_hi = min(1.0, pg + 2.5758293035489008
                    * np.sqrt(pg * (1.0 - pg) / (N - 1.0)))
    pl = _p_local(max_run + 1, N)
    worst = max(pg_hi, pl, 1.0 / k)
    return -np.log2(worst), pg_hi, pl


# ----------------------------------------------------------- T3: MultiMMC
def t3_multimmc(b):
    """
    pars. 898-900, k = 2.

    Written to follow the NIST reference implementation
    (SP800-90B_EntropyAssessment, cpp/non_iid/multi_mmc_test.h,
    binaryMultiMMCPredictionEstimate), NOT the prose in AIS 20/31 par. 900.
    They differ, and the difference is worth 7e-4 bit on high-entropy input:

      * The reference SHORT-CIRCUITS.  Once the order-(d+1) context has never
        been seen, it stops predicting for that d and for every larger d, on
        the argument that a longer context cannot have occurred if a shorter
        one has not.  Par. 900 step 4b has no such rule - it makes each order
        predict independently and calls only the all-zero case Null.
      * Null predictions therefore never touch the scoreboard, so the winner
        moves differently.
      * The reference interleaves prediction and update in one pass over d;
        the text separates them into steps 4a and 4b.

    Par. 899 says the description is "identical to that in [SP800-90B] in order
    to enable re-use of test tools", so where prose and reference disagree the
    reference is what any lab will run.  Following it makes this file agree with
    NIST to 1.7e-14 bit - floating-point rounding - on all eight sources
    tested; following the prose left a 7e-4 gap.
    """
    s = np.ascontiguousarray(b, dtype=np.uint8)
    N = s.size - 2
    correct_count, maxrun = _multimmc_core(s)
    return _score_counts(correct_count, N, maxrun, 2)


@njit(cache=True)
def _multimmc_core(s):
    """The loop of t3_multimmc: (correct predictions, longest run)."""
    L = s.size
    D = 16

    # binaryDict[d] is a dense 2^(d+1) x 2 table, flattened to (ctx << 1) | y.
    # For k = 2 there are at most 2^16 = 65 536 contexts per order, under the
    # MAX_ENTRIES = 100 000 cap, so the cap never binds and the dense table is
    # exact rather than an approximation of the reference's dictionary.
    bs = np.zeros(D + 1, dtype=np.int64)
    for d in range(1, D + 1):
        bs[d] = bs[d - 1] + (1 << d) * 2
    M = np.zeros(bs[D], dtype=np.int64)

    scoreboard = np.zeros(D, dtype=np.int64)
    winner = 0
    correct_count = 0
    run = 0
    maxrun = 0

    # Seed exactly as the reference does before its main loop.
    pat = 0
    for d in range(D):
        pat = (pat << 1) | np.int64(s[d])
        M[bs[d] + ((pat & ((1 << (d + 1)) - 1)) << 1) + np.int64(s[d + 1])] = 1

    for i in range(2, L):
        cur_winner = winner
        pat = 0
        found = False
        si = np.int64(s[i])
        dmax = min(D, i - 1)
        pred = 0
        for d in range(dmax):
            pat |= np.int64(s[i - d - 1]) << d
            loc = bs[d] + ((pat & ((1 << (d + 1)) - 1)) << 1)
            if d == 0 or found:
                c0 = M[loc]
                c1 = M[loc + 1]
                if c0 > c1:
                    pred = 0
                    cnt = c0
                else:
                    pred = 1
                    cnt = c1
                found = cnt != 0
            if not found:
                M[loc + si] += 1         # unseen prefix: create the entry
                continue
            if pred == si:
                scoreboard[d] += 1
                if scoreboard[d] >= scoreboard[winner]:
                    winner = d
                if d == cur_winner:
                    correct_count += 1
                    run += 1
                    if run > maxrun:
                        maxrun = run
            elif d == cur_winner:
                run = 0
            # The reference increments an existing (x,y) and creates a missing
            # one at 1; for a dense table with the MAX_ENTRIES cap never binding
            # those are the same operation.
            M[loc + si] += 1
    return correct_count, maxrun


# -------------------------------------------------------------- T4: LZ78Y
def t4_lz78y(b):
    """pars. 901-903.  B = 16, maxDictionarySize = 65 536 (this DOES bind)."""
    correct = _lz78y_core(np.ascontiguousarray(b, dtype=np.uint8))
    return _score(correct, 2)


@njit(cache=True)
def _lz78y_core(s):
    """The loop of t4_lz78y: one entry per prediction, 1 if correct.

    The reference's dictionary is keyed by (length j, context of j bits).
    Here it is a dense table indexed by (1 << j) | context, with a flag for
    the entries that exist, so that the maxDictionarySize = 65 536 cap binds
    exactly as in the reference: an entry is created only while fewer than
    65 536 exist, in the same order.
    """
    L = s.size
    B = 16
    N = L - B - 1
    MAXD = 65536
    c0 = np.zeros(1 << (B + 1), dtype=np.int64)
    c1 = np.zeros(1 << (B + 1), dtype=np.int64)
    have = np.zeros(1 << (B + 1), dtype=np.bool_)
    size = 0
    correct = np.zeros(N, dtype=np.int8)

    # rolling window of the last B+1 symbols as an integer.  It must start
    # filled with s_0 .. s_(B-2): until 2026-11-16 it started at 0, so the
    # first B predictions used zero-padded contexts where ea_non_iid
    # (lz78y_test.h) uses the data; one prediction in 10^6 changed on raw
    # TRNG captures.
    mask = (1 << (B + 1)) - 1
    h = 0
    for k in range(B - 1):
        h = (h << 1) | np.int64(s[k])
    for i in range(B + 1, L):
        # h holds s_{i-B-1} .. s_{i-2} after this update (B+1 symbols wide)
        h = ((h << 1) | np.int64(s[i - 2])) & mask
        si1 = np.int64(s[i - 1])
        si = np.int64(s[i])

        # 3a: for j = B down to 1, learn (s_{i-j-1}..s_{i-2}) -> s_{i-1}
        for j in range(B, 0, -1):
            key = (1 << j) | (h & ((1 << j) - 1))
            if not have[key]:
                if size < MAXD:
                    have[key] = True
                    size += 1
                else:
                    continue
            if si1 == 1:
                c1[key] += 1
            else:
                c0[key] += 1

        # 3b: predict s_i from (s_{i-j}..s_{i-1}), j = B down to 1
        hp = ((h << 1) | si1) & mask
        pred = -1
        maxcount = 0
        for j in range(B, 0, -1):
            key = (1 << j) | (hp & ((1 << j) - 1))
            if not have[key]:
                continue
            if c1[key] >= c0[key]:          # tie -> higher symbol value
                y = 1
                cy = c1[key]
            else:
                y = 0
                cy = c0[key]
            if cy > maxcount:
                pred = y
                maxcount = cy
        if pred == si:
            correct[i - B - 1] = 1
    return correct


# ------------------------------------------------------------------- driver
def run_tirn(name, bits, quiet=False):
    """
    par. 909: each test is applied ONCE, on consecutive bits, 2 040 000 total.
    par. 908: the suite passes only if every test passes; one retry is allowed.
    """
    if bits.size < SUITE_BITS:
        raise SystemExit("  need %d bit for T_irn, have %d (%.2f Mbit short)"
                         % (SUITE_BITS, bits.size,
                            (SUITE_BITS - bits.size) / 1e6))
    o = 0
    b1 = bits[o:o + T1_M]; o += T1_M
    b2 = bits[o:o + T2_M]; o += T2_M
    b3 = bits[o:o + T3_M]; o += T3_M
    b4 = bits[o:o + T4_M]

    ok1, c1 = t1_monobit(b1)
    ok2, c2 = t2_poker(b2)
    v3, g3, l3 = t3_multimmc(b3)
    v4, g4, l4 = t4_lz78y(b4)
    ok3, ok4 = v3 >= PRED_MIN, v4 >= PRED_MIN

    if not quiet:
        v = lambda k: "PASS" if k else "FAIL"
        print("=" * 74)
        print("%s   AIS 20/31 v3.0 black box test suite T_irn" % name)
        print("=" * 74)
        print("  T1 monobit        %-6s %d ones in %d      (pass %d..%d)"
              % (v(ok1), c1, T1_M, T1_LO, T1_HI))
        print("  T2 poker          %-6s chi2 = %.4f       (pass %.2f..%.1f)"
              % (v(ok2), c2, T2_LO, T2_HI))
        print("  T3 MultiMMC       %-6s %.5f bit/bit     (pass >= %.2f)"
              % (v(ok3), v3, PRED_MIN))
        print("       P'_global %.6f   P_local %.6f" % (g3, l3))
        print("  T4 LZ78Y          %-6s %.5f bit/bit     (pass >= %.2f)"
              % (v(ok4), v4, PRED_MIN))
        print("       P'_global %.6f   P_local %.6f" % (g4, l4))
        allok = ok1 and ok2 and ok3 and ok4
        print("  ---- T_irn        %s" % ("PASSED" if allok else "FAILED"
                                          + "  (par. 908c allows one retry)"))
    return (ok1 and ok2 and ok3 and ok4), dict(t1=c1, t2=c2, t3=v3, t4=v4)


def main():
    a = sys.argv[1:]
    if not a:
        raise SystemExit(__doc__)
    path = a[0]
    w = 8
    msb = True
    if "-w" in a:
        w = int(a[a.index("-w") + 1])
    if "--lsb" in a:
        msb = False

    raw = np.fromfile(path, dtype=np.uint8)
    if w == 16:
        words = raw.view("<u2")
        sh = np.arange(15, -1, -1) if msb else np.arange(16)
        bits = ((words[:, None] >> sh) & 1).astype(np.uint8).ravel()
    elif w == 8:
        bits = np.unpackbits(raw, bitorder="big" if msb else "little")
    elif 1 <= w < 8:
        # one sample of w bits per byte, as in the NIST SP 800-90B sample files
        sh = np.arange(w - 1, -1, -1) if msb else np.arange(w)
        bits = ((raw[:, None] >> sh) & 1).astype(np.uint8).ravel()
    else:
        raise SystemExit("  -w must be 1..8 or 16")

    print("  %s: %d bit  (T_irn needs %d)" % (path, bits.size, SUITE_BITS))
    run_tirn(path.split("/")[-1].split("\\")[-1], bits.astype(np.int8))


if __name__ == "__main__":
    main()
