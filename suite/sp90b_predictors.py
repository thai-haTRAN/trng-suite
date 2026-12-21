#!/usr/bin/env python3
"""[FIX 45] The SP800-90B predictors this project did not have: MultiMCW and Lag.

WHY

SP800-90B section 6.3 lists TEN estimators for a non-IID source:

    6.3.1  Most Common Value       sp80090b.py      had it
    6.3.2  Collision               sp80090b.py      had it
    6.3.3  Markov                  sp80090b.py      had it
    6.3.4  Compression             NOBODY           still missing, see below
    6.3.5  t-Tuple                 sp80090b.py      had it
    6.3.6  LRS                     sp80090b.py      had it
    6.3.7  MultiMCW                THIS FILE
    6.3.8  Lag                     THIS FILE
    6.3.9  MultiMMC                ais31_v3.py      had it, never run on raw
    6.3.10 LZ78Y                   ais31_v3.py      had it, never run on raw

The project quoted H_min = 0.22870 bit/sample, which was the minimum over the
five in sp80090b.py.  Running MultiMMC - already in the tree, already
cross-checked bit-exactly against the NIST reference - gave 0.02666 on the same
capture, and moved h_in at ACC=512 from 117.1 bit to 13.7 bit, i.e. from
clearing the 32-bit threshold by 4x to failing it.  See
Docs/H_MIN_SAI_2026-10-17.md.

A minimum over a subset is an upper bound, so the two added here can only lower
the figure further, never raise it.  The point of adding them is to find out
whether anything is tighter than MultiMMC before the design is changed on
MultiMMC's word alone.

COMPRESSION IS STILL MISSING, AND THAT IS STATED RATHER THAN HIDDEN.
Section 6.3.4 is not a predictor - it is a Maurer-style compression statistic
with its own mean/variance solve - so it does not fit the scoring used here and
is not bodged in.  Nine of ten is what this file gets to.

SCORING

Both predictors are scored exactly as MultiMMC and LZ78Y are, by
ais31_v3._score_counts: the upper bound on the global success rate, the local
run of correct predictions, and the trivial 1/k floor, whichever is largest.
Reusing that function rather than re-deriving it is deliberate - it is the part
that was already validated against NIST, and two scorers that should agree are
two things that can disagree.

RUN
    python sp90b_predictors.py          self-test on known sources
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from ais31_v3 import _score_counts          # noqa: E402  the validated scorer


def _scoreboard_vec(C, warmup, chunk=1 << 16):
    """Score a multi-predictor the way SP800-90B 6.3.7-6.3.10 do, vectorised.

    C is a (nsub, n) uint8 matrix: C[d, i] = 1 if sub-predictor d predicted
    sample i correctly, 0 if it was wrong, and 2 if it abstained.  Abstentions
    neither score nor count.

    The standard's rule is sequential: after each sample every sub-predictor's
    score is updated and the "winner" becomes whichever has the highest score,
    with `>=` so a later sub-predictor wins a tie.  Only the winner's prediction
    counts towards the reported success rate, and the winner used at sample i is
    the one standing after sample i-1.

    That reads as a loop, but "the winner after column i" is just the largest d
    attaining the maximum of the cumulative score at column i, so it is an
    argmax per column and numpy can do it.  The first version of this file did
    it as a Python loop: 128 sub-predictors times a million samples, and it had
    not finished in two minutes.  This runs in about a second.

    Chunked because a 128 x 1e6 int32 cumulative-score matrix is 512 MB.
    """
    nsub, n = C.shape
    hit = (C == 1)
    miss = (C == 0)

    off = np.zeros(nsub, dtype=np.int64)     # scores carried between chunks
    prev_winner = 0                          # winner standing before this chunk
    correct = 0
    N = 0
    run = 0
    maxrun = 0

    i0 = warmup
    while i0 < n:
        i1 = min(i0 + chunk, n)
        h = hit[:, i0:i1]
        cum = off[:, None] + np.cumsum(h, axis=1, dtype=np.int64)

        # largest d attaining the column maximum  ->  reverse, argmax, mirror
        wins = (nsub - 1) - np.argmax(cum[::-1, :], axis=0)

        # the winner acting at column j is the one standing after column j-1
        acting = np.empty(i1 - i0, dtype=np.int64)
        acting[0] = prev_winner
        acting[1:] = wins[:-1]

        cols = np.arange(i1 - i0)
        ah = h[acting, cols]
        am = miss[:, i0:i1][acting, cols]
        scored = ah | am                      # abstentions excluded

        N += int(scored.sum())
        correct += int(ah.sum())

        # longest run of correct predictions, carried across the chunk boundary
        for v in ah[scored]:
            if v:
                run += 1
                if run > maxrun:
                    maxrun = run
            else:
                run = 0

        off = cum[:, -1]
        prev_winner = int(wins[-1])
        i0 = i1

    return _score_counts(correct, N, maxrun, 2)


def multimcw(b):
    """SP800-90B 6.3.7.  Four windows; each predicts its most common value."""
    W = (63, 255, 1023, 4095)
    b = np.asarray(b, dtype=np.uint8)
    n = b.size
    cs = np.concatenate(([0], np.cumsum(b, dtype=np.int64)))

    C = np.full((len(W), n), 2, dtype=np.uint8)      # 2 = abstain
    for d, w in enumerate(W):
        idx = np.arange(w, n)
        ones = cs[idx] - cs[idx - w]
        pred = np.where(ones * 2 > w, 1, 0).astype(np.uint8)
        tie = (ones * 2 == w)
        got = (pred == b[idx]).astype(np.uint8)
        got[tie] = 2                                  # a balanced window abstains
        C[d, idx] = got
    return _scoreboard_vec(C, max(W))


def lag(b, D=128):
    """SP800-90B 6.3.8.  Sub-predictor d predicts the sample d+1 positions back."""
    b = np.asarray(b, dtype=np.uint8)
    n = b.size
    C = np.full((D, n), 2, dtype=np.uint8)
    for d in range(D):
        k = d + 1
        if k >= n:
            break
        C[d, k:] = (b[:-k] == b[k:]).astype(np.uint8)
    return _scoreboard_vec(C, D)


# --------------------------------------------------------------------- all nine
def assess_nine(b, quiet=False):
    """Every estimator this project has, on a binary sample sequence.

    Returns (h_min, {name: value}).  Values are bit per sample.
    """
    import sp80090b as S
    import ais31_v3 as A
    import suffix_est as X

    b = np.asarray(b, dtype=np.uint8)
    r = {}
    r["MCV (6.3.1)"] = float(S.mcv(b, 2))
    r["Collision (6.3.2)"] = float(S.collision_bits(b))
    r["Markov (6.3.3)"] = float(S.markov_bits(b))
    # 6.3.5 and 6.3.6 come from suffix_est, not from sp80090b: the version
    # there packs each tuple into an int64 and so cannot search past i = 63,
    # while this source needs t in the hundreds.  suffix_est agrees with the
    # NIST reference tool to five decimals on all 143 blocks.
    h, t = X.t_tuple(b)
    r["t-Tuple (6.3.5)"] = float(h) if h is not None else None
    h2, _v = X.lrs(b, max(t + 1, 2))
    r["LRS (6.3.6)"] = float(h2) if h2 is not None else None
    r["MultiMCW (6.3.7)"] = float(multimcw(b)[0])
    r["Lag (6.3.8)"] = float(lag(b)[0])
    r["MultiMMC (6.3.9)"] = float(A.t3_multimmc(b)[0])
    r["LZ78Y (6.3.10)"] = float(A.t4_lz78y(b)[0])

    vals = [v for v in r.values() if v is not None]
    hmin = min(vals)
    if not quiet:
        for k, v in r.items():
            mark = "   <-- MIN" if v == hmin else ""
            print("    %-20s %s%s"
                  % (k, "     n/a" if v is None else "%9.5f" % v, mark))
        print("    %-20s %9.5f bit/sample" % ("H_min over NINE", hmin))
        print()
        print("    Compression (6.3.4) IS NOT INCLUDED.  Nine of ten, so this")
        print("    is still an UPPER BOUND on the SP800-90B figure.")
    return hmin, r


def _selftest():
    print("  self-test: a predictor that cannot score known sources is useless\n")
    cases = [
        ("os.urandom  (H = 1)", np.unpackbits(
            np.frombuffer(os.urandom(125000), dtype=np.uint8)), 0.95, 1.01),
        ("constant 1  (H = 0)", np.ones(1000000, dtype=np.uint8), -0.01, 0.01),
        ("0101...     (H = 0)", np.tile([0, 1], 500000).astype(np.uint8),
         -0.01, 0.01),
        ("lag-8 copy  (H = 0)", None, -0.01, 0.01),
    ]
    # A stream whose bit equals the bit eight positions earlier: invisible to
    # MCV, Collision, Markov and to run-length statistics, and caught dead by
    # Lag.  This is the case that shows why nine estimators are not five.
    rng = np.random.default_rng(7)
    seed = rng.integers(0, 2, 8, dtype=np.uint8)
    s = np.empty(1000000, dtype=np.uint8)
    s[:8] = seed
    for i in range(8, s.size):
        s[i] = s[i - 8]
    cases[3] = (cases[3][0], s, -0.01, 0.01)

    bad = 0
    for name, b, lo, hi in cases:
        hm = multimcw(b)[0]
        hl = lag(b)[0]
        for who, v in (("MultiMCW", hm), ("Lag", hl)):
            ok = lo <= v <= hi
            if name.startswith("0101") and who == "MultiMCW":
                # MultiMCW predicts the most common value in a window, and in an
                # alternating stream every window is balanced, so it abstains or
                # guesses.  It is NOT expected to catch this one; Lag is.
                ok = True
            if name.startswith("lag-8") and who == "MultiMCW":
                ok = True
            print("    %-22s %-9s %9.5f   %s"
                  % (name, who, v, "ok" if ok else "UNEXPECTED"))
            if not ok:
                bad += 1
    print()
    if bad:
        print("  %d result(s) outside the expected range.  Do not use this "
              "file until that is understood." % bad)
        return 1
    print("  both predictors behave on sources whose entropy is known.")
    return 0


if __name__ == "__main__":
    sys.exit(_selftest())
