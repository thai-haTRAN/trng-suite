#!/usr/bin/env python3
"""Exact 6.3.5 t-Tuple and 6.3.6 LRS, via a suffix array.

WHY THIS FILE EXISTS

sp80090b.py computed both by packing every i-tuple into an int64 and counting
unique values.  That caps i at 63 for a binary alphabet, and it had much
tighter caps than that - tmax = 8 and vmax = 32.  On this project's captures
the NIST reference tool finds t = 273, so the search was stopping two orders
of magnitude early and returning the answer for a SHORT tuple, which is a
HIGHER min-entropy.  On one 80,000-bit block it returned 0.33146 where the
reference returns 0.02401: fourteen times too high, with no warning.

A suffix array removes the cap entirely.  For every tuple length i:

  * the suffixes sharing an i-symbol prefix are exactly the maximal runs of
    the LCP array whose values are all >= i;
  * so the count of the most common i-tuple is the largest such run, plus one;
  * and the collision sum that 6.3.6 needs is the sum of C(c, 2) over the runs.

Both come from one pass per i over an array that is already built, so the
search can run to the longest repeated substring without the cost exploding.

SUFFIXES SHORTER THAN i DO NOT COUNT.  There are n - i + 1 tuples of length i,
starting at 0 .. n - i; a suffix starting later is shorter than i and is not
an i-tuple.  Dropping one out of the middle of a run does not split the run,
because the LCP of the two suffixes either side is the minimum over the span
and that minimum is still >= i.  So the runs are found once over everything
and only the members are filtered.

VALIDATION
    python suffix_est.py --check <nist90b.csv> <Data dir>
compares both estimators against the reference tool's own figures, block by
block, and prints the worst disagreement.
"""
import os
import sys

import numpy as np

Z = 2.576                       # 99 % one-sided, as in sp80090b.py


def _upper(p, n):
    return min(1.0, p + Z * np.sqrt(p * (1.0 - p) / (n - 1.0)))


def suffix_array(s):
    """Prefix doubling.  s is an integer array; returns the suffix array."""
    s = np.asarray(s)
    n = s.size
    if n == 0:
        return np.empty(0, dtype=np.int64)
    rank = np.unique(s, return_inverse=True)[1].astype(np.int64)
    k = 1
    while True:
        second = np.full(n, -1, dtype=np.int64)
        if k < n:
            second[:n - k] = rank[k:]
        order = np.lexsort((second, rank))
        a = rank[order]
        b = second[order]
        new = np.zeros(n, dtype=np.int64)
        if n > 1:
            new[1:] = np.cumsum((a[1:] != a[:-1]) | (b[1:] != b[:-1]))
        rank2 = np.empty(n, dtype=np.int64)
        rank2[order] = new
        rank = rank2
        if rank.max() == n - 1 or k >= n:
            break
        k *= 2
    return np.argsort(rank, kind="stable").astype(np.int64)


def lcp_array(s, sa):
    """Kasai.  lcp[i] is the common prefix of sa[i-1] and sa[i]; lcp[0] = 0.
    Python lists instead of numpy scalars: about 20 times faster per step."""
    s = bytes(np.asarray(s, dtype=np.uint8)) if np.asarray(s).max(initial=0) < 256 else list(np.asarray(s))
    n = len(s)
    sal = np.asarray(sa).tolist()
    rank = [0] * n
    for r, p in enumerate(sal):
        rank[p] = r
    lcp = [0] * n
    h = 0
    for i in range(n):
        r = rank[i]
        if r > 0:
            j = sal[r - 1]
            while i + h < n and j + h < n and s[i + h] == s[j + h]:
                h += 1
            lcp[r] = h
            if h:
                h -= 1
        else:
            h = 0
    return np.array(lcp, dtype=np.int64)


def lcp_intervals(lcp):
    """Bottom-up traversal of the LCP intervals (Abouelhoda et al.).

    Yields (ell, parent, size): an interval of `size` consecutive suffixes
    sharing exactly an `ell`-symbol prefix, whose enclosing interval has
    value `parent` < ell.  For every tuple length i with parent < i <= ell the
    interval is one equivalence class of i-tuples, and every class arises so
    exactly once.  The root (ell = 0) is not yielded.
    """
    L = np.asarray(lcp).tolist()
    n = len(L)
    st_l = [0]
    st_b = [0]
    out_l, out_p, out_s = [], [], []
    for k in range(1, n + 1):
        cur = L[k] if k < n else 0
        lb = k - 1
        while cur < st_l[-1]:
            ell = st_l.pop()
            lb = st_b.pop()
            out_l.append(ell)
            out_p.append(max(cur, st_l[-1]))
            out_s.append(k - lb)
        if cur > st_l[-1]:
            st_l.append(cur)
            st_b.append(lb)
    return (np.array(out_l, dtype=np.int64), np.array(out_p, dtype=np.int64),
            np.array(out_s, dtype=np.int64))


def tuple_tables(x):
    """Q[i] = count of the most common i-tuple and S[i] = sum of C(c, 2) over
    the i-tuple classes, for i = 0 .. vmax + 1, from one suffix array.

    A class at length i + 1 lies inside a class at length i, so Q[i] is the
    largest interval with ell >= i.  S comes from a difference array over
    (parent, ell].  O(n) after the suffix array; the per-i scan of
    _classes was O(n * vmax), hours on oversampled raw bits.
    """
    x = np.asarray(x)
    sa = suffix_array(x)
    lcp = lcp_array(x, sa)
    vmax = int(lcp.max()) if lcp.size else 0
    ell, par, size = lcp_intervals(lcp)
    Q = np.zeros(vmax + 2, dtype=np.int64)
    np.maximum.at(Q, ell, size)
    Q = np.maximum.accumulate(Q[::-1])[::-1].copy()
    Q[vmax + 1] = 0
    d = np.zeros(vmax + 2, dtype=np.int64)
    pairs = size * (size - 1) // 2
    np.add.at(d, par + 1, pairs)
    np.add.at(d, ell + 1, -pairs)
    S = np.cumsum(d)
    return Q, S, vmax


def _classes(sa, lcp, i, n):
    """Sizes of the i-tuple equivalence classes, counting only real tuples."""
    big = lcp >= i                       # lcp[k] relates sa[k-1] and sa[k]
    valid = (sa <= n - i).astype(np.int64)
    # A run of `big` from k0..k1 groups suffixes sa[k0-1 .. k1].
    idx = np.flatnonzero(big)
    if idx.size == 0:
        return np.empty(0, dtype=np.int64)
    brk = np.flatnonzero(np.diff(idx) != 1)
    starts = np.concatenate([[idx[0]], idx[brk + 1]])
    ends = np.concatenate([idx[brk], [idx[-1]]])
    cum = np.concatenate([[0], np.cumsum(valid)])
    return cum[ends + 1] - cum[starts - 1]


def t_tuple_slow(x, thresh=35):
    """6.3.5.  Returns (h, t); t is the largest tuple length still seen
    `thresh` times.  (None, 0) only if even a single symbol is that rare,
    which cannot happen for real data."""
    x = np.asarray(x)
    n = x.size
    sa = suffix_array(x)
    lcp = lcp_array(x, sa)
    best = 0.0
    t = 0
    vmax = int(lcp.max()) if lcp.size else 0
    for i in range(1, vmax + 2):
        if i == 1:
            _, cnt = np.unique(x, return_counts=True)
            q = int(cnt.max())
        else:
            c = _classes(sa, lcp, i, n)
            q = int(c.max()) if c.size else 0
        if q < thresh:
            break
        t = i
        best = max(best, (q / float(n - i + 1)) ** (1.0 / i))
    if t == 0:
        return None, 0
    return -np.log2(_upper(best, n)), t


def lrs_slow(x, u_start):
    """6.3.6.  Returns (h, v); v is the longest repeated substring."""
    x = np.asarray(x)
    n = x.size
    sa = suffix_array(x)
    lcp = lcp_array(x, sa)
    v = int(lcp.max()) if lcp.size else 0
    if v < u_start:
        return None, v
    best = 0.0
    for i in range(u_start, v + 1):
        c = _classes(sa, lcp, i, n)
        c = c[c > 1]
        if c.size == 0:
            break
        m = n - i + 1
        num = float((c * (c - 1) // 2).sum())
        den = m * (m - 1) / 2.0
        best = max(best, (num / den) ** (1.0 / i))
    if best <= 0.0:
        return None, v
    return -np.log2(_upper(best, n)), v


def t_tuple(x, thresh=35, tables=None):
    """6.3.5.  Returns (h, t); t is the largest tuple length still seen
    `thresh` times.  (None, 0) only if even a single symbol is that rare,
    which cannot happen for real data.  Same arithmetic as t_tuple_slow."""
    x = np.asarray(x)
    n = x.size
    Q, _, vmax = tables if tables is not None else tuple_tables(x)
    best = 0.0
    t = 0
    for i in range(1, vmax + 2):
        if i == 1:
            _, cnt = np.unique(x, return_counts=True)
            q = int(cnt.max())
        else:
            q = int(Q[i])
        if q < thresh:
            break
        t = i
        best = max(best, (q / float(n - i + 1)) ** (1.0 / i))
    if t == 0:
        return None, 0
    return -np.log2(_upper(best, n)), t


def lrs(x, u_start, tables=None):
    """6.3.6.  Returns (h, v); v is the longest repeated substring.
    Same arithmetic as lrs_slow."""
    x = np.asarray(x)
    n = x.size
    _, S, v = tables if tables is not None else tuple_tables(x)
    if v < u_start:
        return None, v
    best = 0.0
    for i in range(u_start, v + 1):
        num_i = int(S[i])
        if num_i == 0:
            break
        m = n - i + 1
        num = float(num_i)
        den = m * (m - 1) / 2.0
        best = max(best, (num / den) ** (1.0 / i))
    if best <= 0.0:
        return None, v
    return -np.log2(_upper(best, n)), v


def _check(csv_path, data_dir, blk=80000, limit=None):
    import csv as _csv
    rows = [r for r in _csv.DictReader(open(csv_path, encoding="utf-8"))]
    worst = []
    done = 0
    for r in rows:
        if r["block"] == "whole" or not r["t-Tuple"] or not r["LRS"]:
            continue
        p = os.path.join(data_dir, r["capture"] + ".bin")
        if not os.path.exists(p):
            continue
        i = int(r["block"])
        b = np.unpackbits(np.fromfile(p, dtype=np.uint8)).astype(np.uint8)
        b = b[i * blk:(i + 1) * blk]
        h1, t = t_tuple(b)
        h2, _v = lrs(b, max(t + 1, 2))
        for name, mine, ref in (("t-Tuple", h1, float(r["t-Tuple"])),
                                ("LRS", h2, float(r["LRS"]))):
            if mine is None:
                worst.append((9.99, name, r["capture"], i, -1.0, ref))
            elif abs(ref) < 1e-9:
                # The rings-off capture scores zero, so a relative difference
                # is undefined.  Compare absolutely instead of dividing and
                # getting a nan that sorts as "not the worst".
                worst.append((abs(mine - ref), name, r["capture"], i,
                              mine, ref))
            else:
                worst.append((abs(mine - ref) / ref, name, r["capture"], i,
                              mine, ref))
        done += 1
        if limit and done >= limit:
            break
    worst.sort(reverse=True)
    print("  %d blocks checked against the reference tool" % done)
    print("  worst relative disagreement:")
    for d, name, cap, i, mine, ref in worst[:6]:
        print("    %6.2f%%  %-8s %-18s blk %2d  ours %.5f  ref %.5f"
              % (d * 100, name, cap, i, mine, ref))
    ok = sum(1 for d, *_ in worst if d < 0.001)
    print("  within 0.1 %%: %d of %d" % (ok, len(worst)))
    return 0 if ok == len(worst) else 1


if __name__ == "__main__":
    if "--check" in sys.argv:
        a = sys.argv[sys.argv.index("--check") + 1:]
        lim = int(a[2]) if len(a) > 2 else None
        sys.exit(_check(a[0], a[1], limit=lim))
    print(__doc__)
