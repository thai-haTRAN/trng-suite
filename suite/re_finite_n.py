#!/usr/bin/env python3
"""re_finite_n.py - why the pooled Random excursions counts miss pi_k(x).

    python re_finite_n.py              part 1 (~2 min with 2 cores)
    python re_finite_n.py --iid 400000 part 2 as well (~8 min per 400 000 cycles)

THE QUESTION (compare_fix.py, 2026-11-09)

Pooling the cycle counts of 4000 sequences of 10^6 bits, every column - STS
constants, printed constants, exact constants - gave p ~ 2.7e-5 in the worst
of the eight states.  So the constants were not the cause.

PART 1 - THE DEFICIT SHRINKS AS n GROWS, LIKE n^(-1/2)

Only complete cycles are kept (the walk is cut at its last return to 0) and no
J >= 500 filter is applied, so neither of the two obvious suspects is present.
The same number of bits (4e9) is spent at each n.  Result of 2026-11-10:

    n        cycles       class k = 5        class k = 4
                          (obs-exp)/exp      (obs-exp)/exp
    10^4     31 550 918   -0.0540            -0.0138
    10^5     10 026 348   -0.0172            -0.0048
    10^6      3 089 629   -0.0048            -0.0020
                          (mean over the 8 states; one-state s.e. 0.0007,
                           0.0013, 0.0023)

Each tenfold n divides the deficit by about sqrt(10).  The mechanism: a cycle
that visits x many times is a long cycle, and a long cycle is less likely to
fit, complete, inside n steps.  Cycle lengths of a simple random walk have no
finite mean, so this does not average out quickly.  Keeping the cut last cycle
(as STS does, by appending a 0) or dropping sequences with J < 500 does not
remove it either (tried in the exploration of 2026-11-10: A all cycles J>=500,
B complete J>=500, C complete all J - all show about -1 % at k >= 4).

PART 2 - THE pi_k(x) THEMSELVES ARE RIGHT

i.i.d. cycles, not cut by any n: each excursion is run until it returns to 0 or
until all four states on its side have >= 5 visits, at which point its class is
fixed (class 5 there, class 0 on the other side).  On 400 000 cycles the exact
pi_k(x) of publication 3-23 are accepted in all eight states (p from 0.01 to
0.98).  A cycle still running at the cap is classified by the visits so far;
the number of such cycles is printed (95 of 400 000 at cap 10^7).

WHAT IT MEANS FOR THE TEST

The per-sequence test is unaffected at n = 10^6: a 0.5 % deficit of a class
with about 30 expected cycles moves the count by 0.15 against a standard
deviation of 5.5.  It is visible only when millions of cycles are pooled.  No
constant needs changing; the 'fix' column keeps the exact pi_k(x).
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from scipy.special import gammaincc  # noqa: E402

import sp80022_fix as F  # noqa: E402

STATES = (-4, -3, -2, -1, 1, 2, 3, 4)


def _complete_cycles(a):
    seed, n = a
    b = np.random.default_rng(seed).integers(0, 2, n, dtype=np.uint8)
    s = np.concatenate(([0], np.cumsum(2 * b.astype(np.int64) - 1)))
    z = np.flatnonzero(s == 0)
    if z.size < 2:
        return None
    s = s[:z[-1] + 1]
    J = z.size - 1
    cyc = np.cumsum(s == 0) - 1
    return {x: np.bincount(np.minimum(np.bincount(cyc[s == x], minlength=J)[:J], 5),
                           minlength=6) for x in STATES}


def part1(jobs, seed0=5550000):
    from multiprocessing import Pool
    print('PART 1  complete cycles only, no J filter, 4e9 bits per row')
    print('  %-8s %10s   %-12s %-12s %s' % ('n', 'cycles', 'k=5 rel.dev', 'k=4 rel.dev', 'one-state s.e. at k=5'))
    for n, m in ((10 ** 4, 400000), (10 ** 5, 40000), (10 ** 6, 4000)):
        args = [(seed0 + i, n) for i in range(m)]
        if jobs > 1:
            with Pool(jobs) as p:
                res = p.map(_complete_cycles, args, chunksize=200)
        else:
            res = [_complete_cycles(a) for a in args]
        res = [r for r in res if r]
        rel = []
        for x in STATES:
            v = np.sum([r[x] for r in res], axis=0)
            N = v.sum()
            pi = np.array(F.PI_EXCURSION[abs(x)])
            rel.append((v - N * pi) / (N * pi))
        rel = np.array(rel)
        N = int(np.sum([r[1] for r in res], axis=0).sum())
        p5 = np.array([F.PI_EXCURSION[abs(x)][5] for x in STATES])
        se = float(np.sqrt((1 - p5) / (N * p5)).mean())
        print('  %-8d %10d   %+.4f      %+.4f      %.4f' % (n, N, rel[:, 5].mean(), rel[:, 4].mean(), se))


def _iid_batch(B, rng, cap):
    side = rng.integers(0, 2, B) * 2 - 1
    pos = np.ones(B, dtype=np.int64)              # |position|, first step done
    cnt = np.zeros((B, 4), dtype=np.int64)
    cnt[:, 0] = 1
    act = np.arange(B)
    steps = 1
    while act.size and steps < cap:
        p = pos[act] + (rng.integers(0, 2, act.size, dtype=np.int8) * 2 - 1)
        pos[act] = p
        hit = (p >= 1) & (p <= 4)
        np.add.at(cnt, (act[hit], p[hit] - 1), 1)
        act = act[~((p == 0) | (cnt[act].min(axis=1) >= 5))]
        steps += 1
    return side, np.minimum(cnt, 5), act.size


def part2(n, cap=10 ** 7, seed=99, B=200000):
    rng = np.random.default_rng(seed)
    tot = {x: np.zeros(6, dtype=np.int64) for x in STATES}
    left = N = 0
    for _ in range(max(1, n // B)):
        side, c, l = _iid_batch(B, rng, cap)
        left += l
        N += B
        for j in range(4):
            for s in (-1, 1):
                k = np.where(side == s, c[:, j], 0)
                tot[s * (j + 1)] += np.bincount(k, minlength=6)
    print('PART 2  %d i.i.d. cycles, %d still running at the cap of %d steps' % (N, left, cap))
    for x, v in tot.items():
        pi = np.array(F.PI_EXCURSION[abs(x)])
        chi = float((((v - N * pi) ** 2) / (N * pi)).sum())
        print('  x=%+d  p = %.2f   (obs-exp)/exp, k=0..5: %s' % (
            x, gammaincc(2.5, chi / 2), ' '.join('%+.4f' % t for t in (v - N * pi) / (N * pi))))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--iid', type=int, default=0)
    ap.add_argument('--jobs', type=int, default=os.cpu_count() or 1)
    a = ap.parse_args()
    part1(a.jobs)
    if a.iid:
        print()
        part2(a.iid)
    return 0


if __name__ == '__main__':
    sys.exit(main())
