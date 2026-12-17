#!/usr/bin/env python3
"""plocal_check.py - P_local: the standard's x10 against ea_non_iid's iteration.

    python plocal_check.py              parts 1-2 (seconds)
    python plocal_check.py --sets       part 3 as well (10 data sets, ~5 min)

THE QUESTION

SP 800-90B 6.3.7-6.3.10 and AIS 31 T3/T4 define P_local as the root of

    0.99 = (1 - p x) / ((r + 1 - r x) q) * x^-(N+1),   q = 1 - p,

with "x = x10, derived by iterating x_j = 1 + q p^r x_(j-1)^(r+1) for j from 1
to 10, and x0 = 1".  ea_non_iid v1.1.8 (utils.h prediction_estimate_function,
ported in sp80090b_ref._pef) iterates the same recurrence in long double
until it stops changing, at most 66 times.  The project's ref branch follows
the C code.  How far apart are the two, and does it ever change a result?

PARTS

1  SP 800-90B Appendix G.2, Table 3: P_local for r = 1..10000 at L = 10^6,
   printed to 4 decimals.  Reproduced with the exact root (mpmath, 50
   digits, x iterated to convergence), with x10, and with the C port.
2  |P_local(x10) - P_local(converged)| over r = 1..10000 for N = 10^6 and
   N = 10^5, and the number of iterations x needs to converge at the root.
3  The ten data sets of ref_vectors.json: MultiMCW, Lag, MultiMMC, LZ78Y
   recomputed with x10 in place of the C iteration; any change of the
   min-entropy is reported.

RESULT OF 2026-11-14 (plocal_check_2026-11-14.txt)

* The two definitions agree: at the root x converges in 11 (N = 10^6) to 14
  (N = 10^5) iterations, and |P_local(x10) - P_local(converged)| is at most
  1.3e-44 and 3.0e-34 for r = 1..10000, far below double precision.  On the
  ten data sets the four predictors give bit-identical H with either one.
  The open point recorded on 2026-11-10 is closed: ref = standard here.
* Table 3 of SP 800-90B has a labelling error.  In its second column the
  rows printed r = 55, 60, ..., 155 carry the values of r = 50, 55, ..., 150:
  the label r = 50 is missing, every later label is 5 too high, and the
  value for r = 155 (0.9013) does not appear.  All three computations
  (exact root, x10, C port) reproduce the other 115 entries to 4 decimals.
"""
import argparse
import math
import os
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

mp.mp.dps = 50
LOG99 = mp.log(mp.mpf('0.99'))

# Table 3 of SP 800-90B (r, P_local) for L = 1 000 000, as printed.  The entry
# printed as r = 55 between r = 49 and r = 60 is kept as printed; part 1 shows
# which r it belongs to.
TABLE3 = [(1, .0000), (2, .0001), (3, .0022), (4, .0100), (5, .0253), (6, .0468), (7, .0728),
          (8, .1014), (9, .1313), (10, .1614), (11, .1911), (12, .2200), (13, .2479), (14, .2746),
          (15, .3000), (16, .3242), (17, .3471), (18, .3688), (19, .3893), (20, .4088), (21, .4272),
          (22, .4447), (23, .4613), (24, .4770), (25, .4919), (26, .5060), (27, .5195), (28, .5323),
          (29, .5445), (30, .5561), (31, .5672), (32, .5778), (33, .5879), (34, .5976), (35, .6068),
          (36, .6157), (37, .6242), (38, .6324), (39, .6402), (40, .6477), (41, .6549), (42, .6619),
          (43, .6686), (44, .6750), (45, .6812), (46, .6872), (47, .6930), (48, .6986), (49, .7040),
          (55, .7092), (60, .7328), (65, .7531), (70, .7705), (75, .7858), (80, .7992), (85, .8111),
          (90, .8217), (95, .8312), (100, .8398), (105, .8476), (110, .8547), (115, .8612),
          (120, .8671), (125, .8726), (130, .8776), (135, .8823), (140, .8867), (145, .8907),
          (150, .8945), (155, .8980), (160, .9045), (165, .9074), (170, .9101), (175, .9127),
          (180, .9152), (185, .9175), (190, .9198), (195, .9219), (200, .9239), (205, .9258),
          (210, .9276), (215, .9293), (220, .9309), (225, .9325), (230, .9340), (235, .9355),
          (240, .9369), (245, .9382), (250, .9395), (255, .9407), (260, .9419), (265, .9430),
          (270, .9441), (275, .9452), (280, .9462), (285, .9471), (290, .9481), (295, .9490),
          (300, .9499), (310, .9516), (320, .9531), (330, .9546), (340, .9560), (350, .9573),
          (360, .9586), (370, .9597), (380, .9609), (390, .9619), (400, .9629), (410, .9639),
          (420, .9648), (430, .9656), (440, .9664), (450, .9672), (460, .9680), (470, .9687),
          (480, .9694), (490, .9700), (500, .9707), (550, .9735), (600, .9758), (650, .9778),
          (700, .9795), (750, .9809), (800, .9822), (850, .9833), (900, .9843), (950, .9852),
          (1000, .9860), (1500, .9909), (2000, .9933), (2500, .9947), (3000, .9957), (4000, .9968),
          (5000, .9975), (10000, .9988)]


def _x(p, r, iters):
    """x from the recurrence; iters None = to convergence (mpmath)."""
    q = 1 - p
    x, j = mp.mpf(1), 0
    while True:
        xn = 1 + q * p ** r * x ** (r + 1)
        j += 1
        if iters is not None and j == iters:
            return xn, j
        if iters is None and abs(xn - x) <= mp.mpf(10) ** -45 * xn:
            return xn, j
        if j > 100000:
            return xn, j
        x = xn


def _f(p, r, N, iters):
    x, _ = _x(p, r, iters)
    q = 1 - p
    return mp.log(1 - p * x) - mp.log((r + 1 - r * x) * q) - (N + 1) * mp.log(x) - LOG99


def p_local(r, N, iters=None):
    """Root in p of the P_local equation, by bisection in 50-digit arithmetic.
    iters = 10 gives the standard's x10; None iterates x to convergence."""
    lo, hi = mp.mpf('1e-30'), mp.mpf(1) - mp.mpf('1e-30')
    flo = _f(lo, r, N, iters)
    if flo < 0:
        return mp.mpf(0)
    for _ in range(200):
        mid = (lo + hi) / 2
        fm = _f(mid, r, N, iters)
        if fm > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def iterations_needed(p, r):
    return _x(mp.mpf(p), r, None)[1]


def part1():
    import sp80090b_ref as R
    print('PART 1  SP 800-90B Table 3, L = 10^6 (N = L - 1 assumed; at 4 decimals N = L gives the same)')
    bad_exact, bad_x10, bad_c, rows = [], [], [], []
    for r, pub in TABLE3:
        ex = float(p_local(r, 10 ** 6 - 1))
        x10 = float(p_local(r, 10 ** 6 - 1, iters=10))
        c = R._calc_p_local(r - 1, 10 ** 6 - 1, 1e-12) if r > 1 else ex
        rows.append((r, pub, ex, x10, c))
        if abs(round(ex, 4) - pub) > 1e-9:
            bad_exact.append((r, pub, round(ex, 4)))
        if abs(round(x10, 4) - pub) > 1e-9:
            bad_x10.append((r, pub, round(x10, 4)))
        if abs(round(c, 4) - pub) > 1e-9:
            bad_c.append((r, pub, round(c, 4)))
    print('   %d entries.  Not reproduced to 4 decimals:' % len(TABLE3))
    print('     exact root       : %s' % (bad_exact or 'none'))
    print('     x10 (standard)   : %s' % (bad_x10 or 'none'))
    print('     C port (ea v1.1.8): %s' % (bad_c or 'none'))
    for r, pub, _ in bad_exact:
        alt = [rr for rr in range(max(1, r - 10), r + 10) if abs(round(float(p_local(rr, 10 ** 6 - 1)), 4) - pub) < 1e-9]
        print('     printed r = %d, P_local %.4f: the exact root gives that value at r = %s' % (r, pub, alt))
    print()
    return rows


def part2():
    print('PART 2  |P_local(x10) - P_local(converged)|, exact arithmetic')
    for N in (10 ** 6, 10 ** 5):
        worst, wr, it_worst = 0.0, None, 0
        rs = list(range(1, 50)) + list(range(50, 1000, 10)) + list(range(1000, 10001, 250))
        for r in rs:
            a = p_local(r, N)
            b = p_local(r, N, iters=10)
            d = float(abs(a - b))
            if d > worst:
                worst, wr = d, r
            it_worst = max(it_worst, iterations_needed(a, r))
        print('   N = %-8d max difference %.2e at r = %s; x needs at most %d iterations at the root'
              % (N, worst, wr, it_worst))
    print()


def part3():
    import verify_ref as V
    import sp80090b_ref as R
    orig = R._pef

    def pef_x10(p, r, N):
        LD = np.longdouble
        p = LD(p)
        one = LD(1)
        q = one - p
        x = one
        for _ in range(10):
            x = one + q * np.power(p, LD(r)) * np.power(x, LD(r) + one)
        return float(np.log(one - p * x) - np.log((LD(r) + one - LD(r) * x) * q)
                     - (LD(N) + one) * np.log(x))

    names = ['MultiMCW (6.3.7)', 'Lag (6.3.8)', 'MultiMMC (6.3.9)', 'LZ78Y (6.3.10)']
    fns = {'MultiMCW (6.3.7)': R.multimcw, 'Lag (6.3.8)': R.lag,
           'MultiMMC (6.3.9)': R.multimmc, 'LZ78Y (6.3.10)': R.lz78y}
    print('PART 3  predictors on the ten data sets, C iteration vs x10, |delta H|')
    for s in V.ALL_SETS:
        try:
            b = V.load_set(s)
        except V.Missing as e:
            print('   %-12s MISSING %s' % (s, e))
            continue
        out = []
        for n in names:
            R._pef = orig
            h0 = float(fns[n](b))
            R._pef = pef_x10
            h1 = float(fns[n](b))
            R._pef = orig
            out.append(abs(h1 - h0))
        print('   %-12s %s' % (s, '  '.join('%s %.1e' % (n.split()[0], d) for n, d in zip(names, out))))
    print()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--sets', action='store_true')
    a = ap.parse_args()
    part1()
    part2()
    if a.sets:
        part3()
    return 0


if __name__ == '__main__':
    sys.exit(main())
