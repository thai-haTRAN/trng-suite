#!/usr/bin/env python3
"""Checks of the AIS 31 part that has no reference code (Sec. 4.2 of the paper).

    python verification/verify_online.py            all parts, about 4 min
    python verification/verify_online.py --quick    parts A, B and D, about 2 min

AIS 31 v3.0 obtained the numbers of its Sec. 5.5 by stochastic simulation with
Ns = 10^6 (par. 1305 to 1308). ais31_online.py computes the same quantities
exactly where this is feasible. In each row, 'ref' is the number printed in
AIS 31 and 'here' is the suite. A row is accepted when the difference is
within three standard errors of the AIS 31 simulation plus half a unit of the
last printed digit.

A  Par. 1298. Poker test with m = 320 and an alarm when C > 65.0. AIS 31 gives
   3.4e-8 for the chi-square approximation and a relative error of 10.1 for
   the exact probability. The exact value is computed in two independent
   ways, with integer arithmetic and with floating-point dynamic programming.
B  Exact distribution of the poker test value. For m = 512 and 1024 and
   several values of P(1), the probabilities sum to one, and their mean and
   variance equal the closed-form moments from factorial moments.
C  Tables 10 and 11. E(C) and sd(C) exact, P(C > x) exact for m <= 1024 and
   simulated with 10^5 samples for m = 2^16 and 2^20.
D  Tables 12 and 13. Expected number of basic tests until k consecutive
   failures, Eqs. (5.185) to (5.187), and the alarm probability of rules
   ER1a, ER1b and ER2 within one suite for four readings of "rounded to t
   binary digits". The suite uses round half to even. Rule ER3 is simulated
   with 10^5 samples.

Expected for the paper (Sec. 4.2): in Scenario I with P(1) = 0.525 and 0.530,
the alarm probability by ER1a, ER1b or ER2 is 0.0592 and 0.8594 (half to
even), against 0.0586 and 0.8560 in Table 12.
"""
import argparse
import os
import sys
import time

import numpy as np
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'suite'))

import ais31_online as A  # noqa: E402

NS_AIS = 10 ** 6
SEED = 20261110

T10 = {512: dict(x=34.0, p=[.500, .503, .507, .510, .520], E=[15.01, 15.02, 15.10, 15.20, 15.81],
                 sd=[5.46, 5.46, 5.49, 5.53, 5.76], P=[.0036, .0035, .0038, .0041, .0062]),
       1024: dict(x=34.0, p=[.500, .503, .507, .510, .520], E=[15.00, 15.04, 15.19, 15.41, 16.64],
                  sd=[5.46, 5.48, 5.53, 5.62, 6.05], P=[.0035, .0036, .0040, .0045, .0098]),
       2 ** 20: dict(x=150.0, p=[.500, .503, .507, .510, .520], E=[15.01, 52.79, 229.43, 434.9, 1696.69],
                     sd=[5.47, 13.4, 29.24, 41.4, 82.53], P=[.0000, .0000, .9955, 1.000, 1.000])}
T11 = {512: dict(x=34.0, p=[.570, .560, .540, .530, .520], E=[25.23, 22.47, 18.20, 16.84, 15.81],
                 sd=[8.74, 7.93, 6.63, 6.13, 5.76], P=[.1489, .0825, .0215, .0110, .0062]),
       1024: dict(x=34.0, p=[.570, .560, .540, .530, .520], E=[35.60, 30.00, 21.60, 18.69, 16.64],
                  sd=[11.06, 9.77, 7.59, 6.73, 6.05], P=[.5156, .3065, .0645, .0248, .0098]),
       2 ** 16: dict(x=600.0, p=[.570, .560, .540, .530, .520], E=[1337.71, 979.17, 438.51, 252.17, 120.12],
                     sd=[76.48, 64.52, 42.19, 31.52, 21.30], P=[1.0, 1.0, .0002, .0000, .0000])}

# par. 1346 and 1349
SC = {'I': dict(m=1024, N=1024, k=5, beta=1 / 32, t=5, xa=75.0, xb=34.0, u=11.0, v=20.5, xt=150.0),
      'II': dict(m=512, N=128, k=4, beta=1 / 32, t=5, xa=75.0, xb=34.0, u=11.0, v=23.0, xt=600.0)}
T12 = dict(p=[.500, .503, .507, .525, .530, .535, .560, .570],
           E=[1.9e12, 1.7e12, 9.8e11, 1.2e9, 1.1e8, 8.8e6, 532, 55],
           R12=[0.0, 0.0, 0.0, 0.05856, 0.85597, 1.0, 1.0, 1.0],
           R3=[0.0, 0.0, 0.99552, 1.0, 1.0, 1.0, 1.0, 1.0])
# Row 2 of Table 13 prints one value out of line (0.000002). It is read as
# belonging to p = 0.530, the only position that keeps the row monotone.
T13 = dict(p=[.520, .530, .560, .570, .580, .590, .600],
           E=[6.9e8, 6.8e7, 2.3e4, 2387, 335, 72, 23],
           R12=[0.0, 0.000002, 0.64744, 0.99983, 1.0, 1.0, 1.0],
           R3=[0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0])
# spread of the ER1/2 probability when the distribution of C is itself
# simulated with Ns = 10^6, as in AIS 31 (12 repetitions)
SIM_SD = {('I', .525): 0.00152, ('I', .530): 0.00334, ('II', .560): 0.00353}


def part_a():
    print('A  par. 1298  poker test, m = 320, alarm if C > 65.0')
    ex = float(A.tail_exact_uniform(320, 65.0))
    fl = A.poker_tail(320, 0.5, 65.0)
    ap = chi2.sf(65.0, 15)
    rel = abs(ex - ap) / ap
    ok = abs(rel - 10.1) < 0.05 and abs(ap - 3.4e-8) < 0.05e-8 and abs(ex - fl) <= 1e-12 * ex
    print('   exact (integers) %.6e   exact (float DP) %.6e   chi^2(15) %.4e' % (ex, fl, ap))
    print('   relative error %.1f   AIS 31: 3.4e-8 and 10.1   -> %s\n' % (rel, 'ok' if ok else 'DIFFERS'))
    return ok


def part_b():
    print('B  exact distribution of C: sum, mean and variance against the closed form')
    ok = True
    for m in (512, 1024):
        for p in (0.5, 0.507, 0.53, 0.57):
            c, pr, tail = A.poker_pmf(m, p)
            s = float(pr.sum()) + tail
            mean = float((c * pr).sum())
            var = float(((c - mean) ** 2 * pr).sum())
            E, sd = A.poker_moments(m, p)
            good = abs(s - 1) < 1e-12 and abs(mean - E) < 1e-9 * max(1, E) and abs(var - sd * sd) < 1e-8 * max(1, sd * sd)
            ok &= good
            print('   m %5d  p %.3f  sum-1 %+.1e  mean %.10f / %.10f  var %.8f / %.8f  %s'
                  % (m, p, s - 1, mean, E, var, sd * sd, 'ok' if good else 'DIFFERS'))
    print()
    return ok


def _verdict(ref, here, se, digits):
    """'ok' within 3 standard errors of the AIS 31 simulation plus half a unit
    of the last printed digit, 'minor' up to 10, 'differs' beyond."""
    half = 0.5 * 10 ** -digits
    d = max(abs(ref - here) - half, 0.0)
    if d <= 3 * se:
        return 'ok'
    return 'minor' if d <= 10 * se else 'differs'


def part_c(rng):
    print('C  Tables 10 and 11  (ref = AIS 31, here = exact; P for m >= 2^16 simulated, 1e5)')
    print('   %-5s %-8s %-6s %17s %15s %19s' % ('table', 'm', 'p', 'E(C) ref/here', 'sd ref/here', 'P(C>x) ref/here'))
    flags = []
    for name, T in (('10', T10), ('11', T11)):
        for m, d in T.items():
            for i, p in enumerate(d['p']):
                E, sd = A.poker_moments(m, p)
                if m <= 1024:
                    P = A.poker_tail(m, p, d['x'])
                else:
                    P = float((A.poker_sample(m, p, 100000, rng) > d['x']).mean())
                vE = _verdict(d['E'][i], E, sd / NS_AIS ** 0.5, 2)
                vS = _verdict(d['sd'][i], sd, sd / (2 * NS_AIS) ** 0.5, 2)
                vP = _verdict(d['P'][i], P, max(P * (1 - P), 1e-12) ** 0.5 / NS_AIS ** 0.5
                              + (0 if m <= 1024 else (max(P * (1 - P), 1e-12) / 1e5) ** 0.5), 4)
                bad = ['%s %s' % (w, v) for w, v in (('E', vE), ('sd', vS), ('P', vP)) if v != 'ok']
                if bad:
                    flags.append((name, m, p, bad))
                print('   %-5s %-8d %-6.3f %8.2f/%-8.2f %6.2f/%-7.2f %8.4f/%-9.4f %s' % (
                    name, m, p, d['E'][i], E, d['sd'][i], sd, d['P'][i], P,
                    'ok' if not bad else 'check ' + ','.join(bad)))
    print()
    return flags


def part_d(rng):
    print('D  Tables 12 and 13  (ER1/2 for four readings of "rounded to t binary digits")')
    for sc, T in (('I', T12), ('II', T13)):
        S = SC[sc]
        print('   Scenario %s  (m, N, k, beta, t, xa, xb, u, v, xtotal) = (%d, %d, %d, 1/32, %d, %.1f, %.1f, %.1f, %.1f, %.1f)'
              % (sc, S['m'], S['N'], S['k'], S['t'], S['xa'], S['xb'], S['u'], S['v'], S['xt']))
        print('   %-6s %-17s %-9s %-36s %-15s' % ('p', 'E(#tests) ref/here', 'ER1/2 ref',
                                                   'half_even half_down half_up  floor', 'ER3 ref/here'))
        for i, p in enumerate(T['p']):
            c, pr, tail = A.poker_pmf(S['m'], p, c_max=S['xa'])
            q = tail + float(pr[c > S['xb']].sum())
            ek = A.e_k(q, S['k'])
            r = [A.suite_alarm(c, pr, tail, S['N'], S['k'], S['beta'], S['t'], S['xa'], S['xb'],
                               S['u'], S['v'], rounding=mode) for mode in A.ROUNDING]
            r3 = A.er3_alarm(S['m'], S['N'], p, S['xt'], 100000, rng)
            note = ''
            sd = SIM_SD.get((sc, round(p, 3)))
            if sd:
                z = ['%+.1f' % ((x - T['R12'][i]) / sd) for x in r[:3]]
                note = '  (sd units: ' + ' '.join(z) + ')'
            print('   %-6.3f %8.2g/%-8.2g %-9.5f %.5f   %.5f   %.5f  %.5f %7.5f/%-7.5f%s' % (
                p, T['E'][i], ek, T['R12'][i], *r, T['R3'][i], r3, note))
        print()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--quick', action='store_true', help='skip part C')
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)
    t0 = time.time()
    ok = part_a()
    ok &= part_b()
    flags = [] if a.quick else part_c(rng)
    part_d(rng)
    if not a.quick:
        print('cells of Tables 10/11 outside the tolerance: %s' % (flags or 'none'))
    print('done in %.0f s' % (time.time() - t0))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
