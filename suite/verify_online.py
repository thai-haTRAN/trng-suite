#!/usr/bin/env python3
"""verify_online.py - does ais31_online.py reproduce AIS 31 v3.0 sec. 5.5?

    python verify_online.py            all parts, about 4 minutes
    python verify_online.py --quick    parts A, C and D only, about 2 minutes

Same idea as verify_ref.py: the published numbers come first, the new
numbers second.  AIS 31 obtained Tables 10 to 13 by stochastic simulation
(Ns = 10^6, par. 1305 to 1308); this module computes the same quantities
exactly where that is feasible.  The 'ref' column is the number printed in
AIS 31, 'here' is ais31_online.py, and the verdict allows for the simulation
error AIS 31 itself carries.

PARTS

A  par. 1298: poker test, m = 320, alarm if C > 65.0.  chi^2(15) gives
   3.4e-8; the exact probability is 10.1 times larger.  Two independent exact
   computations (integer arithmetic, float dynamic programming).
B  Tables 10 and 11: E(C), sd(C) exact from factorial moments; P(C > x) exact
   for m <= 1024, simulated (1e5) for m = 2^16 and 2^20.
C  Tables 12 and 13: expected basic tests until k consecutive failures
   (5.185)-(5.187); alarm probability by ER 1a/1b/2 for the four rounding
   readings; ER 3 simulated (1e5).
D  New numbers: false-alarm probability per online test suite for an ideal
   RNG, exact, which Tables 12 and 13 print as 0.00000; and the expected
   time to k consecutive failures for the FPGA scheme of Fabrello et al.
   (Refs: Frontiers in Computer Science 2025), which states 69 days.

FINDINGS ON 2026-11-10 (container; see verify_online_2026-11-10.txt)

* par. 1298 reproduced: exact 3.80e-7, chi^2 3.42e-8, relative error 10.1.
* Tables 10 and 11 agree within simulation error except two E(C) cells:
  Table 10, m = 2^20, p = 0.507: printed 229.43, exact 220.58 (sd 29.21,
  so ~300 standard errors); no p reproduces both 229.43 and the printed sd
  29.24.  Table 11, m = 512, p = 0.54: printed 18.20, exact 18.28, while the
  printed sd and tail of that column match p = 0.54.  Both look like
  misprints in the E(C) row.  An independent simulation of 1e6 samples
  confirms the exact values (220.579 +- 0.029 and 18.280 +- 0.007).
  Two further cells at m = 2^20 (p = 0.503 sd, p = 0.510 E) differ by 3 to
  10 standard errors ('minor'): AIS 31 may have used another Ns or simulation
  generator there; the exact values are again confirmed by simulation.
* Tables 12 and 13, ER 1/2: the result depends on the unstated tie rule.
  Rebuilding the pmf by simulation with Ns = 1e6 as AIS 31 did (12 repeats)
  gives a spread of sd 0.0015 / 0.0033 / 0.0035 at the cells p = 0.525 (I),
  0.53 (I), 0.56 (II).  'half up' misses the printed values by 2.6 to 3.7 sd
  in the same direction; 'half down' and 'half to even' are within 2 sd.
* Ideal RNG: P(alarm by ER 1/2 per suite) = 3.55e-6 (Scenario I) and
  1.30e-6 (Scenario II), printed as 0.00000.  Expected basic tests until k
  consecutive failures agree with the printed row in every cell.
* Fabrello et al.: 3 consecutive failures at q = 0.001, 500 tests/s gives
  23.2 days, not 69; at q = 0.0027 (two-sided 3 sigma) 1.2 days.
"""
import argparse
import os
import sys
import time

import numpy as np
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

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
# Table 13 row 2 is printed with one value out of line (0.000002); it is read
# as belonging to p = 0.530, the only position that keeps the row monotone.
T13 = dict(p=[.520, .530, .560, .570, .580, .590, .600],
           E=[6.9e8, 6.8e7, 2.3e4, 2387, 335, 72, 23],
           R12=[0.0, 0.000002, 0.64744, 0.99983, 1.0, 1.0, 1.0],
           R3=[0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0])
# spread of ER 1/2 when the pmf of C is itself simulated with Ns = 1e6
SIM_SD = {('I', .525): 0.00152, ('I', .530): 0.00334, ('II', .560): 0.00353}


def part_a():
    print('A  par. 1298  poker test, m = 320, alarm if C > 65.0')
    ex = float(A.tail_exact_uniform(320, 65.0))
    fl = A.poker_tail(320, 0.5, 65.0)
    ap = chi2.sf(65.0, 15)
    rel = abs(ex - ap) / ap
    print('   exact (integers) %.6e   exact (float DP) %.6e   chi^2(15) %.4e' % (ex, fl, ap))
    print('   relative error %.1f   AIS 31: 3.4e-8 and 10.1   -> %s\n' % (
        rel, 'ok' if abs(rel - 10.1) < 0.05 and abs(ap - 3.4e-8) < 0.05e-8 else 'DIFFERS'))
    return abs(rel - 10.1) < 0.05


def _verdict(ref, here, se, digits):
    """ok within 3 standard errors of AIS 31's own simulation plus half a unit
    of the last printed digit; 'minor' up to 10; 'MISPRINT?' beyond."""
    half = 0.5 * 10 ** -digits
    d = max(abs(ref - here) - half, 0.0)
    if d <= 3 * se:
        return 'ok'
    return 'minor' if d <= 10 * se else 'MISPRINT?'


def part_b(rng):
    print('B  Tables 10 and 11  (ref = AIS 31, here = exact; P for m >= 2^16 simulated, 1e5)')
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


def part_c(rng):
    print('C  Tables 12 and 13  (ER 1/2 for four readings of "rounded to t binary digits")')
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


def part_d():
    print('D  New numbers')
    for sc in ('I', 'II'):
        S = SC[sc]
        c, pr, tail = A.poker_pmf(S['m'], 0.5, c_max=S['xa'])
        vals = [A.suite_alarm(c, pr, tail, S['N'], S['k'], S['beta'], S['t'], S['xa'], S['xb'],
                              S['u'], S['v'], rounding=mode) for mode in A.ROUNDING]
        print('   Scenario %s, ideal RNG (p = 0.5): P(noise alarm by ER 1/2 per suite of %d bits)' % (sc, S['N'] * S['m']))
        print('      ' + '   '.join('%s %.2e' % (mode, v) for mode, v in zip(A.ROUNDING, vals))
              + '   (Table %s prints 0.00000)' % ('12' if sc == 'I' else '13'))
    rate = 32e6 / 64e3
    for q in (1e-3, 2.7e-3):
        e = A.e_k(q, 3)
        print('   Fabrello et al.: 3 consecutive failures, q = %.4f per test, %d tests/s: %.3g tests = %.1f days'
              % (q, rate, e, e / rate / 86400))
    print('      (the paper states 69 days for q = 0.001; 69 days = 3/q^3 tests, i.e. disjoint triples)\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--quick', action='store_true')
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)
    t0 = time.time()
    ok = part_a()
    flags = [] if a.quick else part_b(rng)
    part_c(rng)
    part_d()
    print('cells flagged in Tables 10/11: %s' % (flags or 'none'))
    print('done in %.0f s' % (time.time() - t0))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
