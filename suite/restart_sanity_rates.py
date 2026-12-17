#!/usr/bin/env python3
"""restart_sanity_rates.py - false-alarm rate of the restart sanity check
(SP 800-90B 3.1.4.3) on an ideal source, text rule against ea_restart's rule.

    python restart_sanity_rates.py [--spread SEEDS]

The source is the "inverted near-uniform" one ea_restart simulates:
floor(1/p) values of probability p = 2^-H_I and one with the rest.  For each
H_I the table gives the largest passing count of each rule and the
probability that one row (or column) of 1000 samples fails it, computed
exactly (sp80090b_restart.max_count_cdf), and the probability that at least
one of the 2000 rows and columns fails, taking them as independent as the
footnote of 3.1.4.3 does.  The text's own target is 0.01 overall.

  text   fail if P(X >= X_max) < 0.000005, X ~ Binomial(1000, p)
  code   the 1 - alpha quantile of the largest count, alpha = 1 - 0.99^(1/2000)
         (exact here; ea_restart estimates it from 5 000 000 simulated rows)

--spread N also runs ea_restart's simulation with N seeds (20261121, i, 0, 0)
for H_I = 1, 4, 8 and lists the cutoffs it returns.
"""
import argparse
import collections
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sp80090b_restart as S   # noqa: E402

H_LIST = [0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 7.5, 8.0]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--spread', type=int, default=0)
    a = ap.parse_args()
    al = S.alpha_code()
    print('alpha per row or column: text %g, ea_restart %.6g; overall target 0.01\n' % (S.ALPHA_TEXT, al))
    print('%5s %6s | %8s %8s | %12s %12s | %10s %10s' % ('H_I', 'values', 'cut code', 'cut text',
                                                           'P(row) code', 'P(row) text', 'all, code', 'all, text'))
    for H in H_LIST:
        p = 2.0 ** -H
        ce, ct = S.cutoff_exact(H), S.cutoff_text(H)
        fe, ft = 1 - S.max_count_cdf(p, ce), 1 - S.max_count_cdf(p, ct)
        print('%5.1f %6d | %8d %8d | %12.2e %12.2e | %10.4f %10.4f' % (
            H, math.ceil(1 / p), ce, ct, fe, ft, 1 - (1 - fe) ** 2000, 1 - (1 - ft) ** 2000))
    if a.spread:
        print()
        for H, k in ((1.0, 2), (4.0, 16), (8.0, 256)):
            c = collections.Counter(S.cutoff_code(H, k, [20261121, i, 0, 0])[0] for i in range(1, a.spread + 1))
            print('H_I %.1f: exact cutoff %d; ea_restart simulation over %d seeds: %s' % (
                H, S.cutoff_exact(H), a.spread, ', '.join('%d (%d x)' % kv for kv in sorted(c.items()))))


if __name__ == '__main__':
    sys.exit(main())
