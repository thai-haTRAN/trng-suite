#!/usr/bin/env python3
"""sp80022_exact_size.py - exact false-rejection rate of the SP 800-22
Frequency (monobit) test for an ideal source.

    python sp80022_exact_size.py [N ...]

The test rejects when erfc(|S_n| / sqrt(2n)) < alpha, S_n = 2k - n with
k ~ Binomial(n, 1/2).  The rate is summed exactly over k and compared with
the nominal alpha = 0.01, which the normal approximation would give.
"""
import sys

import numpy as np
from scipy.special import erfc
from scipy.stats import binom

ALPHA = 0.01


def exact_size(n, alpha=ALPHA):
    k = np.arange(n + 1)
    p = erfc(np.abs(2 * k - n) / np.sqrt(2 * n))
    return float(binom.pmf(k, n, 0.5)[p < alpha].sum())


def main():
    ns = [int(x) for x in sys.argv[1:]] or [100, 10**4, 10**6, 10**7]
    print('%10s %12s %10s' % ('n', 'P(reject)', 'rel. dev.'))
    for n in ns:
        r = exact_size(n)
        print('%10d %12.6f %9.2f%%' % (n, r, 100 * (r / ALPHA - 1)))


if __name__ == '__main__':
    main()
