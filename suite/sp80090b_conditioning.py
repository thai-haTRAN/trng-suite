#!/usr/bin/env python3
"""sp80090b_conditioning.py - entropy after a conditioning component, SP 800-90B
3.1.5, ported from ea_conditioning v1.1.8 (cpp/conditioning_main.cpp).

    python sp80090b_conditioning.py N_IN N_OUT NW H_IN                 vetted (3.1.5.1.2)
    python sp80090b_conditioning.py N_IN N_OUT NW H_IN --h-prime HP    non-vetted (3.1.5.2)
    python sp80090b_conditioning.py N_IN N_OUT NW H_IN --file F [--iid] non-vetted, h' from F

Output_Entropy (3.1.5.1.2):
    P_high = 2^-h_in, P_low = (1 - P_high) / (2^n_in - 1), n = min(n_out, nw),
    psi = 2^(n_in - n) P_low + P_high,
    U = 2^(n_in - n) + sqrt(2 n 2^(n_in - n) ln 2),  omega = U P_low,
    h_out = -log2(max(psi, omega)).
Non-vetted: h_out = min(Output_Entropy, 0.999 n_out, h' n_out).

ea_conditioning computes this with MPFR, every operation rounded in the
direction that makes psi and omega larger (a lower h_out), at 2 max(53,
n_in, n_out, nw) bits, doubling the precision whenever a consistency check
fails.  It also does three things the text of 3.1.5.1.2 does not state:
nw = min(nw, n_in) (citing Appendix E), and psi and omega are capped at 1.
The process runs with fesetround(FE_TOWARDZERO), so h_in and h' are parsed
by strtold rounding toward zero, and 0.999 n_out and h' n_out are long double
products rounded toward zero.  This port does the same steps with gmpy2
(MPFR) and rounds the result to the nearest x87 long double (64-bit
significand), as mpfr_get_ld(..., MPFR_RNDN) does.

h' from a file: the whole file is read as a bit string (one sample per byte,
word size from the highest bit set, every sample written most significant
bit first) and assessed with the ten non-IID estimators, or with MCV only
for --iid (ea_conditioning -c iid), capped at 1.
"""
import argparse
import os
import sys

import gmpy2
from gmpy2 import mpfr

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

LD_PREC = 64                     # x87 long double significand
RZ, RU, RD, RN = gmpy2.RoundToZero, gmpy2.RoundUp, gmpy2.RoundDown, gmpy2.RoundToNearest


def _ctx(prec, rnd):
    return gmpy2.context(precision=prec, round=rnd, emax=16384, emin=-16445)


def ld_parse(text, rnd=RZ):
    """strtold under FE_TOWARDZERO: decimal -> long double rounded toward zero."""
    with _ctx(LD_PREC, rnd):
        return mpfr(text)


def ld(x, rnd=RN):
    with _ctx(LD_PREC, rnd):
        return +mpfr(x)


def _compute(prec, h_in, n_in, n, n_out, nw):
    """computeEntropyWithPrecision: returns (value as long double, prec used)."""
    while True:
        ok = True
        with _ctx(prec, RZ) as c:
            ap_h_in = mpfr(h_in)                       # exact: h_in is a long double
            c.round = RZ
            entexp = -ap_h_in
            c.round = RU
            p_high = mpfr(2) ** entexp
            if not (0 < p_high < 1):
                ok = False
            if ok:
                c.round = RU
                p_low = 1 - p_high
                c.round = RZ
                space = mpfr(2) ** n_in
                denom = space - 1
                if space - denom != 1:
                    ok = False
            if ok:
                c.round = RU
                p_low = p_low / denom
                if not (0 < p_low < 1):
                    ok = False
            if ok:
                c.round = RU
                power = mpfr(2) ** (n_in - n)
                psi = power * p_low
                psi = psi + p_high
                if p_high >= psi or psi == 0:
                    ok = False
            if ok:
                if psi > 1:
                    psi = mpfr(1)
                c.round = RU
                omega = gmpy2.log(mpfr(2))
                omega = omega * power
                omega = omega * (2 * n)
                omega = gmpy2.sqrt(omega)
                omega = omega + power
                omega = omega * p_low
                if omega == 0:
                    ok = False
            if ok:
                if omega > 1:
                    omega = mpfr(1)
                c.round = RZ
                out = gmpy2.log2(omega) if omega > psi else gmpy2.log2(psi)
                out = -out
                if out >= n_out or out >= ap_h_in:
                    ok = False
            if ok:
                which = 'omega' if omega > psi else 'psi'
                return ld(out, RN), prec, which, out
        prec *= 2


def output_entropy(n_in, n_out, nw, h_in):
    """Output_Entropy as ea_conditioning computes it; h_in a long double (mpfr)."""
    nw = min(nw, n_in)
    n = min(n_out, nw)
    maxval = max(53, n_in, n_out, nw)
    return _compute(2 * maxval, h_in, n_in, n, n_out, nw)


class _TowardZero:
    """ea_conditioning calls fesetround(FE_TOWARDZERO) at the top of main(), so
    the estimators that give h' run with every double operation, libm
    included, rounded toward zero.  Their result then differs from
    ea_non_iid on the same bits by up to about 1e-13.  Same here, through
    the C library (x86-64 glibc: the mode covers the SSE unit numpy and numba
    use).  numpy's own log2, log and exp do not round as glibc's do in this
    mode, so a few h' still differ from the tool's in the last bits (below
    1e-13 relative on the NIST files, conditioning_crosscheck.py)."""
    FE_TOWARDZERO = 0xc00

    def __enter__(self):
        import ctypes
        self.libm = ctypes.CDLL('libm.so.6')
        self.old = self.libm.fegetround()
        self.libm.fesetround(self.FE_TOWARDZERO)

    def __exit__(self, *exc):
        self.libm.fesetround(self.old)


def h_prime_from_file(path, iid=False, as_tool=True):
    """h' of a conditioned data file.  as_tool=True: under round-toward-zero,
    as ea_conditioning -i computes it; False: round to nearest, as ea_non_iid."""
    import contextlib
    import numpy as np
    import sp80090b_iid as I
    import sp80090b_ref as R
    d = I.read_data(np.fromfile(path, dtype=np.uint8), 0)
    b = d.bsymbols
    with (_TowardZero() if as_tool else contextlib.nullcontext()):
        if iid:
            return min(1.0, R.mcv(b))
        r = R.assess(b)
        return min([1.0] + [float(v) for v in r.values() if v is not None])


def assess(n_in, n_out, nw, h_in, h_prime=None, vetted=True):
    """h_in, h_prime as decimal strings (parsed like strtold) or floats."""
    hin = ld_parse(str(h_in) if not isinstance(h_in, str) else h_in)
    if not (0 < hin <= n_in):
        raise ValueError('need 0 < h_in <= n_in')
    oe, prec, which, exact = output_entropy(n_in, n_out, nw, hin)
    r = {'n_in': n_in, 'n_out': n_out, 'nw': min(nw, n_in), 'h_in': hin, 'output_entropy': oe,
         'precision': prec, 'max_term': which, 'vetted': vetted}
    if vetted:
        r['h_out'] = oe
        return r
    hp = ld_parse(str(h_prime) if not isinstance(h_prime, str) else h_prime)
    if not (0 < hp <= 1):
        raise ValueError("need 0 < h' <= 1")
    with _ctx(LD_PREC, RZ):
        bound = ld(mpfr('0.999'), RN) * n_out          # 0.999L is rounded at compile time
        stat = hp * n_out
    r.update({'h_prime': hp, 'bound_0.999n_out': bound, "h'_n_out": stat, 'h_out': min(oe, bound, stat)})
    return r


def fmt(x):
    """printf("%.22Lg") of a long double under FE_TOWARDZERO: glibc rounds the
    printed digits toward zero too."""
    with _ctx(200, RN):
        s = '{0:.22Zg}'.format(mpfr(x))
    if 'e' not in s and '.' in s:          # %g drops trailing zeros and the point
        s = s.rstrip('0').rstrip('.')
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('n_in', type=int)
    ap.add_argument('n_out', type=int)
    ap.add_argument('nw', type=int)
    ap.add_argument('h_in')
    ap.add_argument('--h-prime')
    ap.add_argument('--file')
    ap.add_argument('--iid', action='store_true')
    a = ap.parse_args()
    vetted = a.h_prime is None and a.file is None
    hp = a.h_prime
    if a.file:
        hp = repr(h_prime_from_file(a.file, a.iid))
    r = assess(a.n_in, a.n_out, a.nw, a.h_in, hp, vetted)
    print('n_in = %d\nn_out = %d\nnw = %d\nh_in = %s' % (r['n_in'], r['n_out'], r['nw'], fmt(r['h_in'])))
    if not vetted:
        print("h' = %s" % fmt(r['h_prime']))
    print('Output_Entropy(*) = %s   (%s term, %d bits)' % (fmt(r['output_entropy']), r['max_term'], r['precision']))
    if not vetted:
        print('0.999 * n_out = %s\nh\' * n_out = %s' % (fmt(r['bound_0.999n_out']), fmt(r["h'_n_out"])))
    print('(%s) h_out = %s' % ('Vetted' if vetted else 'Non-vetted', fmt(r['h_out'])))


if __name__ == '__main__':
    main()
