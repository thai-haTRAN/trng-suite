#!/usr/bin/env python3
"""SP 800-22 and the binary estimators of SP 800-90B against STS 2.1.2 and
ea_non_iid v1.1.8 on ten data sets (Table 3).

    python verification/verify_ref.py                  both standards, all data sets
    python verification/verify_ref.py --suite 22       SP 800-22 only, about 1 min
    python verification/verify_ref.py --suite 90b      SP 800-90B only, about 25 s per set
    python verification/verify_ref.py --sets pi,e --detail

ref_vectors.json holds the values that STS 2.1.2 and ea_non_iid v1.1.8
printed with 17 significant digits on the ten data sets. How the two programs
were built and run is recorded in the file. The expected values come from
these programs, not from the suite.

Data sets
    pi e sqrt2 sqrt3 sha1        STS sample files, data/sts
    zero_beat zero_lfsr          zero-entropy sequences, data/zero_entropy
    zero_psgrid
    bms_p0.3 markov_0.8          generated here from a fixed seed

Each data set is checked against the SHA-256 stored in ref_vectors.json before
it is used, so a different file or bit order is reported as such and not as a
failed test.

Tolerance is 1e-15 absolute. Where numpy.longdouble is a plain double
(Windows), the Compression estimate loses the 80-bit intermediate of the C
code and is accepted at 1e-13, and the verdict says so.

Exit status 0 when every value agrees, 1 otherwise, 2 if a data set is
missing or does not match its hash.
"""
import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(HERE, '..', 'suite'), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)
DATA = os.path.join(HERE, '..', 'data')

TOL = 1e-15
# Where numpy.longdouble is a plain double (Windows), the G() function of the
# Compression estimate moves by a few 1e-15. That case is accepted at 1e-13
# and labelled in the output.
TOL_PLAIN_LD = {'Compression (6.3.4)': 1e-13}
STS_SETS = ['pi', 'e', 'sqrt2', 'sqrt3', 'sha1']
ALL_SETS = STS_SETS + ['bms_p0.3', 'markov_0.8', 'zero_beat', 'zero_lfsr', 'zero_psgrid']


class Missing(Exception):
    pass


def _ascii_bits(raw, n):
    t = np.frombuffer(raw, dtype=np.uint8)
    t = t[(t == 48) | (t == 49)] - 48
    return t[:n].astype(np.uint8)


def load_set(name, n=1000000):
    if name in STS_SETS:
        f = os.path.join(DATA, 'sts', 'data.' + name)
        if not os.path.isfile(f):
            raise Missing('%s not found' % f)
        raw = open(f, 'rb').read()
        if name == 'sha1':
            return np.unpackbits(np.frombuffer(raw, dtype=np.uint8))[:n]
        return _ascii_bits(raw, n)
    if name.startswith('zero_'):
        f = os.path.join(DATA, 'zero_entropy', 'zero_entropy_%s.bin' % name[5:])
        if not os.path.isfile(f):
            raise Missing('%s not found' % f)
        return np.unpackbits(np.fromfile(f, dtype=np.uint8))[:n]
    rng = np.random.default_rng(20261106)
    bms = (rng.random(n) < 0.3).astype(np.uint8)
    if name == 'bms_p0.3':
        return bms
    u = rng.random(n)
    x = np.empty(n, dtype=np.uint8)
    x[0] = 0
    prev = 0
    for i in range(1, n):
        if not u[i] < 0.8:
            prev = 1 - prev
        x[i] = prev
    return x


def _sha(b):
    return hashlib.sha256(np.asarray(b, dtype=np.uint8).tobytes()).hexdigest()


def _delta(ref, got):
    """max |ref - got| over the p-values of one test; None if the counts differ."""
    if got is None:
        return None
    ref = np.asarray(ref, dtype=np.float64)
    got = np.asarray(got, dtype=np.float64).ravel()
    if ref.size != got.size:
        return None
    return float(np.abs(ref - got).max()) if ref.size else 0.0


# ------------------------------------------------------------------ SP800-22
def run22(b, expected):
    import sp80022_ref as R
    rows = []
    for (name, fn), sts in zip(R.TESTS, R.STS_DIRS):
        ref = [float(x) for x in expected[sts]]
        rows.append((name, _delta(ref, fn(b))))
    return rows


# ----------------------------------------------------------------- SP800-90B
def run90b(b, expected, skip_tuple):
    import sp80090b_ref as R
    got = R.assess(b, skip_tuple=skip_tuple)
    rows = []
    for k in R.NAMES:
        g = None if got[k] is None else [got[k]]
        rows.append((k, _delta([float(expected[k])], g)))
    return rows


# ---------------------------------------------------------------------- main
def _fmt(x):
    return '     n/a' if x is None else '%8.1e' % x


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--suite', choices=['22', '90b', 'all'], default='all')
    ap.add_argument('--sets', default='')
    ap.add_argument('--detail', action='store_true')
    a = ap.parse_args()

    vec = json.load(open(os.path.join(HERE, 'ref_vectors.json')))
    wanted = [s for s in a.sets.split(',') if s] or ALL_SETS
    unknown = [s for s in wanted if s not in ALL_SETS]
    if unknown:
        sys.exit('unknown data set(s): %s' % ', '.join(unknown))

    import sp80090b_ref as R9
    print('reference vectors : %s' % vec['_provenance']['sp80022']['tool'])
    print('                    %s' % vec['_provenance']['sp80090b']['tool'])
    print('numpy %s, long double %s' % (
        np.__version__, '80-bit (P_local bit-exact)' if R9.LONGDOUBLE_IS_EXTENDED
        else 'is a plain double: P_local may differ ~1e-10 where it decides the result'))
    print('tolerance         : |delta| <= %.0e\n' % TOL)

    suites = ['22', '90b'] if a.suite == 'all' else [a.suite]
    status = 0
    for suite in suites:
        sets = [s for s in wanted if suite == '90b' or s in STS_SETS]
        if not sets:
            continue
        title = 'SP800-22 vs NIST STS 2.1.2' if suite == '22' else \
                'SP800-90B non-IID vs ea_non_iid v1.1.8'
        print('=' * 72)
        print(title)
        print('=' * 72)
        agg = {}
        order = []
        for s in sets:
            try:
                b = load_set(s)
            except Missing as e:
                print('  %-12s MISSING  %s' % (s, e))
                status = max(status, 2)
                continue
            if _sha(b) != vec['datasets'][s]['sha256_of_bits']:
                print('  %-12s HASH MISMATCH - not the data the reference was run on' % s)
                status = max(status, 2)
                continue
            t0 = time.time()
            if suite == '22':
                rows = run22(b, vec['sp80022'][s])
            else:
                rows = run90b(b, vec['sp80090b'][s], skip_tuple=(s == 'zero_psgrid'))
            if a.detail:
                print('  -- %s  (%.0f s)' % (s, time.time() - t0))
            for name, dr in rows:
                if name not in agg:
                    agg[name] = [None, []]
                    order.append(name)
                g = agg[name]
                if dr is not None:
                    g[0] = dr if g[0] is None else max(g[0], dr)
                g[1].append(s)
                if a.detail:
                    print('     %-26s |delta| %s' % (name, _fmt(dr)))
        print('\n  %-26s %10s   %s' % ('test (max over sets)', '|delta|', 'verdict'))
        for name in order:
            dr, used = agg[name]
            if dr is None:
                verdict = 'not implemented' if 'Compression' in name else 'skipped'
            elif dr <= TOL:
                verdict = 'ok'
            elif (not R9.LONGDOUBLE_IS_EXTENDED and name in TOL_PLAIN_LD
                  and dr <= TOL_PLAIN_LD[name]):
                verdict = 'ok (<= %.0e: long double is a plain double here)' % TOL_PLAIN_LD[name]
            else:
                verdict = 'FAIL'
                status = max(status, 1)
            print('  %-26s %10s   %s' % (name, _fmt(dr), verdict))
        print()
    print('RESULT: %s' % {0: 'every value agrees with the reference',
                          1: 'at least one value DISAGREES',
                          2: 'some data were missing or did not match'}[status])
    return status


if __name__ == '__main__':
    sys.exit(main())
