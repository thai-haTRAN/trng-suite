#!/usr/bin/env python3
"""verify_ref.py - do the 'ref' branches reproduce the NIST reference programs?

    python verify_ref.py                      both suites, all data sets
    python verify_ref.py --suite 22           SP800-22 only   (about 1 min)
    python verify_ref.py --suite 90b          SP800-90B only  (about 25 s per set)
    python verify_ref.py --suite 90b --sets pi,e
    python verify_ref.py --detail             one line per data set as well

WHAT IS COMPARED

ref_vectors.json holds what NIST STS 2.1.2 and SP800-90B_EntropyAssessment
v1.1.8 printed, to 17 significant digits, on ten data sets.  How the two
programs were built and run is recorded inside the file.  The expected values
come from those programs, never from this project's code.

Two columns are printed for every test:

    ref   sp80022_ref.py / sp80090b_ref.py   must agree, |delta| <= 1e-15
    now   sp80022.py / sp80090b.py /         how far the project's existing
          sp90b_predictors.py / ais31_v3.py  code is from the reference today

'now' is information, not a pass/fail.  SP800-22 'now' is run with the
reference's parameters (Block frequency M = 128), so that only the
implementation differs.

DATA SETS AND WHERE THEY ARE READ FROM

    pi e sqrt2 sqrt3 sha1     the STS 2.1.2 sample files in data/sts/
                              (override: STS_DATA, a directory with data.pi
                              etc., or STS_ZIP, the sts-2_1_2.zip of NIST)
    zero_beat zero_psgrid     zero-entropy generators in data/zero_entropy/
    zero_lfsr                 (override: TRNG_EXHIBIT)
    bms_p0.3 markov_0.8       generated here from a fixed seed

Every set is checked against the SHA-256 stored in ref_vectors.json before it
is used, so a different file, a different bit order or a different numpy
stream is reported as such instead of as a failed test.

TOLERANCE

1e-15 absolute (one exception, below).  That is a few ulp of a value in [0.1, 1]; the largest
difference seen on the reference machine was 7.2e-16 (Cumulative sums), from
erfc/normal in the C library versus scipy.  It is the criterion Sys and Riha
used to validate their faster STS ("Faster Randomness Testing with the NIST
Statistical Test Suite", SPACE 2014): agreement in the last bits
of the double, not "to a few decimals".

The exception: Compression on a machine where numpy.longdouble is only a
double (Windows) is accepted at 1e-13 and the verdict says so.

Exit status 0 when every 'ref' value agrees, 1 otherwise, 2 if a data set is
missing or does not match its hash.
"""
import argparse
import hashlib
import json
import os
import sys
import time
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

TOL = 1e-15
# Where numpy.longdouble is a plain double (Windows), Compression's G() loses
# the 80-bit intermediate and moves by a few 1e-15 (3.2e-15 measured on
# bms_p0.3).  That case is accepted at 1e-13 and labelled, never hidden.
TOL_PLAIN_LD = {'Compression (6.3.4)': 1e-13}
STS_SETS = ['pi', 'e', 'sqrt2', 'sqrt3', 'sha1']
ALL_SETS = STS_SETS + ['bms_p0.3', 'markov_0.8', 'zero_beat', 'zero_lfsr', 'zero_psgrid']
STS_DATA_DIRS = [os.environ.get('STS_DATA'), os.path.join(HERE, '..', 'data', 'sts')]
STS_ZIP_DIRS = [os.environ.get('STS_ZIP')]
EXHIBIT_DIRS = [os.environ.get('TRNG_EXHIBIT'),
                os.path.join(HERE, '..', 'data', 'zero_entropy')]


class Missing(Exception):
    pass


def _first(paths, test):
    for p in paths:
        if p and test(p):
            return os.path.abspath(p)
    return None


def _ascii_bits(raw, n):
    t = np.frombuffer(raw, dtype=np.uint8)
    t = t[(t == 48) | (t == 49)] - 48
    return t[:n].astype(np.uint8)


def load_set(name, n=1000000):
    if name in STS_SETS:
        d = _first(STS_DATA_DIRS, lambda p: os.path.isfile(os.path.join(p, 'data.' + name)))
        if d is not None:
            raw = open(os.path.join(d, 'data.' + name), 'rb').read()
        else:
            z = _first(STS_ZIP_DIRS, os.path.isfile)
            if z is None:
                raise Missing('data.%s not found (set STS_DATA or STS_ZIP)' % name)
            with zipfile.ZipFile(z) as zf:
                raw = zf.read('sts-2.1.2/sts-2.1.2/data/data.' + name)
        if name == 'sha1':
            return np.unpackbits(np.frombuffer(raw, dtype=np.uint8))[:n]
        return _ascii_bits(raw, n)
    if name.startswith('zero_'):
        f = 'zero_entropy_%s.bin' % name[5:]
        d = _first(EXHIBIT_DIRS, lambda p: os.path.isfile(os.path.join(p, f)))
        if d is None:
            raise Missing('%s not found (set TRNG_EXHIBIT)' % f)
        return np.unpackbits(np.fromfile(os.path.join(d, f), dtype=np.uint8))[:n]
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
    import sp80022 as S
    import sp80022_ref as R
    now = {
        "Frequency": lambda: [S.frequency(b)],
        "BlockFrequency": lambda: [S.block_frequency(b, M=128)],
        "CumulativeSums": lambda: S.cumulative_sums(b),
        "Runs": lambda: [S.runs(b)],
        "LongestRun": lambda: [S.longest_run(b)],
        "Rank": lambda: [S.matrix_rank(b)],
        "FFT": lambda: [S.dft_spectral(b)],
        "NonOverlappingTemplate": lambda: S.nonoverlapping_template(b),
        "OverlappingTemplate": lambda: [S.overlapping_template(b)],
        "Universal": lambda: [S.universal(b)],
        "ApproximateEntropy": lambda: [S.approximate_entropy(b)],
        "RandomExcursions": lambda: S.random_excursions(b),
        "RandomExcursionsVariant": lambda: S.random_excursions_variant(b),
        "Serial": lambda: S.serial(b),
        "LinearComplexity": lambda: [S.linear_complexity(b)],
    }
    rows = []
    for (name, fn), sts in zip(R.TESTS, R.STS_DIRS):
        ref = [float(x) for x in expected[sts]]
        rows.append((name, _delta(ref, fn(b)), _delta(ref, now[sts]())))
    return rows


# ----------------------------------------------------------------- SP800-90B
def run90b(b, expected, skip_tuple):
    import sp80090b as S
    import suffix_est as X
    import sp90b_predictors as P
    import ais31_v3 as A
    import sp80090b_ref as R
    got = R.assess(b, skip_tuple=skip_tuple)
    now = dict.fromkeys(R.NAMES)
    now['MCV (6.3.1)'] = float(S.mcv(b, 2))
    now['Collision (6.3.2)'] = float(S.collision_bits(b))
    now['Markov (6.3.3)'] = float(S.markov_bits(b))
    if not skip_tuple:
        h, t = X.t_tuple(b)
        h2, _ = X.lrs(b, max(t + 1, 2))
        now['t-Tuple (6.3.5)'] = None if h is None else float(h)
        now['LRS (6.3.6)'] = None if h2 is None else float(h2)
    now['MultiMCW (6.3.7)'] = float(P.multimcw(b)[0])
    now['Lag (6.3.8)'] = float(P.lag(b)[0])
    now['MultiMMC (6.3.9)'] = float(A.t3_multimmc(b)[0])
    now['LZ78Y (6.3.10)'] = float(A.t4_lz78y(b)[0])
    rows = []
    for k in R.NAMES:
        ref = [float(expected[k])]
        g = None if got[k] is None else [got[k]]
        nw = None if now[k] is None else [now[k]]
        rows.append((k, _delta(ref, g), _delta(ref, nw)))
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
    print('tolerance on ref  : |delta| <= %.0e\n' % TOL)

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
            for name, dr, dn in rows:
                if name not in agg:
                    agg[name] = [None, None, []]
                    order.append(name)
                g = agg[name]
                if dr is not None:
                    g[0] = dr if g[0] is None else max(g[0], dr)
                if dn is not None:
                    g[1] = dn if g[1] is None else max(g[1], dn)
                g[2].append(s)
                if a.detail:
                    print('     %-26s ref %s   now %s' % (name, _fmt(dr), _fmt(dn)))
        print('\n  %-26s %10s %10s   %s' % ('test (max over sets)', 'ref', 'now', 'verdict'))
        for name in order:
            dr, dn, used = agg[name]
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
            print('  %-26s %10s %10s   %s' % (name, _fmt(dr), _fmt(dn), verdict))
        print()
    print('RESULT: %s' % {0: 'every ref value agrees with the reference',
                          1: 'at least one ref value DISAGREES',
                          2: 'some data were missing or did not match'}[status])
    return status


if __name__ == '__main__':
    sys.exit(main())
