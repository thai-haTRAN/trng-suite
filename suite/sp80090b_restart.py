#!/usr/bin/env python3
"""sp80090b_restart.py - SP 800-90B restart tests (3.1.4), ported from
ea_restart v1.1.8 (cpp/restart_main.cpp).

    python sp80090b_restart.py ROWFILE H_I [--word-size W] [--iid] [--seed a,b,c,d]

ROWFILE is the row dataset of 3.1.4.1: 1000 restarts x 1000 samples, one
sample per byte, restart i in bytes 1000 i .. 1000 i + 999.  H_I is the
initial entropy estimate (3.1.3).  The steps follow ea_restart:

1. read the file as ea_non_iid does; exactly 10^6 samples are required;
2. sanity check (3.1.4.3): X_max = the largest count of one value in any row
   or column of the 1000 x 1000 matrix;
3. on the row and the column datasets the estimators of the chosen track:
   non-IID (default) the estimators of 6.3 on the symbols (all ten if the
   alphabet has two symbols, otherwise MCV, t-Tuple, LRS, MultiMCW, Lag,
   MultiMMC, LZ78Y); IID the MCV estimate (6.1), plus the chi-square, LRS and
   permutation tests on rows and columns, which ea_restart prints but does
   not use;
4. validation (3.1.4.2): fail if min(H_r, H_c) < H_I / 2, else the result is
   min(H_r, H_c, H_I).  H_r and H_c start at the word size.

Three ways of setting the sanity-check cutoff are reported:

* 'code' - what ea_restart does.  The text of 3.1.4.3 is not followed:
  alpha = 1 - 0.99^(1/2000) = 5.0252e-6, and the cutoff is the
  floor((1 - alpha) R)-th smallest of R = 5 000 000 simulated maxima, each
  the largest count among the ceil(1/p) symbols of 1000 draws from the
  "inverted near-uniform" distribution (floor(1/p) symbols of probability
  p = 2^-H_I and one with the rest).  The simulation is seeded from
  /dev/urandom, so the cutoff may change from run to run; with the same seed
  and one thread it is reproduced here exactly.
* 'exact' - the same rule with the distribution of that maximum computed
  exactly instead of simulated (Poissonisation and conditioning on the total).
* 'text' - 3.1.4.3 as written: alpha = 0.000005, fail if
  P(X >= X_max) < alpha for X ~ Binomial(1000, p).

ea_restart in IID mode runs the permutation tests for the columns on the row
data (restart_main.cpp line 791: data_col.symbols = rdata), so its column
result repeats the row result.  column_perm='code' reproduces that,
column_perm='columns' tests the columns.
"""
import argparse
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sp80090b_iid as I   # noqa: E402
import sp80090b_ref as R   # noqa: E402
import sp80090b_nb as NB   # noqa: E402

njit = I.njit
_xoshiro = I._xoshiro
ROWS = COLS = 1000
SIM_ROUNDS = 5000000          # DEFAULT_SIMULATION_ROUNDS
ALPHA_TEXT = 0.000005         # 3.1.4.3 step 1
BIN_NAMES = R.NAMES
NB_NAMES = NB.NAMES


# --------------------------------------------------------------- sanity check
def alpha_code():
    return 1.0 - math.exp(math.log(0.99) / (ROWS + COLS))


@njit(cache=True)
def _simulate(p, k_eff, rounds, st, hist):
    for _ in range(rounds):
        counts = np.zeros(257, dtype=np.int64)
        for _j in range(1000):
            u = np.float64(_xoshiro(st) >> np.uint64(11)) * 1.1102230246251565e-16
            counts[int(math.floor(u / p))] += 1
        m = 0
        for j in range(k_eff):
            if m < counts[j]:
                m = counts[j]
        hist[m] += 1


def cutoff_code(H_I, k, seed=None, rounds=SIM_ROUNDS):
    """simulateBound(alpha, k, H_I, rounds) with OMP_NUM_THREADS=1."""
    st = I.seed_state(seed)
    used = [int(x) for x in st]
    p = math.pow(2.0, -H_I)
    k_eff = int(math.ceil(1.0 / p))
    assert 1 < k <= 256 and k_eff <= k
    hist = np.zeros(1001, dtype=np.int64)
    _simulate(p, k_eff, rounds, st, hist)
    idx = int(math.floor((1.0 - alpha_code()) * float(rounds))) - 1
    cum = np.cumsum(hist)
    return int(np.searchsorted(cum, idx + 1)), used


def _pois_trunc(lam, x, n):
    """pmf of Poisson(lam) on 0..x, zero above; log-space for stability."""
    j = np.arange(n + 1)
    lg = np.array([math.lgamma(v + 1.0) for v in j])
    logpmf = -lam + j * math.log(lam) - lg if lam > 0 else np.where(j == 0, 0.0, -np.inf)
    pm = np.exp(logpmf)
    pm[x + 1:] = 0.0
    return pm


def _conv_pow(a, m, n):
    out = np.zeros(n + 1)
    out[0] = 1.0
    base = a.copy()
    while m:
        if m & 1:
            out = np.convolve(out, base)[:n + 1]
        m >>= 1
        if m:
            base = np.convolve(base, base)[:n + 1]
    return out


def max_count_cdf(p, x, n=1000):
    """P(max count <= x) for n draws from the inverted near-uniform
    distribution: floor(1/p) cells of probability p and one cell with
    1 - floor(1/p) p (dropped when 1/p is an integer)."""
    m = int(math.floor(1.0 / p))
    q = 1.0 - m * p
    if q < 1e-15:
        q = 0.0
    a = _pois_trunc(n * p, x, n)
    tot = _conv_pow(a / a.sum(), m, n)
    lf = m * math.log(a.sum())
    if q > 0:
        b = _pois_trunc(n * q, x, n)
        tot = np.convolve(tot, b / b.sum())[:n + 1]
        lf += math.log(b.sum())
    # P(N = n) of the untruncated Poisson total, mean n
    lpn = -n + n * math.log(n) - math.lgamma(n + 1.0)
    return math.exp(lf + math.log(tot[n]) - lpn) if tot[n] > 0 else 0.0


def cutoff_exact(H_I, n=1000):
    """Smallest x with P(max <= x) >= 1 - alpha_code: counts up to x pass."""
    p = math.pow(2.0, -H_I)
    a = alpha_code()
    for x in range(int(math.ceil(n * p)), n + 1):
        if max_count_cdf(p, x, n) >= 1.0 - a:
            return x
    return n


def binom_sf(x, n, p):
    """P(X >= x), X ~ Binomial(n, p), summed in log space."""
    if x <= 0:
        return 1.0
    lp, lq = math.log(p), math.log1p(-p) if p < 1 else -math.inf
    terms = [math.lgamma(n + 1.0) - math.lgamma(j + 1.0) - math.lgamma(n - j + 1.0) + j * lp + (n - j) * lq
             for j in range(x, n + 1)]
    mx = max(terms)
    return math.exp(mx) * sum(math.exp(t - mx) for t in terms)


def cutoff_text(H_I, n=1000):
    """Largest x that passes 3.1.4.3: P(X >= x) >= 0.000005."""
    p = math.pow(2.0, -H_I)
    x = int(math.ceil(n * p))
    while x < n and binom_sf(x + 1, n, p) >= ALPHA_TEXT:
        x += 1
    return x


def max_counts(rows):
    M = rows.reshape(ROWS, COLS)
    xr = max(int(np.bincount(M[i]).max()) for i in range(ROWS))
    xc = max(int(np.bincount(M[:, j]).max()) for j in range(COLS))
    return xr, xc


# ----------------------------------------------------------------- estimators
def nonIID_estimates(s, k):
    """ea_restart's non-IID branch on one dataset, bits per sample."""
    if k == 2:
        out = {'MCV (6.3.1)': R.mcv(s), 'Collision (6.3.2)': R.collision(s), 'Markov (6.3.3)': R.markov(s)}
        h = R.compression(s)
        out['Compression (6.3.4)'] = None if h < 0 else h
        out['t-Tuple (6.3.5)'], out['LRS (6.3.6)'] = R.t_tuple_lrs(s)
        out['MultiMCW (6.3.7)'] = R.multimcw(s)
        out['Lag (6.3.8)'] = R.lag(s)
        out['MultiMMC (6.3.9)'] = R.multimmc(s)
        out['LZ78Y (6.3.10)'] = R.lz78y(s)
        return out
    out = {'MCV (6.3.1)': NB.mcv(s, k)}
    out['t-Tuple (6.3.5)'], out['LRS (6.3.6)'] = R.t_tuple_lrs(s)
    out['MultiMCW (6.3.7)'] = NB.multimcw(s, k)
    out['Lag (6.3.8)'] = NB.lag(s, k)
    out['MultiMMC (6.3.9)'] = NB.multimmc(s, k)
    out['LZ78Y (6.3.10)'] = NB.lz78y(s, k)
    return out


def _sub(d, symbols, raw):
    e = I.Data()
    e.__dict__.update(d.__dict__)
    e.symbols = symbols
    e.rawsymbols = raw
    return e


# ---------------------------------------------------------------------- main
def assess(raw, H_I, word_size=0, iid=False, seed=None, rounds=SIM_ROUNDS,
           column_perm='code', perms=I.PERMS, log=None):
    d = I.read_data(raw, word_size)
    if H_I > d.word_size:
        raise ValueError('H_I must be at most the word size')
    if d.alph_size <= 1:
        raise ValueError('one symbol only: no entropy')
    if d.len != ROWS * COLS:
        raise ValueError('restart data must hold exactly 10^6 samples')
    rows = d.symbols
    cols = rows.reshape(ROWS, COLS).T.ravel().copy()
    k = d.alph_size
    out = {'word_size': d.word_size, 'alphabet': k, 'H_I': H_I, 'track': 'IID' if iid else 'non-IID'}

    xr, xc = max_counts(rows)
    X = max(xr, xc)
    c_code, seed_used = cutoff_code(H_I, k, seed, rounds)
    c_exact, c_text = cutoff_exact(H_I), cutoff_text(H_I)
    p = math.pow(2.0, -H_I)
    out['sanity'] = {'X_r': xr, 'X_c': xc, 'X_max': X, 'alpha_code': alpha_code(), 'alpha_text': ALPHA_TEXT,
                     'cutoff_code': c_code, 'cutoff_exact': c_exact, 'cutoff_text': c_text,
                     'P_binom_ge_Xmax': binom_sf(X, 1000, p), 'seed': seed_used, 'rounds': rounds,
                     'pass_code': X <= c_code, 'pass_exact': X <= c_exact, 'pass_text': X <= c_text}
    if log:
        log('  sanity check: X_max %d, cutoff %d (code) %d (exact) %d (text)' % (X, c_code, c_exact, c_text))
    if not out['sanity']['pass_code']:
        out['pass'] = False
        out['failed'] = 'sanity check'
        return out

    H_r = H_c = float(d.word_size)
    if not iid:
        er = nonIID_estimates(rows, k)
        ec = nonIID_estimates(cols, k)
        out['rows'] = er
        out['cols'] = ec
        H_r = min([H_r] + [float(v) for v in er.values() if v is not None])
        H_c = min([H_c] + [float(v) for v in ec.values() if v is not None])
    else:
        mr = I.most_common(rows)[0]
        mc = I.most_common(cols)[0]
        out['rows'] = {'MCV (6.3.1)': mr}
        out['cols'] = {'MCV (6.3.1)': mc}
        H_r, H_c = min(H_r, mr), min(H_c, mc)
        chi_r, chi_c = I.chi_square_tests(rows, k), I.chi_square_tests(cols, k)
        lrs_r, lrs_c = I.len_LRS_test(rows, k), I.len_LRS_test(cols, k)
        rawmean, median = I.calc_stats(d)
        pr = I.permutation_tests(d, rawmean, median, seed, perms, log)
        if column_perm == 'code':
            pc = pr          # line 791: the "column" run is the row data again, same seed
        else:
            rawc = d.rawsymbols.reshape(ROWS, COLS).T.ravel().copy()
            pc = I.permutation_tests(_sub(d, cols, rawc), rawmean, median, seed, perms, log)
        out['iid_tests'] = {
            'chi_square': {'rows': chi_r, 'cols': chi_c, 'pass': chi_r['pass'] and chi_c['pass']},
            'LRS': {'rows': lrs_r, 'cols': lrs_c, 'pass': lrs_r['pass'] and lrs_c['pass']},
            'permutation': {'rows': pr, 'cols': pc, 'column_perm': column_perm,
                            'pass': pr['pass'] and pc['pass']},
            'note': 'printed by ea_restart, not used for the verdict'}
    out['H_r'], out['H_c'] = H_r, H_c
    out['pass'] = not (min(H_r, H_c) < H_I / 2.0)
    if not out['pass']:
        out['failed'] = 'min(H_r, H_c) < H_I/2'
    else:
        out['H'] = min(H_r, H_c, H_I)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('file')
    ap.add_argument('H_I', type=float)
    ap.add_argument('--word-size', type=int, default=0)
    ap.add_argument('--iid', action='store_true')
    ap.add_argument('--seed', help='a,b,c,d (4 x 64 bit) for the cutoff simulation and the shuffles')
    ap.add_argument('--rounds', type=int, default=SIM_ROUNDS)
    ap.add_argument('--column-perm', choices=['code', 'columns'], default='code')
    a = ap.parse_args()
    seed = [int(x, 0) for x in a.seed.split(',')] if a.seed else None
    raw = np.fromfile(a.file, dtype=np.uint8)
    r = assess(raw, a.H_I, a.word_size, a.iid, seed, a.rounds, a.column_perm, log=print)
    s = r['sanity']
    print('X_r %d  X_c %d  X_max %d' % (s['X_r'], s['X_c'], s['X_max']))
    print('cutoff: code %d (alpha %.17g, %d rounds, seed %s)  exact %d  text %d (alpha %g)' % (
        s['cutoff_code'], s['alpha_code'], s['rounds'], ','.join(map(str, s['seed'])),
        s['cutoff_exact'], s['cutoff_text'], s['alpha_text']))
    if 'H_r' in r:
        print('H_r %.17g  H_c %.17g  H_I %.17g' % (r['H_r'], r['H_c'], r['H_I']))
    print('restart tests: %s%s' % ('PASSED, H = %.17g' % r['H'] if r['pass'] else 'FAILED',
                                   '' if r['pass'] else ' (%s)' % r['failed']))
    return 0 if r['pass'] else 1


if __name__ == '__main__':
    sys.exit(main())
