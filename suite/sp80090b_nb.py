#!/usr/bin/env python3
"""sp80090b_nb.py - SP 800-90B non-IID estimators on non-binary symbols, as
ea_non_iid v1.1.8 computes H_original for data with more than two symbols.

sp80090b_ref.py covers binary data (all ten estimators).  For an alphabet of
k > 2 symbols ea_non_iid runs seven estimators on the symbols (non_iid_main.cpp):
MCV (6.3.1), t-Tuple and LRS (6.3.5, 6.3.6), MultiMCW, Lag, MultiMMC and
LZ78Y (6.3.7 - 6.3.10).  Collision, Markov and Compression are binary only.
This file ports those seven line by line, including every tie rule:

* symbols are mapped down to 0 .. k-1 in increasing order of value
  (shared/utils.h read_file_subset, symbol_map_down_table);
* MultiMCW (non_iid/multi_mcw_test.h): a window's most frequent symbol is
  kept until it leaves the window; a new symbol takes it over on a tie
  (max_cnts <= count); after a departure the alphabet is rescanned and the
  most recently seen symbol wins a tie; the winner moves on >= ;
* Lag (non_iid/lag_test.h): scores are updated from the smallest lag up and
  the winner moves on >= , so the largest lag scored in a step wins a tie;
* MultiMMC and LZ78Y (non_iid/multi_mmc_test.h, lz78y_test.h): the
  PostfixDictionary predicts the largest symbol among those with the highest
  count; MultiMMC stops looking at longer contexts once one is missing and
  caps each depth at 100 000 (context, symbol) pairs; LZ78Y caps the number
  of contexts at 65 536 and keeps counting postfixes of known contexts;
* predictionEstimate (shared/utils.h) with k = alphabet size, as in
  sp80090b_ref.prediction_estimate.

Every estimate is in bits per symbol.  nist_bin_crosscheck.py checks the
seven against ea_non_iid on the six multi-bit sample files that NIST ships
with the tool.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sp80090b_ref as R  # noqa: E402

ZALPHA = 2.5758293035489008          # cpp/shared/utils.h
NAMES = ['MCV (6.3.1)', 't-Tuple (6.3.5)', 'LRS (6.3.6)', 'MultiMCW (6.3.7)',
         'Lag (6.3.8)', 'MultiMMC (6.3.9)', 'LZ78Y (6.3.10)']


def map_symbols(raw, word_size=8):
    """read_file_subset: mask to word_size bits, map distinct values to 0 .. k-1."""
    v = np.asarray(raw, dtype=np.uint8) & ((1 << word_size) - 1)
    vals, inv = np.unique(v, return_inverse=True)
    return inv.astype(np.uint8), int(vals.size)


def _pe(C, N, run, k):
    return R.prediction_estimate(C, N, run, k)[0]


# ------------------------------------------------------------------ 6.3.1
def mcv(s, k):
    n = s.size
    mode = int(np.bincount(s, minlength=k).max())
    pmax = mode / float(n)
    ub = min(1.0, pmax + ZALPHA * math.sqrt(pmax * (1.0 - pmax) / (n - 1.0)))
    return -math.log2(ub)


# ------------------------------------------------------------------ 6.3.7
def multimcw(s, k):
    W = [63, 255, 1023, 4095]
    L = len(s)
    if L < W[-1] + 1:
        return None
    d = s.tolist()
    cnt = [[0] * k for _ in W]
    pos = [[0] * k for _ in W]
    mx = [0] * 4
    freq = [0] * 4
    score = [0] * 4
    for i in range(W[-1]):
        x = d[i]
        for j in range(4):
            if i < W[j]:
                cnt[j][x] += 1
                if mx[j] <= cnt[j][x]:
                    mx[j] = cnt[j][x]
                    freq[j] = x
                pos[j][x] = i
    winner = C = run = maxrun = 0
    for i in range(W[0], L):
        x = d[i]
        if freq[winner] == x:
            C += 1
            run += 1
            if run > maxrun:
                maxrun = run
        else:
            run = 0
        for j in range(4):
            if i >= W[j] and freq[j] == x:
                score[j] += 1
                if score[j] >= score[winner]:
                    winner = j
        for j in range(4):
            if i >= W[j]:
                old = d[i - W[j]]
                cj = cnt[j]
                cj[old] -= 1
                cj[x] += 1
                pos[j][x] = i
                if old != freq[j] and mx[j] <= cj[x]:
                    mx[j] = cj[x]
                    freq[j] = x
                elif old == freq[j]:
                    mx[j] -= 1
                    mp = i - W[j]
                    pj = pos[j]
                    for a in range(k):
                        if mx[j] < cj[a] or (mx[j] == cj[a] and mp <= pj[a]):
                            mx[j] = cj[a]
                            freq[j] = a
                            mp = pj[a]
    return _pe(C, L - W[0], maxrun, k)


# ------------------------------------------------------------------ 6.3.8
def lag(s, k, D=128):
    d = s.tolist()
    L = len(d)
    last = [[] for _ in range(k)]       # positions of each symbol, oldest first
    score = [0] * D
    winner = high = C = run = maxrun = 0
    last[d[0]].append(0)
    for i in range(1, L):
        x = d[i]
        if x == d[i - winner - 1]:
            C += 1
            run += 1
            if run > maxrun:
                maxrun = run
        else:
            run = 0
        buf = last[x]
        cutoff = i - D if i >= D else 0
        for p in reversed(buf):          # most recent first: lag 1 upward
            if p < cutoff:
                break
            off = i - p - 1
            score[off] += 1
            if score[off] >= high:
                winner = off
                high = score[off]
        buf.append(i)
        if len(buf) > D:
            del buf[0]
    return _pe(C, L - 1, maxrun, k)


# ---------------------------------------------------------- PostfixDictionary
class _Post:
    __slots__ = ('c', 'best', 'pred')

    def __init__(self):
        self.c = {}
        self.best = 0
        self.pred = 0

    def inc(self, y, make_new):
        n = self.c.get(y)
        new = False
        if n is not None:
            n += 1
        elif make_new:
            new = True
            n = 1
        else:
            return False
        self.c[y] = n
        if n > self.best or (n == self.best and y > self.pred):
            self.pred = y
            self.best = n
        return new


# ------------------------------------------------------------------ 6.3.9
def multimmc(s, k, D=16, MAX=100000):
    d = s.tolist()
    L = len(d)
    if L < 3:
        return None
    N = L - 2
    M = [dict() for _ in range(D)]
    entries = [0] * D
    for t in range(D):
        if t < N:
            M[t].setdefault(tuple(d[0:t + 1]), _Post()).inc(d[t + 1], True)
            entries[t] = 1
    score = [0] * D
    winner = C = run = maxrun = 0
    for i in range(2, L):
        found = False
        cur_w = winner
        y = d[i]
        for t in range(min(D, i - 1)):
            if t == 0 or found:
                key = tuple(d[i - t - 1:i])
                ent = M[t].get(key)
                found = ent is not None
            if found:
                if ent.pred == y:
                    score[t] += 1
                    if score[t] >= score[winner]:
                        winner = t
                    if t == cur_w:
                        C += 1
                        run += 1
                        if run > maxrun:
                            maxrun = run
                elif t == cur_w:
                    run = 0
                if ent.inc(y, entries[t] < MAX):
                    entries[t] += 1
            elif entries[t] < MAX:
                key = tuple(d[i - t - 1:i])
                M[t].setdefault(key, _Post()).inc(y, True)
                entries[t] += 1
    return _pe(C, N, maxrun, k)


# ------------------------------------------------------------------ 6.3.10
def lz78y(s, k, B=16, MAXD=65536):
    d = s.tolist()
    L = len(d)
    if L < B + 2:
        return None
    N = L - B - 1
    Dct = [dict() for _ in range(B)]
    size = 0
    for j in range(1, B + 1):
        Dct[j - 1].setdefault(tuple(d[B - j:B]), _Post()).inc(d[B], True)
        size += 1
    C = run = maxrun = 0
    for i in range(B + 1, L):
        y = d[i]
        have = False
        pred = 0
        mc = 0
        for j in range(B, 0, -1):
            key = tuple(d[i - j:i])
            ent = Dct[j - 1].get(key)
            if ent is not None:
                if ent.best > mc:
                    mc = ent.best
                    pred = ent.pred
                    have = True
                ent.inc(y, True)
            elif size < MAXD:
                p = _Post()
                p.inc(y, True)
                Dct[j - 1][key] = p
                size += 1
        if have and pred == y:
            C += 1
            run += 1
            if run > maxrun:
                maxrun = run
        else:
            run = 0
    return _pe(C, N, maxrun, k)


# ------------------------------------------------------------------ all
def assess(raw, word_size=8):
    """H_original of non-binary data: the seven estimators, bits per symbol."""
    s, k = map_symbols(raw, word_size)
    if k <= 2:
        raise ValueError('binary data: use sp80090b_ref.assess')
    tt, lrs_ = R.t_tuple_lrs(s)
    out = {'MCV (6.3.1)': mcv(s, k), 't-Tuple (6.3.5)': tt, 'LRS (6.3.6)': lrs_,
           'MultiMCW (6.3.7)': multimcw(s, k), 'Lag (6.3.8)': lag(s, k),
           'MultiMMC (6.3.9)': multimmc(s, k), 'LZ78Y (6.3.10)': lz78y(s, k)}
    out['_k'] = k
    return out
