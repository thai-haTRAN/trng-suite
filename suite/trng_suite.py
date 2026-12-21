#!/usr/bin/env python3
"""trng_suite.py - one command, one data file, SP 800-22 + SP 800-90B + AIS 31.

    python trng_suite.py data.bin                       everything, report to stdout
    python trng_suite.py data.bin --md report.md --json report.json
    python trng_suite.py data.bin --parts 22,90b        only some parts
    python trng_suite.py data.bin --parts 22,90b,iid,ais31,online   add the IID track
    python trng_suite.py data.txt --ascii               '0'/'1' text instead of bytes
    python trng_suite.py data.bin --lsb                 bit order inside a byte
    python trng_suite.py data.bin --claim-h 0.9         entropy claim for the online tests
    python trng_suite.py data.bin --sample-bits 8       one sample per byte, 8-bit symbols
    python trng_suite.py data.bin --sample-bits 4 --restart rows.bin --cond 512,256,256
                                                        restart tests, then a vetted conditioner

WHAT EACH PART REPORTS

  22     SP 800-22r1a, 15 tests, 161 p-values per sequence of --n bits
         (default 10^6), on up to --max-seq sequences.  Two columns:
           ref  sp80022_ref.py  bit-exact with NIST STS 2.1.2
           fix  sp80022_fix.py  exact constants, accurate igamc
         One sequence: p-value and pass at alpha = 0.01.  Several: proportion
         passing against the 4.2.1 bound; from 55 sequences on, the 4.2.2
         uniformity P-value_T.  A test whose decision differs between ref and
         fix is marked.  Random excursions (variant) use only sequences with
         J >= 500 cycles, as the publication does.
  90b    SP 800-90B non-IID track, 10 estimators on the first 10^6 bits,
         sp80090b_ref.py (bit-exact with ea_non_iid v1.1.8).
         With --sample-bits W > 1 (one sample per byte, low W bits, as
         ea_non_iid reads a file): H_original from the 7 estimators that run
         on symbols (sp80090b_nb.py) and H_bitstring from the 10 binary ones
         on the first 10^6 bits of the bit string (as ea_non_iid -t); the
         entropy per sample is min(H_original, W x H_bitstring).
  iid    SP 800-90B IID track (not in the default --parts: a source that
         fails needs all 10 000 shuffles, about an hour): MCV estimate, the
         chi-square and LRS tests and the 19 permutation statistics
         (sp80090b_iid.py) on the first --iid-max samples.  Deterministic
         values bit-exact with ea_iid v1.1.8 built without FMA, the counts
         identical for the same seed.
         The seed is reported; --seed repeats a run.
  --restart ROWFILE   SP 800-90B 3.1.4 restart tests (sp80090b_restart.py):
         sanity check and H_r, H_c on the 1000 x 1000 restart matrix, track
         non-IID or --restart-iid, H_I from --h-i or from this file's
         90b (or iid) result.  The sanity-check cutoff is reported three ways:
         ea_restart's simulation (seeded, reproducible with --seed), the exact
         distribution of the same rule, and the text of 3.1.4.3.
         Non-IID estimates within 1e-12 of ea_restart, everything else
         identical (8 NIST files).
  --cond N_IN,N_OUT,NW   SP 800-90B 3.1.5 (sp80090b_conditioning.py): h_out of
         a vetted conditioning component, or non-vetted with --cond-hprime or
         --cond-file; h_in = n_in / W x H unless --cond-hin.  Identical to
         ea_conditioning on 55 752 printed values.
  ais31  AIS 31 v3.0 T_irn on the first 2 040 000 bits: T1 monobit, T2 poker
         (ais31_v3.py), T3 MultiMMC and T4 LZ78Y (sp80090b_ref.py; par. 899:
         identical to SP 800-90B).  Needs 2 040 000 bits; skipped otherwise.
  online Online tests run over the whole file, with what they would cost:
           RCT and APT (SP 800-90B 4.4, alpha = 2^-20) on the samples, set
           up for the entropy claim H per sample (--claim-h, else the 90b
           result, else the sample width); APT window 1024 for binary
           samples, 512 otherwise (4.4.2);
           AIS 31 sec. 5.5.2 Scenario I scheme (poker basic test, ER 1a,
           1b, 2 per suite of 1024 x 1024 bits, ER 3).
         Observed alarms are set against the number EXPECTED from an iid
         source with the measured bit frequency and with the claim, computed
         exactly by sp90b_health.py and ais31_online.py.

What the report cannot say (AIS 31 par. 889, 906; SP 800-90B 4.1): passing
any of this is a sanity check, not evidence of entropy.  The entropy claim of
a PTRNG rests on its stochastic model; the online-test part only shows what
the tests would do on this data.
"""
import argparse
import hashlib
import json
import math
import os
import platform
import sys
import time

import numpy as np

VERSION = '1.0.0'
AUTHORS = 'Thai-Ha Tran and Khac-Hoan Pham'
AFFILIATION = 'Faculty of Radio and Electronic Engineering, Le Quy Don Technical University, Hanoi'
CONTACT = 'hathaitran@lqdtu.edu.vn'
URL = 'https://github.com/thai-haTRAN/trng-suite'

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

ALPHA = 0.01


# --------------------------------------------------------------------- input
def load_samples(path, w):
    """One sample per byte, low w bits (ea_non_iid read_file_subset).  Returns
    (samples, bit string): each sample written as w bits, MSB first."""
    raw = np.fromfile(path, dtype=np.uint8) & ((1 << w) - 1)
    if w == 1:
        return raw, raw.copy()
    bits = ((raw[:, None] >> np.arange(w - 1, -1, -1)) & 1).astype(np.uint8).ravel()
    return raw, bits


def load_bits(path, ascii_=False, lsb=False):
    raw = open(path, 'rb').read()
    if ascii_:
        t = np.frombuffer(raw, dtype=np.uint8)
        return (t[(t == 48) | (t == 49)] - 48).astype(np.uint8)
    return np.unpackbits(np.frombuffer(raw, dtype=np.uint8),
                         bitorder='little' if lsb else 'big')


# ------------------------------------------------------------------ SP800-22
def _cycles(b):
    s = np.cumsum(2 * b.astype(np.int64) - 1)
    return int((s == 0).sum()) + (0 if s[-1] == 0 else 1)


def part22(bits, n, max_seq, log):
    import sp80022_ref as R
    import sp80022_fix as F
    m = min(bits.size // n, max_seq)
    if m == 0:
        return {'skipped': 'need at least %d bits' % n}
    names = [nm for nm, _ in R.TESTS]
    res = {nm: {'ref': [], 'fix': []} for nm in names}
    for k in range(m):
        b = bits[k * n:(k + 1) * n]
        J = _cycles(b)
        t0 = time.time()
        for (nm, fr), (_, ff) in zip(R.TESTS, F.TESTS):
            pr = np.ravel(fr(b)).astype(float)
            pf = np.ravel(ff(b)).astype(float)
            if nm.startswith('Random excursions') and J < 500:
                continue
            res[nm]['ref'].append(pr)
            res[nm]['fix'].append(pf)
        log('  SP 800-22 sequence %d/%d  (%.0f s, J = %d)' % (k + 1, m, time.time() - t0, J))
    out = {'sequences': m, 'n': n, 'tests': {}}
    lo = 1 - ALPHA - 3 * math.sqrt(ALPHA * (1 - ALPHA) / m) if m > 1 else None
    from scipy.special import gammaincc
    for nm in names:
        if not res[nm]['ref']:
            out['tests'][nm] = {'skipped': 'no sequence with J >= 500'}
            continue
        P = {c: np.array(res[nm][c]) for c in ('ref', 'fix')}     # (sequences, p-values)
        row = {'used': int(P['ref'].shape[0]), 'p_values_per_sequence': int(P['ref'].shape[1])}
        for c in ('ref', 'fix'):
            prop = (P[c] >= ALPHA).mean(axis=0)
            row[c] = {'min_p': float(P[c].min()), 'worst_proportion': float(prop.min())}
            if P[c].shape[0] >= 55:
                pts = []
                for j in range(P[c].shape[1]):
                    h = np.bincount(np.minimum((P[c][:, j] * 10).astype(int), 9), minlength=10)
                    e = P[c].shape[0] / 10.0
                    pts.append(float(gammaincc(4.5, ((h - e) ** 2 / e).sum() / 2.0)))
                row[c]['min_P_T'] = min(pts)
                row[c]['nonuniform'] = int(sum(x < 1e-4 for x in pts))
            row[c]['_prop'] = prop
        if P['ref'].shape[0] == 1:
            K = P['ref'].shape[1]
            for c in ('ref', 'fix'):
                below = int((P[c] < ALPHA).sum())
                row[c]['below_alpha'] = below
                # one p-value: pass/fail.  Several (5.7: each is a test of its
                # own): report how many fall below alpha against K * alpha.
                row[c]['pass'] = bool(below == 0) if K == 1 else None
            row['expected_below_alpha'] = K * ALPHA
        else:
            from scipy.stats import binom
            ms = P['ref'].shape[0]
            K = P['ref'].shape[1]
            lo_k = 1 - ALPHA - 3 * math.sqrt(ALPHA * (1 - ALPHA) / ms)
            # P(a sub-test of a good generator falls below the bound), exact
            p_sub = float(binom.cdf(math.ceil(lo_k * ms - 1e-12) - 1, ms, 1 - ALPHA))
            for c in ('ref', 'fix'):
                row[c]['below_bound'] = int((row[c]['_prop'] < lo_k).sum())
                if K == 1:
                    ok = row[c]['below_bound'] == 0 and row[c].get('nonuniform', 0) == 0
                    row[c]['pass'] = bool(ok)
                else:
                    row[c]['pass'] = None
            row['proportion_bound'] = lo_k
            row['expected_below_bound'] = K * p_sub
        row['ref_fix_differ'] = (row['ref']['pass'] != row['fix']['pass']
                                 or row['ref'].get('below_alpha') != row['fix'].get('below_alpha')
                                 or row['ref'].get('below_bound') != row['fix'].get('below_bound'))
        for c in ('ref', 'fix'):
            row[c].pop('_prop', None)
        row['max_abs_p_diff'] = float(np.abs(P['ref'] - P['fix']).max())
        out['tests'][nm] = row
    out['proportion_bound'] = lo
    return out


# ----------------------------------------------------------------- SP800-90B
def part90b(bits, skip_tuple, log, samples=None, w=1):
    import sp80090b_ref as R
    if w > 1:
        return _part90b_multibit(bits, samples, w, skip_tuple, log)
    if bits.size < 10 ** 6:
        return {'skipped': 'need 10^6 bits'}
    t0 = time.time()
    r = R.assess(bits[:10 ** 6], skip_tuple=skip_tuple)
    log('  SP 800-90B non-IID  (%.0f s)' % (time.time() - t0))
    vals = {k: (None if v is None else float(v)) for k, v in r.items()}
    have = {k: v for k, v in vals.items() if v is not None}
    k_min = min(have, key=have.get)
    return {'estimators': vals, 'h_min': have[k_min], 'binding': k_min,
            'skipped_estimators': [k for k, v in vals.items() if v is None]}


def _part90b_multibit(bits, samples, w, skip_tuple, log):
    """ea_non_iid -i -t on W-bit samples: H_original (7 estimators on the
    symbols) and H_bitstring (10 on the first 10^6 bits); per sample
    min(H_original, W x H_bitstring)."""
    import sp80090b_ref as R
    import sp80090b_nb as NB
    t0 = time.time()
    rn = NB.assess(samples, w)
    k = rn.pop('_k')
    orig = {key: (None if v is None else float(v)) for key, v in rn.items()}
    rb = R.assess(bits[:10 ** 6], skip_tuple=skip_tuple)
    bitv = {key: (None if v is None else float(v)) for key, v in rb.items()}
    log('  SP 800-90B non-IID, %d-bit samples  (%.0f s)' % (w, time.time() - t0))
    ho = {kk: v for kk, v in orig.items() if v is not None}
    hb = {kk: v for kk, v in bitv.items() if v is not None}
    ko, kb = min(ho, key=ho.get), min(hb, key=hb.get)
    if ho[ko] <= w * hb[kb]:
        h, binding = ho[ko], 'H_original, ' + ko
    else:
        h, binding = w * hb[kb], 'H_bitstring x %d, %s' % (w, kb)
    return {'sample_bits': w, 'alphabet': k, 'samples': int(samples.size),
            'estimators_original': orig, 'H_original': ho[ko], 'binding_original': ko,
            'estimators_bitstring': bitv, 'H_bitstring': hb[kb], 'binding_bitstring': kb,
            'bitstring_bits': int(min(bits.size, 10 ** 6)),
            'h_min': h, 'binding': binding, 'h_min_per_bit': h / w,
            'skipped_estimators': [kk for kk, v in bitv.items() if v is None]}


def part_iid(bits, log, samples=None, w=1, max_samples=10 ** 6, seed=None):
    """ea_iid -i -t: MCV estimate, chi-square and LRS tests, 19 permutation
    statistics (sp80090b_iid.py).  Binary input: the bits are the samples."""
    import sp80090b_iid as I
    x = bits if w == 1 else samples
    if x.size < 10 ** 6:
        # SP 800-90B 3.1.1: at least 10^6 samples (ea_iid warns and goes on)
        note = 'fewer than 10^6 samples (SP 800-90B 3.1.1)'
    else:
        note = None
    if max_samples:
        x = x[:max_samples]
    t0 = time.time()
    r = I.assess(np.ascontiguousarray(x, dtype=np.uint8), word_size=w, seed=seed, log=log)
    log('  SP 800-90B IID, %d shuffles  (%.0f s)' % (r['permutation']['shuffles'], time.time() - t0))
    p = r['permutation']
    failed = [k for k, c in p['counts'].items() if c[0] + c[1] <= 5 or c[1] + c[2] <= 5]
    out = {'sample_bits': w, 'samples': r['samples'], 'alphabet': r['alphabet'],
           'raw_mean': float(r['raw_mean']), 'median': float(r['median']),
           'H_original': float(r['MCV_original']['H']),
           'H_bitstring': float(r['MCV_bitstring']['H']) if 'MCV_bitstring' in r else None,
           'h_assessed': float(r['h_assessed']),
           'chi_square': {k: ({kk: (float(vv) if kk != 'df' else int(vv)) for kk, vv in v.items()}
                              if isinstance(v, dict) else bool(v)) for k, v in r['chi_square'].items()},
           'LRS': {'P_col': float(r['LRS']['P_col']), 'W': r['LRS']['W'],
                   'Pr': float(r['LRS']['Pr']), 'pass': bool(r['LRS']['pass'])},
           'permutation': {'shuffles': p['shuffles'], 'seed': p['seed'], 'pass': bool(p['pass']),
                           'failed': failed, 'counts': p['counts']},
           'iid': bool(r['iid'])}
    if note:
        out['note'] = note
    return out


def part_restart(path, H_I, h_source, w, iid, seed, colperm, log):
    """SP 800-90B 3.1.4 on a row dataset (sp80090b_restart.py)."""
    import sp80090b_restart as S
    raw = np.fromfile(path, dtype=np.uint8)
    t0 = time.time()
    r = S.assess(raw, H_I, w, iid, seed, column_perm=colperm, log=log)
    log('  SP 800-90B restart tests  (%.0f s)' % (time.time() - t0))
    out = {'file': os.path.basename(path), 'sha256': hashlib.sha256(raw.tobytes()).hexdigest(),
           'H_I': H_I, 'H_I_source': h_source, 'track': r['track'], 'word_size': r['word_size'],
           'alphabet': r['alphabet'], 'sanity': r['sanity'], 'pass': bool(r['pass'])}
    for k in ('H_r', 'H_c', 'H', 'failed'):
        if k in r:
            out[k] = r[k]
    for k in ('rows', 'cols'):
        if k in r:
            out[k] = {kk: (None if v is None else float(v)) for kk, v in r[k].items()}
    if 'iid_tests' in r:
        t = r['iid_tests']
        out['iid_tests'] = {'chi_rows': bool(t['chi_square']['rows']['pass']), 'chi_cols': bool(t['chi_square']['cols']['pass']),
                            'lrs_rows': bool(t['LRS']['rows']['pass']), 'lrs_cols': bool(t['LRS']['cols']['pass']),
                            'perm_rows': bool(t['permutation']['rows']['pass']),
                            'perm_cols': bool(t['permutation']['cols']['pass']), 'column_perm': colperm}
    return out


def part_conditioning(spec, h_in, h_source, hprime, hprime_file, iid, log):
    """SP 800-90B 3.1.5 (sp80090b_conditioning.py)."""
    import sp80090b_conditioning as K
    n_in, n_out, nw = (int(x) for x in spec.split(','))
    vetted = hprime is None and hprime_file is None
    hp_src = None
    if hprime_file:
        hprime = repr(K.h_prime_from_file(hprime_file, iid))
        hp_src = '%s, %s estimators on its bit string' % (os.path.basename(hprime_file), 'MCV' if iid else 'non-IID')
    elif hprime is not None:
        hp_src = '--cond-hprime'
    r = K.assess(n_in, n_out, nw, repr(float(h_in)), hprime, vetted)
    out = {'n_in': n_in, 'n_out': n_out, 'nw': r['nw'], 'h_in': float(r['h_in']), 'h_in_source': h_source,
           'vetted': vetted, 'output_entropy': K.fmt(r['output_entropy']), 'max_term': r['max_term'],
           'h_out': K.fmt(r['h_out']), 'h_out_per_bit': float(r['h_out']) / n_out}
    if not vetted:
        out.update({'h_prime': K.fmt(r['h_prime']), 'h_prime_source': hp_src,
                    'bound_0.999n_out': K.fmt(r['bound_0.999n_out']), "h'_n_out": K.fmt(r["h'_n_out"])})
    log('  SP 800-90B conditioning: h_out = %s of %d bits' % (out['h_out'], n_out))
    return out


# -------------------------------------------------------------------- AIS 31
def part_ais31(bits, log):
    import ais31_v3 as A
    import sp80090b_ref as R
    if bits.size < A.SUITE_BITS:
        return {'skipped': 'need %d bits, have %d' % (A.SUITE_BITS, bits.size)}
    o = 0
    b1 = bits[o:o + A.T1_M]; o += A.T1_M
    b2 = bits[o:o + A.T2_M]; o += A.T2_M
    b3 = bits[o:o + A.T3_M]; o += A.T3_M
    b4 = bits[o:o + A.T4_M]
    t0 = time.time()
    ok1, c1 = A.t1_monobit(b1)
    ok2, c2 = A.t2_poker(b2)
    v3 = float(R.multimmc(b3))
    v4 = float(R.lz78y(b4))
    log('  AIS 31 T_irn  (%.0f s)' % (time.time() - t0))
    t = {'T1 monobit': {'value': int(c1), 'pass': bool(ok1), 'rule': '%d..%d' % (A.T1_LO, A.T1_HI)},
         'T2 poker': {'value': float(c2), 'pass': bool(ok2), 'rule': '%.2f < t < %.1f' % (A.T2_LO, A.T2_HI)},
         'T3 MultiMMC': {'value': v3, 'pass': v3 >= A.PRED_MIN, 'rule': '>= %.2f' % A.PRED_MIN},
         'T4 LZ78Y': {'value': v4, 'pass': v4 >= A.PRED_MIN, 'rule': '>= %.2f' % A.PRED_MIN}}
    return {'tests': t, 'pass': all(x['pass'] for x in t.values())}


# ------------------------------------------------------------- online tests
def _rct_alarms(b, C):
    """Alarms of the RCT run as in 4.4.1: count resets to 1 after an alarm."""
    d = np.flatnonzero(np.diff(b.astype(np.int16)) != 0)
    runs = np.diff(np.concatenate(([-1], d, [b.size - 1])))
    return int((runs // C).sum())


def _apt_alarms(b, C, W):
    nw = b.size // W
    w = b[:nw * W].reshape(nw, W)
    B = (w == w[:, :1]).sum(axis=1)
    return int((B >= C).sum()), nw


def _ais31_scheme(b, S, rounding='half_even'):
    import ais31_online as O
    m, N = S['m'], S['N']
    nb = b.size // m
    words = None
    alarms = {'ER1a': 0, 'ER1b': 0, 'ER2': 0, 'ER3': 0}
    suites = 0
    tests = 0
    j = 0
    while j + N <= nb:
        h, run, alarm = 15.0, 0, None
        tot = np.zeros(16, dtype=np.int64)
        for i in range(N):
            blk = b[(j + i) * m:(j + i + 1) * m]
            w = (8 * blk[0::4] + 4 * blk[1::4] + 2 * blk[2::4] + blk[3::4]).astype(np.int64)
            f = np.bincount(w, minlength=16)
            tests += 1
            tot += f
            n = m // 4
            c = 16.0 / n * float((f * f).sum()) - n
            if c > S['xa']:
                alarm = 'ER1a'
                break
            run = run + 1 if c > S['xb'] else 0
            if run >= S['k']:
                alarm = 'ER1b'
                break
            h = float(O._round((1 - S['beta']) * h + S['beta'] * c, S['t'], rounding))
            if not (S['u'] <= h <= S['v']):
                alarm = 'ER2'
                break
        if alarm is None:
            nt = N * (m // 4)
            ct = 16.0 / nt * float((tot * tot).sum()) - nt
            if ct > S['xt']:
                alarm = 'ER3'
        if alarm:
            alarms[alarm] += 1
            j += i + 1 if alarm != 'ER3' else N
        else:
            j += N
        suites += 1
    return alarms, suites, tests


def part_online(bits, H, h_source, log, samples=None, w=1):
    import sp90b_health as S
    import ais31_online as O
    t0 = time.time()
    n = int(bits.size)
    p1 = float(bits.mean())
    res = {'bits': n, 'claimed_H': H, 'H_from': h_source, 'p1': p1, 'sample_bits': w}
    if not H > 0:
        # RCT and APT cutoffs are 1 + ceil(20 / H) and a binomial quantile at
        # p = 2^-H: no test exists for a claim of 0.  Give --claim-h, e.g. the
        # H of the working configuration, to see whether the tests catch it.
        res['skipped'] = 'claimed H = %g: no RCT/APT cutoff exists; use --claim-h' % H
        log('  online tests skipped (H = %g)' % H)
        return res
    # SP 800-90B RCT / APT on the samples; H is per sample
    x = bits if w == 1 else samples
    ns = int(x.size)
    W = 1024 if w == 1 else 512
    Crct, Capt = S.rct_cutoff(H), S.apt_cutoff(H, W)
    obs_r = _rct_alarms(x, Crct)
    obs_a, nw = _apt_alarms(x, Capt, W)
    pw = lambda cl: S.apt_window_alarm(cl, Capt, W)
    claim = S.iid_classes(min(H, float(w)), 2 ** w)
    if w == 1:
        meas = [(max(p1, 1 - p1), 1), (min(p1, 1 - p1), 1)]
    else:
        f = np.bincount(x, minlength=2 ** w) / float(ns)
        meas = [(float(p), 1) for p in f if p > 0]
        res['p_max_sample'] = float(f.max())
    res['samples'] = ns
    res['RCT'] = {'cutoff': Crct, 'observed_alarms': obs_r,
                  'expected_iid_measured_p': ns / S.rct_mean_time(meas, Crct),
                  'expected_worst_case_claim': ns / S.rct_mean_time(claim, Crct)}
    res['APT'] = {'cutoff': Capt, 'W': W, 'windows': nw, 'observed_alarms': obs_a,
                  'expected_iid_measured_p': nw * pw(meas),
                  'expected_worst_case_claim': nw * pw(claim)}
    # AIS 31 5.5.2 Scenario I
    Sc = dict(m=1024, N=1024, k=5, beta=1 / 32, t=5, xa=75.0, xb=34.0, u=11.0, v=20.5, xt=150.0)
    al, suites, ntests = _ais31_scheme(bits, Sc)
    c, pr, tail = O.poker_pmf(Sc['m'], p1, c_max=Sc['xa'])
    pa = O.suite_alarm(c, pr, tail, Sc['N'], Sc['k'], Sc['beta'], Sc['t'], Sc['xa'], Sc['xb'], Sc['u'], Sc['v'])
    c5, pr5, t5 = O.poker_pmf(Sc['m'], 0.5, c_max=Sc['xa'])
    p05 = O.suite_alarm(c5, pr5, t5, Sc['N'], Sc['k'], Sc['beta'], Sc['t'], Sc['xa'], Sc['xb'], Sc['u'], Sc['v'])
    # A suite stops at its first ER1/ER2 alarm and the next one starts after
    # the failing basic test, so suites_run counts suites STARTED; on a source
    # that alarms at once it is far larger than bits / (m * N).
    res['AIS31_scenario_I'] = {'suites_run': suites, 'basic_tests_run': ntests,
                               'basic_test_bits': Sc['m'], 'observed_alarms': al,
                               'P_alarm_ER12_per_suite_iid_measured_p': pa,
                               'P_alarm_ER12_per_suite_ideal': p05,
                               'complete_suite_bits': Sc['m'] * Sc['N'],
                               'rounding': 'half_even (AIS 31 par. 1317 does not specify)'}
    log('  online tests  (%.0f s)' % (time.time() - t0))
    return res


# ------------------------------------------------------------------- report
def _md(rep):
    L = []
    a = L.append
    m = rep['meta']
    a('# TRNG test report')
    a('')
    a('| | |')
    a('| --- | --- |')
    for k in ('file', 'sha256', 'bits', 'bit_order', 'date', 'tool'):
        a('| %s | %s |' % (k, m[k]))
    a('')
    if '22' in rep:
        r = rep['22']
        a('## SP 800-22r1a  (ref = NIST STS 2.1.2 bit-exact, fix = exact constants)')
        if 'skipped' in r:
            a('skipped: ' + r['skipped'])
        else:
            a('%d sequence(s) of %d bits, alpha = 0.01.' % (r['sequences'], r['n']))
            a('')
            if r['sequences'] == 1:
                a('Tests with several p-values (sec. 5.7: each one is a test of its own) show how many')
                a('fall below 0.01 against the number expected from a random sequence.')
                a('')
                a('| Test | p-values | min p ref | min p fix | ref | fix | max abs(ref-fix) |')
                a('| --- | --- | --- | --- | --- | --- | --- |')

                def verdict(t, c):
                    if t[c]['pass'] is None:
                        return '%d below 0.01 (exp. %.2g)' % (t[c]['below_alpha'], t['expected_below_alpha'])
                    return 'pass' if t[c]['pass'] else 'FAIL'
                for nm, t in r['tests'].items():
                    if 'skipped' in t:
                        a('| %s | - | - | - | %s | | |' % (nm, t['skipped']))
                        continue
                    a('| %s | %d | %.6f | %.6f | %s | %s | %.1e |%s' % (
                        nm, t['p_values_per_sequence'], t['ref']['min_p'], t['fix']['min_p'],
                        verdict(t, 'ref'), verdict(t, 'fix'),
                        t['max_abs_p_diff'], ' **ref/fix differ**' if t['ref_fix_differ'] else ''))
            else:
                a('Proportion bound (4.2.1) and uniformity P-value_T >= 1e-4 (4.2.2, from 55 sequences).')
                a('Tests with several p-values (sec. 5.7: each is a test of its own) show how many sub-tests')
                a('fall below the proportion bound against the number expected from a good generator.')
                a('')
                a('| Test | seq. used | sub-tests | worst proportion ref | fix | min P_T ref | fix | ref | fix |')
                a('| --- | --- | --- | --- | --- | --- | --- | --- | --- |')

                def verdict(t, c):
                    if t[c]['pass'] is None and 'below_bound' not in t[c]:
                        # random excursions on a run where only one sequence
                        # reached J >= 500: judged per p-value against alpha
                        return '%d below 0.01 (exp. %.2g), 1 sequence' % (
                            t[c]['below_alpha'], t['expected_below_alpha'])
                    if t[c]['pass'] is None:
                        v = '%d below bound (exp. %.2g)' % (t[c]['below_bound'], t['expected_below_bound'])
                        if 'nonuniform' in t[c]:
                            v += ', %d non-uniform' % t[c]['nonuniform']
                        return v
                    return 'pass' if t[c]['pass'] else 'FAIL'
                for nm, t in r['tests'].items():
                    if 'skipped' in t:
                        a('| %s | 0 | | %s | | | | | |' % (nm, t['skipped']))
                        continue
                    pt = lambda c: ('%.1e' % t[c]['min_P_T']) if 'min_P_T' in t[c] else 'n<55'
                    a('| %s | %d | %d | %.4f | %.4f | %s | %s | %s | %s |%s' % (
                        nm, t['used'], t['p_values_per_sequence'], t['ref']['worst_proportion'],
                        t['fix']['worst_proportion'], pt('ref'), pt('fix'), verdict(t, 'ref'), verdict(t, 'fix'),
                        ' **ref/fix differ**' if t['ref_fix_differ'] else ''))
                a('')
                a('Proportion bound for %d sequences: %.4f.  Random excursions (variant) use only the sequences'
                  ' with J >= 500 cycles and the bound for their own count.' % (r['sequences'], r['proportion_bound']))
        a('')
    if '90b' in rep:
        r = rep['90b']
        a('## SP 800-90B non-IID  (ea_non_iid v1.1.8 bit-exact)')
        if 'skipped' in r:
            a('skipped: ' + r['skipped'])
        elif 'sample_bits' in r:
            w = r['sample_bits']
            a('%d samples of %d bits, %d distinct values (ea_non_iid -i -t).' % (r['samples'], w, r['alphabet']))
            a('')
            a('| Estimator | H_original (bit/sample) | H_bitstring (bit/bit) |')
            a('| --- | --- | --- |')
            f = lambda v: '-' if v is None else '%.6f' % v
            for k in r['estimators_bitstring']:
                a('| %s | %s | %s |' % (k, f(r['estimators_original'].get(k)), f(r['estimators_bitstring'][k])))
            a('')
            a('H_original = %.6f (%s); H_bitstring = %.6f (%s), on %d bits.' % (
                r['H_original'], r['binding_original'], r['H_bitstring'], r['binding_bitstring'], r['bitstring_bits']))
            a('')
            a('**H_min = min(H_original, %d x H_bitstring) = %.6f bit/sample** (%.6f bit/bit), set by %s.' % (
                w, r['h_min'], r['h_min_per_bit'], r['binding']))
            a('Collision, Markov and Compression run on binary data only (ea_non_iid), hence - in the H_original column.')
        else:
            a('| Estimator | H (bit/bit) |')
            a('| --- | --- |')
            for k, v in r['estimators'].items():
                a('| %s | %s |' % (k, 'skipped' if v is None else '%.6f' % v))
            a('')
            a('**H_min = %.6f**, set by %s.' % (r['h_min'], r['binding']))
            if r['skipped_estimators']:
                a('Not computed: %s; H_min is then an upper bound.' % ', '.join(r['skipped_estimators']))
        a('')
    if 'iid' in rep:
        r = rep['iid']
        a('## SP 800-90B IID track  (ea_iid v1.1.8 built without FMA: bit-exact; permutation counts identical for the same seed)')
        pf = lambda ok: 'pass' if ok else 'FAIL'
        a('%d samples of %d bit(s), %d distinct values; raw mean %.6f, median %g.' % (
            r['samples'], r['sample_bits'], r['alphabet'], r['raw_mean'], r['median']))
        if 'note' in r:
            a('Note: %s.' % r['note'])
        a('')
        a('| Test | statistic | result |')
        a('| --- | --- | --- |')
        c = r['chi_square']
        for k, nm in (('independence', 'Chi-square independence'), ('goodness_of_fit', 'Chi-square goodness of fit')):
            a('| %s | T = %.4f, df = %d, P = %.4g | %s |' % (nm, c[k]['T'], c[k]['df'], c[k]['p'], pf(c[k]['p'] >= 0.001)))
        L_ = r['LRS']
        a('| Longest repeated substring | W = %s, P_col = %.6g, Pr(X >= 1) = %.4g | %s |' % (
            L_['W'], L_['P_col'], L_['Pr'], pf(L_['pass'])))
        p = r['permutation']
        a('| Permutation tests, 19 statistics | %d shuffles | %s |' % (
            p['shuffles'], pf(p['pass']) + ('' if p['pass'] else ': ' + ', '.join(p['failed']))))
        a('')
        a('Shuffle seed (xoshiro256**, 4 x 64 bit): %s; give it to --seed to repeat the run.' % ','.join(map(str, p['seed'])))
        a('')
        hb = '' if r['H_bitstring'] is None else ', H_bitstring = %.6f' % r['H_bitstring']
        a('MCV estimate: H_original = %.6f%s; assessed **H = %.6f bit/sample**.' % (r['H_original'], hb, r['h_assessed']))
        if r['iid']:
            a('All three tests pass: this sequential dataset shows no evidence against IID (sec. 3.1.2, item 2). '
              'The IID track also needs the submitter\'s IID claim and the restart row and column datasets '
              'to pass (items 1 and 3); only then does this H stand in for the non-IID H_min (sec. 3.1.3, 6.1).')
        else:
            a('Evidence against IID: this H does not apply and the non-IID track is used (sec. 3.1.2).')
        a('')
    if 'restart' in rep:
        r = rep['restart']
        s = r['sanity']
        pf = lambda ok: 'pass' if ok else 'FAIL'
        a('## SP 800-90B restart tests (3.1.4), %s track  (sp80090b_restart.py, ea_restart v1.1.8)' % r['track'])
        a('Row dataset %s: 1000 restarts x 1000 samples of %d bit(s), %d distinct values. '
          'H_I = %.6f (%s).' % (r['file'], r['word_size'], r['alphabet'], r['H_I'], r['H_I_source']))
        a('')
        a('Sanity check (3.1.4.3): largest count of one value in a row %d, in a column %d, X_max = %d.'
          % (s['X_r'], s['X_c'], s['X_max']))
        a('')
        a('| Cutoff rule | alpha per row or column | largest passing count | result |')
        a('| --- | --- | --- | --- |')
        a('| ea_restart: simulation, %d rounds, seed %s | %.4g | %d | %s |' % (
            s['rounds'], ','.join(map(str, s['seed'])), s['alpha_code'], s['cutoff_code'], pf(s['pass_code'])))
        a('| same rule, exact distribution of the maximum | %.4g | %d | %s |' % (
            s['alpha_code'], s['cutoff_exact'], pf(s['pass_exact'])))
        a('| text of 3.1.4.3: Binomial(1000, 2^-H_I) | %.4g | %d | %s |' % (
            s['alpha_text'], s['cutoff_text'], pf(s['pass_text'])))
        a('')
        a('The verdict follows ea_restart (first row). The text rule treats the largest count over all '
          'values as one binomial count, so for a multi-bit source it fails far more often than alpha.')
        a('')
        if 'H_r' in r:
            a('Entropy of the row dataset H_r = %.6f, of the column dataset H_c = %.6f (bit/sample).'
              % (r['H_r'], r['H_c']))
        if 'iid_tests' in r:
            t = r['iid_tests']
            a('IID tests (printed by ea_restart, not part of its verdict): chi-square rows %s, columns %s; '
              'LRS rows %s, columns %s; permutation rows %s, columns %s%s.' % (
                  pf(t['chi_rows']), pf(t['chi_cols']), pf(t['lrs_rows']), pf(t['lrs_cols']),
                  pf(t['perm_rows']), pf(t['perm_cols']),
                  ' (columns as ea_restart runs them: the row data again)' if t['column_perm'] == 'code' else ''))
        if r['pass']:
            a('Restart tests **passed**: H = min(H_r, H_c, H_I) = **%.6f bit/sample**.' % r['H'])
        else:
            a('Restart tests **FAILED** (%s): no entropy estimate is awarded (3.1.4.2).' % r['failed'])
        a('')
    if 'conditioning' in rep:
        r = rep['conditioning']
        a('## SP 800-90B conditioning (3.1.5)  (sp80090b_conditioning.py, ea_conditioning v1.1.8)')
        a('%s conditioning component: n_in = %d, n_out = %d, nw = %d (after nw = min(nw, n_in)), '
          'h_in = %.6f (%s).' % ('Vetted' if r['vetted'] else 'Non-vetted', r['n_in'], r['n_out'], r['nw'],
                                 r['h_in'], r['h_in_source']))
        a('')
        a('Output_Entropy = %s (the %s term decides).' % (r['output_entropy'], r['max_term']))
        if not r['vetted']:
            a("h' = %s (%s); 0.999 n_out = %s; h' n_out = %s." % (
                r['h_prime'], r['h_prime_source'], r['bound_0.999n_out'], r["h'_n_out"]))
        a('**h_out = %s bit per %d-bit output** (%.6f bit/bit).' % (r['h_out'], r['n_out'], r['h_out_per_bit']))
        a('')
    if 'ais31' in rep:
        r = rep['ais31']
        a('## AIS 31 v3.0 T_irn')
        if 'skipped' in r:
            a('skipped: ' + r['skipped'])
        else:
            a('| Test | value | rule | result |')
            a('| --- | --- | --- | --- |')
            for k, t in r['tests'].items():
                v = t['value']
                a('| %s | %s | %s | %s |' % (k, v if isinstance(v, int) else '%.5f' % v, t['rule'],
                                            'pass' if t['pass'] else 'FAIL'))
            a('')
            a('T_irn **%s** (par. 908: one repetition allowed after a failure).' % ('PASSED' if r['pass'] else 'FAILED'))
        a('')
    if 'online' in rep:
        r = rep['online']
        a('## Online tests on this data')
        if 'skipped' in r:
            a('Skipped: %s.  Measured P(1) = %.6f over %d bits.' % (r['skipped'], r['p1'], r['bits']))
            a('')
            r = None
    if 'online' in rep and r is not None:
        if r.get('sample_bits', 1) > 1:
            a('Entropy claim H = %.4f bit/sample (%s) for %d-bit samples; RCT and APT (W = 512) run on %d samples, '
              'most frequent value %.6f; the AIS 31 scheme runs on the %d-bit string, P(1) = %.6f.' % (
                  r['claimed_H'], r['H_from'], r['sample_bits'], r['samples'], r['p_max_sample'], r['bits'], r['p1']))
        else:
            a('Entropy claim H = %.4f bit/bit (%s); measured P(1) = %.6f over %d bits.' % (
                r['claimed_H'], r['H_from'], r['p1'], r['bits']))
        a('')
        a('| Test | cutoff | observed alarms | expected, iid with measured %s | expected, worst case at the claim |'
          % ('frequencies' if r.get('sample_bits', 1) > 1 else 'P(1)'))
        a('| --- | --- | --- | --- | --- |')
        for k in ('RCT', 'APT'):
            t = r[k]
            a('| SP 800-90B %s | %d | %d | %.2e | %.2e |' % (
                k, t['cutoff'], t['observed_alarms'], t['expected_iid_measured_p'], t['expected_worst_case_claim']))
        s = r['AIS31_scenario_I']
        a('')
        if s['suites_run'] == 0:
            a('AIS 31 sec. 5.5.2 Scenario I needs %d bits per online test suite; the file is shorter.' % s['complete_suite_bits'])
        a('AIS 31 sec. 5.5.2 Scenario I: %d online test suite(s) started (a complete suite is %d bits; '
          'a suite stops at its first alarm and the next starts after the failing basic test); '
          '%d poker basic tests of %d bits evaluated; alarms %s.' % (
              s['suites_run'], s['complete_suite_bits'], s.get('basic_tests_run', 0), s.get('basic_test_bits', 0),
              ', '.join('%s %d' % kv for kv in s['observed_alarms'].items())))
        a('P(alarm by ER 1/2 per suite), exact: %.2e for an iid source with the measured P(1), %.2e for an ideal one (rounding %s).' % (
            s['P_alarm_ER12_per_suite_iid_measured_p'], s['P_alarm_ER12_per_suite_ideal'], s['rounding']))
        a('')
    if rep.get('timing'):
        a('Run time (s, wall clock): ' + ', '.join('%s %.1f' % kv for kv in rep['timing'].items()) + '.')
        a('')
    a('---')
    a('Passing these tests is a sanity check, not evidence of entropy (AIS 31 par. 889, 906).')
    a('')
    a('Report of trng-suite %s by %s,  ' % (VERSION, AUTHORS))
    a('%s.  ' % AFFILIATION)
    a(URL)
    return '\n'.join(L) + '\n'


class SuiteError(ValueError):
    """An option set the suite cannot run (shown to the user, not a crash)."""


DEFAULTS = dict(ascii=False, lsb=False, sample_bits=None, parts='22,90b,ais31,online', n=10 ** 6,
                max_seq=1, claim_h=None, skip_tuple=False, iid_max=10 ** 6, seed=None, restart=None,
                restart_iid=False, restart_colperm='columns', h_i=None, cond=None, cond_hin=None,
                cond_hprime=None, cond_file=None, cond_iid=False)


def run_suite(file, log=None, **opt):
    """Run the selected parts on one data file and return the report dict.

    The options are those of the command line (DEFAULTS), by their Python
    names.  log(str) receives progress lines.  rep['timing'] gives the wall
    time of each part in seconds (time.perf_counter); it is the only key
    that differs between two runs of the same input and options.
    """
    a = dict(DEFAULTS)
    unknown = set(opt) - set(a)
    if unknown:
        raise TypeError('unknown option(s): %s' % ', '.join(sorted(unknown)))
    a.update(opt)
    log = log or (lambda s: print(s, file=sys.stderr))
    parts = set(str(a['parts']).split(','))
    seed = [int(x, 0) for x in a['seed'].split(',')] if a['seed'] else None
    timing = {}

    def timed(name, f, *args):
        t0 = time.perf_counter()
        r = f(*args)
        timing[name] = time.perf_counter() - t0
        return r

    t0 = time.perf_counter()
    w = a['sample_bits'] or 1
    samples = None
    if a['sample_bits']:
        samples, bits = load_samples(file, w)
    else:
        bits = load_bits(file, a['ascii'], a['lsb'])
    rep = {'meta': {'file': os.path.basename(file),
                    'sha256': hashlib.sha256(open(file, 'rb').read()).hexdigest(),
                    'bits': int(bits.size),
                    'bit_order': ('one %d-bit sample per byte, MSB first' % w if a['sample_bits'] else
                                  'ascii' if a['ascii'] else ('LSB first' if a['lsb'] else 'MSB first')),
                    'date': time.strftime('%Y-%m-%d %H:%M'),
                    'tool': 'trng-suite %s, Python %s, numpy %s' % (VERSION, platform.python_version(),
                                                                    np.__version__)}}
    timing['load'] = time.perf_counter() - t0
    if '22' in parts:
        rep['22'] = timed('22', part22, bits, a['n'], a['max_seq'], log)
    if '90b' in parts:
        rep['90b'] = timed('90b', part90b, bits, a['skip_tuple'], log, samples, w)
    if 'iid' in parts:
        rep['iid'] = timed('iid', part_iid, bits, log, samples, w, a['iid_max'], seed)
    if 'ais31' in parts:
        rep['ais31'] = timed('ais31', part_ais31, bits, log)
    if 'online' in parts:
        if a['claim_h'] is not None:
            H, src = a['claim_h'], '--claim-h'
        elif '90b' in rep and 'h_min' in rep['90b']:
            H, src = rep['90b']['h_min'], 'SP 800-90B H_min of this file'
        else:
            H, src = float(w), 'default'
        rep['online'] = timed('online', part_online, bits, H, src, log, samples, w)
    H_sample, H_src = None, None
    if a['h_i'] is not None:
        H_sample, H_src = a['h_i'], '--h-i'
    elif a['restart_iid'] and 'iid' in rep:
        H_sample, H_src = rep['iid']['h_assessed'], 'IID track of this file (MCV)'
    elif '90b' in rep and 'h_min' in rep['90b']:
        H_sample, H_src = rep['90b']['h_min'], 'SP 800-90B H_min of this file'
    if a['restart']:
        if H_sample is None:
            raise SuiteError('--restart needs H_I: give --h-i or run the 90b (or iid) part')
        rep['restart'] = timed('restart', part_restart, a['restart'], H_sample, H_src, w, a['restart_iid'],
                               seed, a['restart_colperm'], log)
        if rep['restart'].get('pass'):
            H_sample, H_src = rep['restart']['H'], 'min(H_r, H_c, H_I) of the restart tests'
    if a['cond']:
        if a['cond_hin'] is not None:
            h_in, hsrc = a['cond_hin'], '--cond-hin'
        else:
            if H_sample is None:
                raise SuiteError('--cond needs h_in: give --cond-hin or --h-i, or run the 90b part')
            n_in = int(a['cond'].split(',')[0])
            if n_in % w:
                raise SuiteError('n_in must be a multiple of the sample width (3.1.5)')
            h_in, hsrc = n_in // w * H_sample, '%d samples x %s (%s)' % (n_in // w, H_sample, H_src)
        rep['conditioning'] = timed('conditioning', part_conditioning, a['cond'], h_in, hsrc, a['cond_hprime'],
                                    a['cond_file'], a['cond_iid'], log)
    rep['timing'] = timing
    return rep


def write_report(rep, md_path=None, json_path=None):
    """Markdown text of rep; also written to md_path / json_path when given."""
    md = _md(rep)
    if md_path:
        open(md_path, 'w', encoding='utf-8').write(md)
    if json_path:
        json.dump(rep, open(json_path, 'w'), indent=1, default=float)
    return md


# --------------------------------------------------------------------- command line
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('file')
    ap.add_argument('--ascii', action='store_true')
    ap.add_argument('--lsb', action='store_true')
    ap.add_argument('--sample-bits', type=int, choices=range(1, 9), metavar='W',
                    help='one sample per byte, low W bits (as ea_non_iid reads a file)')
    ap.add_argument('--parts', default=DEFAULTS['parts'])
    ap.add_argument('--n', type=int, default=10 ** 6)
    ap.add_argument('--max-seq', type=int, default=1)
    ap.add_argument('--claim-h', type=float)
    ap.add_argument('--skip-tuple', action='store_true', help='skip t-Tuple/LRS (slow on near-periodic data)')
    ap.add_argument('--iid-max', type=int, default=10 ** 6,
                    help='IID part: first N samples (default 10^6, the SP 800-90B minimum; 0 = whole file)')
    ap.add_argument('--seed', help='IID part: shuffle seed a,b,c,d (4 x 64 bit); default /dev/urandom, reported')
    ap.add_argument('--restart', metavar='ROWFILE',
                    help='SP 800-90B 3.1.4: restart row dataset, 1000 x 1000 samples, one per byte')
    ap.add_argument('--restart-iid', action='store_true', help='restart tests on the IID track')
    ap.add_argument('--restart-colperm', choices=['columns', 'code'], default='columns',
                    help="IID restart: permutation tests on the columns (default) or, as ea_restart does, "
                         "on the rows again")
    ap.add_argument('--h-i', type=float, help='initial entropy estimate H_I for the restart tests')
    ap.add_argument('--cond', metavar='N_IN,N_OUT,NW', help='SP 800-90B 3.1.5: conditioning component sizes')
    ap.add_argument('--cond-hin', type=float, help='entropy entering the conditioning per output (default n_in/W x H)')
    ap.add_argument('--cond-hprime', help="non-vetted conditioning: h' given")
    ap.add_argument('--cond-file', help="non-vetted conditioning: h' from the conditioned data (bit string)")
    ap.add_argument('--cond-iid', action='store_true', help="h' from --cond-file by MCV only (IID track)")
    ap.add_argument('--md')
    ap.add_argument('--json')
    a = vars(ap.parse_args())
    file, md_path, json_path = a.pop('file'), a.pop('md'), a.pop('json')
    try:
        rep = run_suite(file, **a)
    except SuiteError as e:
        ap.error(str(e))
    print(write_report(rep, md_path, json_path))
    return 0

if __name__ == '__main__':
    sys.exit(main())
