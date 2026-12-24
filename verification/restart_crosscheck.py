#!/usr/bin/env python3
"""Restart test against ea_restart v1.1.8 (Table 3).

    python verification/restart_crosscheck.py ROWS verification/restart_jobs.txt \
        verification/nist_outputs/ea_restart verification/nist_outputs/ea_restart_nofma \
        --seed 20261121,1,2,3 [--json OUT]

The NIST package contains no restart data. ROWS is a folder with one
1000 x 1000 matrix per sample file, formed from its first 10^6 samples:

    mkdir rows; for f in data/nist_90b/*.bin; do head -c 1000000 $f > rows/$(basename $f); done

restart_jobs.txt lists "<name> <bits per sample> <n|i> <H_I>". H_I is the
assessed min-entropy of the file on the chosen track. The two output folders
hold <name>.<n|i>.txt from ea_restart with ea_seed.patch applied, run as

    EA_SEED=20261121,1,2,3 OMP_NUM_THREADS=1 ea_restart -<n|i> -v -v rows/<name>.bin W H_I

and from the same source built with -ffp-contract=off (IID mode only).

Compared are alpha, the simulated cutoff X_cutoff, X_max, every row and column
estimate, and in IID mode the chi-square statistics, degrees of freedom and
p-values, the LRS quantities, both permutation count tables, the IID
verdicts, and the final verdict and min(H_r, H_c, H_I). A floating-point
value that is not identical is compared again with the -ffp-contract=off
build, as in iid_crosscheck.py.

Expected: 14 cases and 356 values. The 136 non-IID estimates agree within
1e-12, 204 other values are identical to ea_restart, and 16 are identical to
the -ffp-contract=off build (results/restart_crosscheck.txt).
"""
import argparse
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(HERE, '..', 'suite'), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import sp80090b_iid as I        # noqa: E402
import sp80090b_restart as S    # noqa: E402

F = r'([-+0-9.eE]+|inf|nan)'
TOL = 1e-12
LABEL = {'Most Common Value': 'MCV (6.3.1)', 'Collision': 'Collision (6.3.2)',
         'Markov': 'Markov (6.3.3)', 'Compression': 'Compression (6.3.4)',
         't-Tuple': 't-Tuple (6.3.5)', 'LRS': 'LRS (6.3.6)',
         'MultiMCW Prediction': 'MultiMCW (6.3.7)', 'Lag Prediction': 'Lag (6.3.8)',
         'MultiMMC Prediction': 'MultiMMC (6.3.9)', 'LZ78Y Prediction': 'LZ78Y (6.3.10)'}


def parse(text):
    r = {'alpha': None, 'cutoff': None, 'X_max': None}
    m = re.search(r'ALPHA: ' + F + r', X_cutoff: (\d+)', text)
    if m:
        r['alpha'], r['cutoff'] = m.group(1), int(m.group(2))
    m = re.search(r'X_max: (\d+)', text)
    r['X_max'] = int(m.group(1)) if m else None
    seen = {}
    for lab, v in re.findall(r'^Literal (.+?) Estimate: min entropy = ' + F, text, re.M):
        k = LABEL[lab]
        seen.setdefault(k, []).append(v)
    r['est'] = seen
    T = re.findall(r'Chi square (independence|goodness of fit): T = ' + F, text)
    df = re.findall(r'Chi square (?:independence|goodness of fit): df = (-?\d+)', text)
    pv = re.findall(r'Chi square (?:independence|goodness of fit): P-value = ' + F, text)
    r['chi'] = [(a[0], a[1], b, c) for a, b, c in zip(T, df, pv)]
    r['chi_verdict'] = re.findall(r'Chi square tests: (\w+)', text)
    r['lrs'] = list(zip(re.findall(r'Longest Repeated Substring results: P_col = ' + F, text),
                        re.findall(r'Longest Repeated Substring results: W = (\d+)', text),
                        re.findall(r'Longest Repeated Substring results: Pr\(X >= 1\) = ' + F, text)))
    r['lrs_verdict'] = re.findall(r'Length of longest repeated substring test: (\w+)', text)
    tables = re.split(r'statistic\s+C\[i\]\[0\]', text)[1:]
    r['counts'] = [{m[0]: [int(m[1]), int(m[2]), int(m[3])]
                    for m in re.findall(r'^\s*(\S+?)\*?\s+(\d+)\s+(\d+)\s+(\d+)\s*$', t, re.M) if m[0] in I.TEST_NAMES}
                   for t in tables]
    r['perm_verdict'] = re.findall(r'IID permutation tests: (\w+)', text)
    r['failed_sanity'] = 'Restart Sanity Check Failed' in text
    r['failed_validation'] = 'Validation Testing Failed' in text
    r['passed'] = 'Validation Test Passed' in text
    m = re.search(r'min\(H_r, H_c, H_I\): ' + F, text)
    r['H'] = m.group(1) if m else None
    return r


def same_float(ours, ref):
    if ref is None or ours is None:
        return ours is None and ref is None, 0.0
    if isinstance(ours, np.longdouble):
        refv = np.longdouble(ref)
        return bool(ours == refv), abs(float((ours - refv) / refv)) if refv != 0 else 0.0
    refv = float(ref)
    return float(ours) == refv, abs(float(ours) - refv) / abs(refv) if refv != 0 else abs(float(ours))


def compare(r, e):
    rows = []
    add = lambda name, ours, ref: rows.append((name,) + same_float(ours, ref))
    s = r['sanity']
    rows.append(('alpha', repr(s['alpha_code']) == e['alpha'] or float(e['alpha']) == s['alpha_code'], 0.0))
    rows.append(('X_cutoff (simulated)', s['cutoff_code'] == e['cutoff'], 0.0))
    rows.append(('X_max', s['X_max'] == e['X_max'], 0.0))
    if 'rows' in r:
        for k in r['rows']:
            if r['rows'][k] is None:
                continue
            ref = e['est'].get(k, [None, None])
            for part, v, rv in (('rows', r['rows'][k], ref[0]), ('cols', r['cols'][k], ref[1] if len(ref) > 1 else None)):
                same, d = same_float(v, rv)
                if r['track'] == 'non-IID':
                    # the non-IID estimators match ea_non_iid to 1e-12, not bit for bit (see nist_bin_crosscheck.py)
                    rows.append(('%s %s' % (part, k), same or d <= TOL, d, 'tol'))
                else:
                    rows.append(('%s %s' % (part, k), same, d))
    if 'iid_tests' in r:
        t = r['iid_tests']
        exp = []
        for part in ('rows', 'cols'):
            c = t['chi_square'][part]
            exp += [(part, 'independence', c['independence']), (part, 'goodness of fit', c['goodness_of_fit'])]
        for (part, nm, c), got in zip(exp, e['chi']):
            add('%s chi-square %s T' % (part, nm), c['T'], got[1])
            rows.append(('%s chi-square %s df' % (part, nm), int(got[2]) == c['df'], 0.0))
            add('%s chi-square %s P' % (part, nm), c['p'], got[3])
        for part, got in zip(('rows', 'cols'), e['lrs']):
            L = t['LRS'][part]
            add('%s LRS P_col' % part, L['P_col'], got[0])
            rows.append(('%s LRS W' % part, L['W'] == int(got[1]), 0.0))
            add('%s LRS Pr(X>=1)' % part, L['Pr'], got[2])
        for part, got in zip(('rows', 'cols'), e['counts']):
            rows.append(('%s permutation counts (19)' % part, t['permutation'][part]['counts'] == got, 0.0))
        rows.append(('chi-square verdict', (e['chi_verdict'] == ['Passed']) == t['chi_square']['pass'], 0.0))
        rows.append(('LRS verdict', (e['lrs_verdict'] == ['Passed']) == t['LRS']['pass'], 0.0))
        rows.append(('permutation verdict', (e['perm_verdict'] == ['Passed']) == t['permutation']['pass'], 0.0))
    rows.append(('final verdict', r['pass'] == e['passed'], 0.0))
    if r['pass']:
        rows.append(('min(H_r, H_c, H_I), %f', '%f' % r['H'] == e['H'], 0.0))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('data_dir')
    ap.add_argument('jobs')
    ap.add_argument('c_dir')
    ap.add_argument('nofma_dir')
    ap.add_argument('--seed', default='20261121,1,2,3')
    ap.add_argument('--json')
    a = ap.parse_args()
    seed = [int(x, 0) for x in a.seed.split(',')]
    n = n_same = n_fma = n_tol = 0
    worst = worst_tol = 0.0
    ok_all = True
    rep = {}
    for line in open(a.jobs):
        name, w, mode, h = line.split()
        raw = np.fromfile(os.path.join(a.data_dir, name + '.bin'), dtype=np.uint8)
        r = S.assess(raw, float(h), int(w), mode == 'i', seed)
        e = parse(open(os.path.join(a.c_dir, '%s.%s.txt' % (name, mode))).read())
        rows = compare(r, e)
        en = None
        if mode == 'i' and os.path.exists(os.path.join(a.nofma_dir, '%s.%s.txt' % (name, mode))):
            en = {x[0]: (x[1], x[2]) for x in compare(r, parse(open(os.path.join(a.nofma_dir, '%s.%s.txt' % (name, mode))).read()))}
        diffs = []
        for row in rows:
            k, same, d = row[:3]
            n += 1
            if len(row) > 3:
                n_tol += 1
                worst_tol = max(worst_tol, d)
                if same:
                    continue
            elif same:
                n_same += 1
                continue
            worst = max(worst, d)
            if en and en.get(k, (False,))[0]:
                n_fma += 1
                diffs.append('%s (rel %.1e; identical to -ffp-contract=off)' % (k, d))
            else:
                ok_all = False
                diffs.append('%s (rel %.1e; DIFFERS)' % (k, d))
        s = r['sanity']
        print('%s  %s  W=%s H_I=%s   X_max %d, X_cutoff %d (exact %d, text %d)  %s%s' % (
            name, 'IID' if mode == 'i' else 'non-IID', w, h, s['X_max'], s['cutoff_code'], s['cutoff_exact'],
            s['cutoff_text'], 'PASS H = %.6f' % r['H'] if r['pass'] else 'FAIL (%s)' % r['failed'],
            '' if 'H_r' not in r else ', H_r %.6f, H_c %.6f' % (r['H_r'], r['H_c'])))
        print('   %d values: %d match%s' % (len(rows), len(rows) - len(diffs), '' if not diffs else '; ' + '; '.join(diffs)))
        rep['%s.%s' % (name, mode)] = {
            'word_size': int(w), 'track': 'IID' if mode == 'i' else 'non-IID', 'H_I': float(h),
            'X_r': s['X_r'], 'X_c': s['X_c'], 'X_max': s['X_max'], 'cutoff_code': s['cutoff_code'],
            'cutoff_exact': s['cutoff_exact'], 'cutoff_text': s['cutoff_text'],
            'P_binom_ge_Xmax': s['P_binom_ge_Xmax'], 'pass': r['pass'], 'H_r': r.get('H_r'), 'H_c': r.get('H_c'),
            'H': r.get('H'), 'failed': r.get('failed'), 'values': len(rows), 'differences': diffs}
        if 'iid_tests' in r:
            t = r['iid_tests']
            rep['%s.%s' % (name, mode)]['iid_tests'] = {
                'chi_rows': t['chi_square']['rows']['pass'], 'chi_cols': t['chi_square']['cols']['pass'],
                'lrs_rows': t['LRS']['rows']['pass'], 'lrs_cols': t['LRS']['cols']['pass'],
                'perm_rows': t['permutation']['rows']['pass']}
    print('\nRESULT: %d values. %d non-IID estimates (rows and columns) within %.0e of ea_restart, largest relative '
          'difference %.1e. Of the other %d values %d identical to ea_restart, %d identical to the '
          '-ffp-contract=off build only (largest relative difference %.1e)%s'
          % (n, n_tol, TOL, worst_tol, n - n_tol, n_same, n_fma, worst, '' if ok_all else '; SOME DIFFER'))
    if a.json:
        json.dump(rep, open(a.json, 'w'), indent=1, default=float)
    return 0 if ok_all else 1


if __name__ == '__main__':
    sys.exit(main())
