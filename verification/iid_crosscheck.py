#!/usr/bin/env python3
"""IID track against ea_iid v1.1.8 on the NIST sample files (Table 3).

    python verification/iid_crosscheck.py data/nist_90b \
        verification/nist_outputs/ea_iid verification/nist_outputs/ea_iid_nofma \
        verification/nist_outputs/ea_iid_seed --seed 20261119,1,2,3 [--only NAMES] [--json OUT]

The three folders hold the output of ea_iid -i -t -v -v bin/<name>.bin from
  ea_iid        the unmodified tool, built with the shipped Makefile,
  ea_iid_nofma  the same source built with -ffp-contract=off added to CXXFLAGS,
  ea_iid_seed   the tool with ea_seed.patch applied, run as
                EA_SEED=20261119,1,2,3 OMP_NUM_THREADS=1.

Part A compares every deterministic value with the unmodified tool. These are
the mean, median, MCV estimates, assessed entropy, the statistic, degrees of
freedom, and p-value of both chi-square tests, the LRS quantities, the 19
unpermuted statistics, and every verdict. A value that is not identical is
compared again with the -ffp-contract=off build. The shipped Makefile uses
-march=native, so GCC fuses a*b + c into one FMA instruction where the CPU
has one, and the rounding of a few statistics changes.

Part B compares the permutation tests. ea_iid normally seeds xoshiro256**
from /dev/urandom and shares the shuffles among OpenMP threads, so two runs
differ. With one thread and a fixed seed, the counters C[i][0..2] of all 19
statistics and the verdict must be identical.

The full run repeats 10,000 shuffles on 11 files and takes several hours on
one core. Use --only to check a few files, for example
--only truerand_1bit,truerand_8bit,normal.

Expected: all 431 deterministic values agree (406 identical to the
unmodified build, the other 25 identical to the -ffp-contract=off build), and
all counters and verdicts are identical (results/iid_crosscheck.txt).
"""
import argparse
import json
import os
import pickle
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(HERE, '..', 'suite'), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import sp80090b_iid as I  # noqa: E402

F = r'([-+0-9.eE]+|inf|nan)'


def parse(text):
    g = lambda pat: (lambda m: m.group(1) if m else None)(re.search(pat, text))
    r = {'raw_mean': g(r'Raw Mean = ' + F), 'median': g(r'Median = ' + F),
         'H_original': g(r'H_original = ' + F), 'H_bitstring': g(r'H_bitstring = ' + F),
         'h_assessed': g(r'Assessed min entropy: ' + F)}
    for lab, key in (('Literal', 'MCV_original'), ('Bitstring', 'MCV_bitstring')):
        m = g(lab + r' Most Common Value Estimate: Mode count = (\d+)')
        if m:
            r[key] = {'mode': m, 'p_hat': g(lab + r' Most Common Value Estimate: p-hat = ' + F),
                      'p_u': g(lab + r' Most Common Value Estimate: p_u = ' + F)}
    for lab, key in (('independence', 'independence'), ('goodness of fit', 'goodness_of_fit')):
        r[key] = {'T': g('Chi square %s: T = ' % lab + F), 'df': g('Chi square %s: df = (-?\\d+)' % lab),
                  'p': g('Chi square %s: P-value = ' % lab + F)}
    r['chi_pass'] = g(r'Chi square tests: (\w+)')
    r['LRS'] = {'P_col': g(r'Longest Repeated Substring(?: results)?: P_col = ' + F),
                'W': g(r'Longest Repeated Substring results: W = (\d+)'),
                'Pr': g(r'Longest Repeated Substring(?: results)?: Pr\(X >= 1\) = ' + F)}
    r['LRS_pass'] = g(r'Length of longest repeated substring test: (\w+)')
    r['unpermuted'] = dict(re.findall(r'Unpermuted result (\S+) = ' + F, text))
    r['counts'] = {m[0]: [int(m[1]), int(m[2]), int(m[3])]
                   for m in re.findall(r'^\s*(\S+?)\*?\s+(\d+)\s+(\d+)\s+(\d+)\s*$', text, re.M)
                   if m[0] in I.TEST_NAMES}
    r['perm_pass'] = g(r'IID permutation tests: (\w+)')
    return r


def _cmp_float(ours, ref):
    """(identical, relative difference); ref is the printed string."""
    if ref is None:
        return ours is None, 0.0
    if isinstance(ours, np.longdouble):
        refv = np.longdouble(ref)
        same = ours == refv
        d = abs(float((ours - refv) / refv)) if refv != 0 else abs(float(ours))
        return bool(same), d
    refv = float(ref)
    same = float(ours) == refv
    d = abs(float(ours) - refv) / abs(refv) if refv != 0 else abs(float(ours))
    return same, d


def deterministic(r, e):
    """List of (name, identical, rel diff) for every deterministic value."""
    out = []
    add = lambda n, ours, ref: out.append((n,) + _cmp_float(ours, ref))
    add('raw mean', r['raw_mean'], e['raw_mean'])
    add('median', r['median'], e['median'])
    for key in ('MCV_original', 'MCV_bitstring'):
        if key in r:
            out.append((key + ' mode', int(e[key]['mode']) == r[key]['mode'], 0.0))
            add(key + ' p_hat', r[key]['p_hat'], e[key]['p_hat'])
            add(key + ' p_u', r[key]['p_u'], e[key]['p_u'])
    add('H_original', r['MCV_original']['H'], e['H_original'])
    if 'MCV_bitstring' in r:
        add('H_bitstring', r['MCV_bitstring']['H'], e['H_bitstring'])
    add('assessed entropy', r['h_assessed'], e['h_assessed'])
    for key in ('independence', 'goodness_of_fit'):
        c = r['chi_square'][key]
        add('chi-square %s T' % key, c['T'], e[key]['T'])
        out.append(('chi-square %s df' % key, int(e[key]['df']) == c['df'], 0.0))
        add('chi-square %s P' % key, c['p'], e[key]['p'])
    out.append(('chi-square verdict', (e['chi_pass'] == 'Passed') == r['chi_square']['pass'], 0.0))
    L = r['LRS']
    add('LRS P_col', L['P_col'], e['LRS']['P_col'])
    if L['W'] is not None:
        out.append(('LRS W', int(e['LRS']['W']) == L['W'], 0.0))
    add('LRS Pr(X>=1)', L['Pr'], e['LRS']['Pr'])
    out.append(('LRS verdict', (e['LRS_pass'] == 'Passed') == L['pass'], 0.0))
    for n in I.TEST_NAMES:
        add('statistic ' + n, r['permutation']['unpermuted'][n], e['unpermuted'][n])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('bin_dir')
    ap.add_argument('orig_dir')
    ap.add_argument('nofma_dir')
    ap.add_argument('seeded_dir')
    ap.add_argument('--seed', default='20261119,1,2,3')
    ap.add_argument('--json')
    ap.add_argument('--cache', help='directory: keep each file\'s sp80090b_iid result (pickle) and reuse it')
    ap.add_argument('--only', help='comma-separated sample names')
    ap.add_argument('--assess-only', action='store_true',
                    help='only run sp80090b_iid and fill --cache (the C outputs are not read)')
    a = ap.parse_args()
    seed = [int(x, 0) for x in a.seed.split(',')]
    names = sorted(f[:-4] for f in os.listdir(a.bin_dir) if f.endswith('.bin'))
    nA = nA_same = nA_fma = 0
    worst = 0.0
    okB = True
    report = {}
    if a.only:
        names = [n for n in names if n in a.only.split(',')]
    for n in names:
        r = None
        cf = os.path.join(a.cache, n + '.pkl') if a.cache else None
        if cf and os.path.exists(cf):
            with open(cf, 'rb') as fh:
                r = pickle.load(fh)
            if r.get('_seed') != seed:
                r = None
        if r is None:
            raw = np.fromfile(os.path.join(a.bin_dir, n + '.bin'), dtype=np.uint8)
            r = I.assess(raw, seed=seed)
            r['_seed'] = seed
            if cf:
                os.makedirs(a.cache, exist_ok=True)
                with open(cf, 'wb') as fh:
                    pickle.dump(r, fh)
        if a.assess_only:
            print('%s assessed, %d shuffles' % (n, r['permutation']['shuffles']))
            continue
        eo = parse(open(os.path.join(a.orig_dir, n + '.txt')).read())
        en = parse(open(os.path.join(a.nofma_dir, n + '.txt')).read())
        es = parse(open(os.path.join(a.seeded_dir, n + '.txt')).read())
        print('%s   %d-bit samples, %d symbols, %d samples; %d shuffles' % (
            n, r['word_size'], r['alphabet'], r['samples'], r['permutation']['shuffles']))
        rows_o = deterministic(r, eo)
        rows_n = {k: (s, d) for k, s, d in deterministic(r, en)}
        diffs = []
        for k, same, d in rows_o:
            nA += 1
            if same:
                nA_same += 1
                continue
            worst = max(worst, d)
            if rows_n[k][0]:
                nA_fma += 1
                diffs.append('%s (rel %.1e; identical to the -ffp-contract=off build)' % (k, d))
            else:
                diffs.append('%s (rel %.1e; DIFFERS from both builds)' % (k, d))
        print('   A  %d deterministic values: %d identical to ea_iid%s' % (
            len(rows_o), len(rows_o) - len(diffs), '' if not diffs else ', ' + '; '.join(diffs)))
        cnt = r['permutation']['counts']
        same_c = cnt == es['counts'] and len(es['counts']) == 19
        same_v = (es['perm_pass'] == 'Passed') == r['permutation']['pass']
        okB &= same_c and same_v
        print('   B  seeded permutation counts, 19 statistics: %s; verdict %s (%s)' % (
            'identical' if same_c else 'DIFFER', 'identical' if same_v else 'DIFFERS',
            'pass' if r['permutation']['pass'] else 'fail'))
        if not same_c:
            for k in I.TEST_NAMES:
                if cnt.get(k) != es['counts'].get(k):
                    print('      %-22s ours %s  ea_iid %s' % (k, cnt.get(k), es['counts'].get(k)))
        print('   IID: %s   assessed min-entropy %.6f bit/sample' % ('yes' if r['iid'] else 'no', r['h_assessed']))
        print()
        report[n] = {'iid': r['iid'], 'h_assessed': r['h_assessed'], 'shuffles': r['permutation']['shuffles'],
                     'chi_pass': r['chi_square']['pass'], 'LRS_pass': r['LRS']['pass'],
                     'perm_pass': r['permutation']['pass'], 'A_differences': diffs,
                     'B_counts_identical': same_c}
    if a.assess_only:
        return 0
    fully = nA_same + nA_fma == nA
    print('RESULT A: %d deterministic values; %d identical to the unmodified ea_iid, %d identical to the '
          '-ffp-contract=off build only (largest relative difference to the unmodified build %.1e)%s'
          % (nA, nA_same, nA_fma, worst, '' if fully else '; SOME DIFFER FROM BOTH'))
    print('RESULT B: seeded permutation counts and verdicts %s on all %d files'
          % ('identical' if okB else 'NOT identical', len(names)))
    if a.json:
        json.dump(report, open(a.json, 'w'), indent=1)
    return 0 if (fully and okB) else 1


if __name__ == '__main__':
    sys.exit(main())
