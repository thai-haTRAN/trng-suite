#!/usr/bin/env python3
"""Agreement of other SP 800-22 implementations with STS 2.1.2 (Sec. 4.2).

    python verification/ports/cmp_ports22.py [stsv3 dj nistrng stevenang]

outputs/acc_<port>_<set>.json holds the p-values that each implementation
returned on the five STS sample files, written by run_port22.py (Python ports)
or from the result files of STS 3. The STS 2.1.2 values are read from
verification/ref_vectors.json. A test counts as agreeing when every eligible
p-value on the five files is within 1e-6 of STS 2.1.2. The random excursion
tests are skipped on a file where STS finds too few cycles.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
T = ['Frequency', 'BlockFrequency', 'Runs', 'LongestRun', 'Rank', 'FFT', 'NonOverlappingTemplate',
     'OverlappingTemplate', 'Universal', 'LinearComplexity', 'Serial', 'ApproximateEntropy',
     'CumulativeSums', 'RandomExcursions', 'RandomExcursionsVariant']
FILES = ['pi', 'e', 'sqrt2', 'sqrt3', 'sha1']
REF = json.load(open(os.path.join(HERE, '..', 'ref_vectors.json')))['sp80022']


def main(ports):
    out = {}
    for port in ports:
        tot = dict(sts=0, within1e6=0, within1e15=0)
        per = {}
        for t in T:
            row = dict(n_sts=0, n_port=0, maxd=0.0, ok6=0, ok15=0, note=set())
            for d in FILES:
                fn = os.path.join(HERE, 'outputs', 'acc_%s_%s.json' % (port, d))
                if not os.path.exists(fn):
                    row['note'].add('no run')
                    continue
                r = json.load(open(fn))['tests'].get(t)
                s = [float(x) for x in REF[d][t]]
                if t.startswith('RandomExcursions') and all(x == 0.0 for x in s):
                    row['note'].add('%s not eligible in STS' % d)
                    continue
                row['n_sts'] += len(s)
                p = r['p'][0] if r else None
                if r and r['err']:
                    row['note'].add('error')
                if p is None:
                    continue
                row['n_port'] += len(p)
                k = len(s)
                if len(p) != len(s):
                    row['note'].add('count %d vs %d' % (len(p), len(s)))
                    k = min(len(p), len(s))      # leading values only
                if k:
                    dd = np.abs(np.array(p[:k], dtype=float) - np.array(s[:k]))
                    dd = np.where(np.isnan(dd), 1.0, dd)
                    row['maxd'] = max(row['maxd'], float(dd.max()))
                    row['ok6'] += int((dd <= 1e-6).sum())
                    row['ok15'] += int((dd <= 1e-15).sum())
            row['agrees'] = row['n_sts'] > 0 and row['ok6'] == row['n_sts']
            row['note'] = '; '.join(sorted(row['note']))
            per[t] = row
            tot['sts'] += row['n_sts']
            tot['within1e6'] += row['ok6']
            tot['within1e15'] += row['ok15']
        n_ok = sum(r['agrees'] for r in per.values())
        out[port] = dict(total=tot, tests_agreeing=n_ok, tests=per)
        print('== %s: %d of 15 tests agree  %s' % (port, n_ok, tot))
        for t, r in per.items():
            print('  %-24s sts %4d port %4d  <=1e-6 %4d  <=1e-15 %4d  max %.1e  %s'
                  % (t, r['n_sts'], r['n_port'], r['ok6'], r['ok15'], r['maxd'], r['note']))
    return out


if __name__ == '__main__':
    main(sys.argv[1:] or ['stsv3', 'dj', 'nistrng', 'stevenang'])
