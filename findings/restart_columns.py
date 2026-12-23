"""Restart test with dependent columns (paper Sec. 5.1): run the IID track of the
suite's restart port with the permutation test on the actual column dataset
(column_perm='columns'), instead of the row data that ea_restart v1.1.8 uses.

    python findings/colsource.py 0.05 col_0.05.bin
    python findings/restart_columns.py col_0.05.bin      (about 50 min, bz2 dominates)

Result for c = 0.05: results/restart_columns_c005.txt."""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'suite'))
import json
import numpy as np
import sp80090b_restart as S
for f in sys.argv[1:]:
    raw = np.fromfile(f, dtype=np.uint8)
    r = S.assess(raw, 7.9, iid=True, seed=[20261216,1,0,0], rounds=200000, column_perm='columns')
    t = r['iid_tests']
    def fails(p):
        return {k: v for k, v in p.items() if k not in ('counts',)} if isinstance(p, dict) else p
    print('==', f, 'H_r', r['H_r'], 'H_c', r['H_c'], 'pass', r['pass'])
    print(' chi rows', t['chi_square']['rows']['pass'], 'cols', t['chi_square']['cols']['pass'])
    print(' LRS rows', t['LRS']['rows']['pass'], 'cols', t['LRS']['cols']['pass'])
    for part in ('rows','cols'):
        p = t['permutation'][part]
        print(' perm', part, json.dumps(p, default=str)[:1500])
    sys.stdout.flush()
