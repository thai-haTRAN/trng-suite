#!/usr/bin/env python3
"""raw_crosscheck.py - sp80090b_ref against NIST ea_non_iid on the raw board captures.

    python raw_crosscheck.py DATA_DIR          about 5 min on 2 cores

DATA_DIR is Data/ of the project: the twelve raw_B*.bin captures (oRaw,
1 040 000 bits, MSB first) and nist90b_out/<name>.whole.txt, the console
output of ea_non_iid v1.1.8 run on the UEC server on the byte-per-bit .nist
version of the same capture.

For each capture: (1) the SHA-256 that ea_non_iid printed must equal the
SHA-256 of the unpacked bits, so both tools read the same data; (2) each of
the ten estimates of sp80090b_ref.assess on all 1 040 000 bits is compared
with the probability ea_non_iid prints in its "Literal" line at 17
significant digits, converted to bits (-log2 p; the Markov line is
-log2(p_max)/128; for the predictors max(P_global', P_local)).  The
relative difference is reported; |delta H| <= 1e-12 or H within 1e-12 of 0
counts as a match.

These captures are the first real data on which the ref branch is checked
against the C tool: the earlier check (verify_ref.py) used ten synthetic
and reference sets.

RESULT OF 2026-11-16 (raw FPGA captures, not included in this repository)

* All twelve SHA-256 equal; all 120 estimates match, largest relative
  difference 1.1e-13.
* Found and fixed on the way: ais31_v3.t4_lz78y started its context window
  at 0 instead of s_0 .. s_14 (one prediction in 10^6 changed on 3 of 12
  captures, relative 1e-5 in LZ78Y); suffix_est t-Tuple/LRS were O(n * t)
  and did not finish on these captures (now one pass over the LCP
  intervals, 1 to 3 s).
"""
import hashlib
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

NAMES = ['MCV (6.3.1)', 'Collision (6.3.2)', 'Markov (6.3.3)', 'Compression (6.3.4)', 't-Tuple (6.3.5)',
         'LRS (6.3.6)', 'MultiMCW (6.3.7)', 'Lag (6.3.8)', 'MultiMMC (6.3.9)', 'LZ78Y (6.3.10)']
FLOAT = r'([-+0-9.eE]+)'


def _h(p):
    return -math.log2(p) if p > 0 else float('inf')


def parse_ea(text, tag='Literal'):
    """Estimates in bits from the 'Literal' lines (tag = 'Bitstring': the bitstring
    assessment of multi-bit data), plus the printed 6-decimal values."""
    lit = {}
    m = re.search(r'%s MCV' % tag + r' Estimate:.*p_u = ' + FLOAT, text)
    lit['MCV (6.3.1)'] = _h(min(1.0, float(m.group(1))))
    m = re.search(r'%s Collision' % tag + r' Estimate:.*?, p = ' + FLOAT, text)
    lit['Collision (6.3.2)'] = _h(float(m.group(1)))
    m = re.search(r'%s Markov' % tag + r' Estimate:.*p_max = ' + FLOAT, text)
    lit['Markov (6.3.3)'] = min(1.0, _h(float(m.group(1))) / 128)
    m = re.search(r'%s Compression' % tag + r' Estimate:.*?, p = ' + FLOAT, text)
    lit['Compression (6.3.4)'] = _h(float(m.group(1))) / 6 if m else None   # b = 6 bits per block
    m = re.search(r'%s t-Tuple' % tag + r' Estimate:.*p_u = ' + FLOAT, text)
    lit['t-Tuple (6.3.5)'] = _h(min(1.0, float(m.group(1))))
    m = re.search(r'%s LRS' % tag + r' Estimate:.*p_u = ' + FLOAT, text)
    lit['LRS (6.3.6)'] = _h(min(1.0, float(m.group(1))))
    for key, tg in [('MultiMCW (6.3.7)', 'MultiMCW'), ('Lag (6.3.8)', 'Lag'),
                     ('MultiMMC (6.3.9)', 'MultiMMC'), ('LZ78Y (6.3.10)', 'LZ78Y')]:
        line = re.search(r'%s %s Prediction Estimate:(.*)' % (tag, tg), text).group(1)
        pg = float(re.search(r"Pglobal' = " + FLOAT, line).group(1))
        pl = re.search(r'Plocal = ' + FLOAT, line)
        p = max(pg, float(pl.group(1))) if pl else pg
        p = max(p, 0.5)          # predictionEstimate: curMax starts at 1/k, k = 2
        lit[key] = _h(min(1.0, p))
    printed = [float(v) for v in re.findall(r'Estimate = ' + FLOAT + r' / 1 bit', text)]
    sha = re.search(r'SHA-256 hash ([0-9a-f]+)', text).group(1)
    return lit, printed, sha


def one(path):
    import sp80090b_ref as R
    name = os.path.basename(path)[:-4]
    b = np.unpackbits(np.fromfile(path, dtype=np.uint8))
    text = open(os.path.join(os.path.dirname(path), 'nist90b_out', name + '.whole.txt')).read()
    lit, printed, sha = parse_ea(text)
    same = hashlib.sha256(b.tobytes()).hexdigest() == sha
    r = R.assess(b)
    rows = []
    for k, pr in zip(NAMES, printed):
        ours, ref = r[k], lit[k]
        if ours is None or ref is None:
            rows.append((k, ours, ref, pr, None))
            continue
        ours = float(ours)
        d = abs(ours - ref) / max(abs(ref), 1e-300)
        ok = abs(ours - ref) <= 1e-12 * max(1.0, abs(ref))
        rows.append((k, ours, ref, pr, (d, ok, round(ours, 6) == round(pr, 6) or abs(ours - pr) < 6e-7)))
    return name, same, float(b.mean()), rows


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    import glob
    from multiprocessing import Pool
    files = [f for f in sorted(glob.glob(os.path.join(sys.argv[1], 'raw_B*.bin')))
             if os.path.exists(os.path.join(sys.argv[1], 'nist90b_out', os.path.basename(f)[:-4] + '.whole.txt'))]
    with Pool() as p:
        res = p.map(one, files)
    allok = True
    worst = 0.0
    for name, same, p1, rows in res:
        print('%s   P(1) = %.4f   SHA-256 equal to ea_non_iid input: %s' % (name, p1, same))
        allok &= same
        for k, ours, ref, pr, v in rows:
            if v is None:
                print('   %-20s ours %s   ea %s' % (k, ours, ref))
                continue
            d, ok, ok6 = v
            worst = max(worst, d if ref else 0.0)
            allok &= ok and ok6
            print('   %-20s ours %.15f   ea %.15f   rel %.1e   %s' % (k, ours, ref, d, 'ok' if ok and ok6 else 'DIFFERS'))
        hmin = min(x[1] for x in rows if x[1] is not None)
        print('   H_min %.6f\n' % hmin)
    print('RESULT: %s (largest relative difference %.1e)' % ('all estimates match ea_non_iid' if allok else 'a difference',
                                                             worst))
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
