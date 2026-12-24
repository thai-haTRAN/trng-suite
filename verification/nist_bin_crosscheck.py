#!/usr/bin/env python3
"""Reference layer against ea_non_iid on the NIST sample files (Table 3).

    python verification/nist_bin_crosscheck.py data/nist_90b verification/nist_outputs/ea_non_iid

The second folder holds the output of

    ea_non_iid -i -t -v bin/<name>.bin

for the eleven sample files of SP800-90B_EntropyAssessment v1.1.8 (commit
68ed165). Five files are binary, and all ten estimates are compared from the
'Literal' lines. Six files hold 4- or 8-bit symbols. For these, H_original
(the seven estimators on symbols, 'Literal' lines) and H_bitstring (the ten
binary estimators, 'Bitstring' lines) are compared. With -t, ea_non_iid keeps
the first 10^6 bits of the bit string, most significant bit of each symbol
first. The reported min(H_original, W x H_bitstring) is checked as well.

Each estimate is compared with the probability that ea_non_iid prints with
17 significant digits, converted to bits, and the SHA-256 printed by
ea_non_iid must equal the SHA-256 of the file. An estimate agrees when
|delta H| <= 1e-12.

Expected: 11 SHA-256 equal, 158 values agree, largest relative difference
6.4e-14 (results/nist_bin_crosscheck.txt).
"""
import hashlib
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(HERE, '..', 'suite'), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from ea_parse import FLOAT, NAMES, parse_ea  # noqa: E402

MIN_SIZE = 1000000


def load(path, text):
    raw = np.fromfile(path, dtype=np.uint8)
    m = re.search(r'Loaded (\d+) samples of (\d+) distinct (\d+)-bit-wide symbols', text)
    n, k, w = int(m.group(1)), int(m.group(2)), int(m.group(3))
    assert n == raw.size, (n, raw.size)
    if w == 1:
        return raw.astype(np.uint8), 'Literal', w, k
    bits = ((raw[:, None] >> np.arange(w - 1, -1, -1)) & 1).astype(np.uint8).ravel()
    return bits[:MIN_SIZE], 'Bitstring', w, k


def parse_literal_nb(text, k):
    """H_original estimates (bits per symbol) from the 'Literal' lines of a
    non-binary run; predictors clamped at 1/k as predictionEstimate does."""
    h = lambda p: -math.log2(p)
    e = {'MCV (6.3.1)': h(float(re.search(r'Literal MCV Estimate:.*p_u = ' + FLOAT, text).group(1)))}
    for key, tg in [('t-Tuple (6.3.5)', 't-Tuple'), ('LRS (6.3.6)', 'LRS')]:
        m = re.search(r'Literal %s Estimate:.*p_u = ' % tg + FLOAT, text)
        e[key] = h(float(m.group(1))) if m else None
    for key, tg in [('MultiMCW (6.3.7)', 'MultiMCW'), ('Lag (6.3.8)', 'Lag'),
                    ('MultiMMC (6.3.9)', 'MultiMMC'), ('LZ78Y (6.3.10)', 'LZ78Y')]:
        m = re.search(r'Literal %s Prediction Estimate:(.*)' % tg, text)
        if not m:
            e[key] = None
            continue
        pg = float(re.search(r"Pglobal' = " + FLOAT, m.group(1)).group(1))
        pl = re.search(r'Plocal = ' + FLOAT, m.group(1))
        p = max(pg, float(pl.group(1))) if pl else pg
        e[key] = h(max(p, 1.0 / k))
    return e


def _cmp(ours, ref):
    if ours is None or ref is None:
        return None, ours is None and ref is None
    ours = float(ours)
    return abs(ours - ref) / max(abs(ref), 1e-300), abs(ours - ref) <= 1e-12 * max(1.0, abs(ref))


def one(args):
    import sp80090b_ref as R
    path, out = args
    name = os.path.basename(path)[:-4]
    text = open(out).read()
    same = hashlib.sha256(open(path, 'rb').read()).hexdigest() == re.search(r'SHA-256 hash ([0-9a-f]+)', text).group(1)
    b, tag, w, k = load(path, text)
    lit, _, _ = parse_ea(text, tag)
    r = R.assess(b)
    rows = []
    for key in NAMES:
        d, ok = _cmp(r[key], lit[key])
        rows.append(('bitstring ' + key if w > 1 else key, r[key], lit[key], d, ok))
    if w > 1:
        import sp80090b_nb as NB
        raw = np.fromfile(path, dtype=np.uint8)
        rn = NB.assess(raw, w)
        e = parse_literal_nb(text, rn['_k'])
        for key in NB.NAMES:
            d, ok = _cmp(rn[key], e[key])
            rows.append(('symbols ' + key, rn[key], e[key], d, ok))
        h_orig = min(v for kk, v in rn.items() if kk in NB.NAMES and v is not None)
        h_bit = min(float(v) for kk, v in r.items() if kk in NAMES and v is not None)
        final = min(h_orig, w * h_bit)
        m = re.search(r'min\(H_original, %d X H_bitstring\): ' % w + FLOAT, text)
        rows.append(('reported min(H_orig, %d H_bit)' % w, final, float(m.group(1)), None,
                     abs(final - float(m.group(1))) < 5e-7))      # ea prints 6 decimals here
    return name, same, w, k, tag, b.size, rows


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    from multiprocessing import Pool
    bdir, odir = sys.argv[1:]
    jobs = [(os.path.join(bdir, f), os.path.join(odir, f[:-4] + '.txt'))
            for f in sorted(os.listdir(bdir)) if f.endswith('.bin')]
    with Pool() as p:
        res = p.map(one, jobs)
    allok, worst, n = True, 0.0, 0
    for name, same, w, k, tag, nb, rows in res:
        print('%s   %d-bit symbols (%d distinct), %s, %d bits compared, SHA-256 equal: %s'
              % (name, w, k, 'all ten estimates' if tag == 'Literal' else
                 'H_original (7 on symbols) and H_bitstring (10 on bits)', nb, same))
        allok &= same
        for key, ours, ref, d, ok in rows:
            n += 1
            allok &= ok
            if d is None:
                print('   %-34s ours %s   ea %s   %s' % (key, ours, ref, 'ok' if ok else 'DIFFERS'))
                continue
            worst = max(worst, d if ref else 0.0)
            print('   %-34s ours %.15f   ea %.15f   rel %.1e   %s' % (key, ours, ref, d, 'ok' if ok else 'DIFFERS'))
        print()
    print('RESULT: %s; %d estimates, largest relative difference %.1e'
          % ('all estimates match ea_non_iid' if allok else 'a difference', n, worst))
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
