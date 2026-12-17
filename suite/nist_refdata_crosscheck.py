#!/usr/bin/env python3
"""nist_refdata_crosscheck.py - sp80090b_ref / sp80090b_nb against the reference
results that NIST ships with SP800-90B_EntropyAssessment v1.1.8.

    python nist_refdata_crosscheck.py EA_BIN_DIR REFDATA_DIR [--json OUT]

EA_BIN_DIR   bin/ of the package (eleven sample files, one sample per byte)
REFDATA_DIR  cpp/selftest/refdata/ of the package: <name>.res, written by NIST
             with "ea_non_iid -vv bin/<name>.bin" (selftest/generate-refdata).
             NIST's own check, selftest/selftest, accepts a run when every
             value differs from these by less than 1e-10.

Unlike nist_bin_crosscheck.py these runs have no -t: for a multi-bit file
H_bitstring is assessed on the whole bit string, word_size x 10^6 bits, most
significant bit of each sample first.  Every "min entropy" line is compared,
then H_bitstring, H_original and the assessed min entropy.  No ea_non_iid is
built or run here: the reference is the text NIST published.
"""
import argparse
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

F = r'([-+0-9.eE]+|inf|nan)'
# refdata label -> key in sp80090b_ref / sp80090b_nb
LABEL = {'Most Common Value': 'MCV (6.3.1)', 'Collision': 'Collision (6.3.2)',
         'Markov': 'Markov (6.3.3)', 'Compression': 'Compression (6.3.4)',
         't-Tuple': 't-Tuple (6.3.5)', 'LRS': 'LRS (6.3.6)',
         'MultiMCW Prediction': 'MultiMCW (6.3.7)', 'Lag Prediction': 'Lag (6.3.8)',
         'MultiMMC Prediction': 'MultiMMC (6.3.9)', 'LZ78Y Prediction': 'LZ78Y (6.3.10)'}
TOL = 1e-10            # selftest/compareresults.pl


def parse(text):
    m = re.search(r'Loaded (\d+) samples of (\d+) distinct (\d+)-bit-wide symbols', text)
    out = {'n': int(m.group(1)), 'k': int(m.group(2)), 'w': int(m.group(3)), 'est': {}}
    for tag, lab, v in re.findall(r'^(Literal|Bitstring) (.+?) Estimate: min entropy = ' + F, text, re.M):
        out['est'][(tag, LABEL[lab])] = float(v)
    for key, pat in (('H_bitstring', r'^H_bitstring = '), ('H_original', r'^H_original: '),
                     ('assessed', r'^Assessed min entropy: ')):
        m = re.search(pat + F, text, re.M)
        out[key] = float(m.group(1)) if m else None
    return out


def one(args):
    import sp80090b_ref as R
    import sp80090b_nb as NB
    path, res = args
    name = os.path.basename(path)[:-4]
    e = parse(open(res).read())
    raw = np.fromfile(path, dtype=np.uint8)
    assert raw.size == e['n'], (name, raw.size, e['n'])
    w = e['w']
    t0 = time.time()
    ours = {}
    if w == 1:
        r = R.assess(raw.astype(np.uint8))
        for k in LABEL.values():
            ours[('Literal', k)] = r[k]
        h_orig = min(float(v) for v in r.values() if v is not None)
        h_bit = None
    else:
        bits = ((raw[:, None] >> np.arange(w - 1, -1, -1)) & 1).astype(np.uint8).ravel()
        r = R.assess(bits)
        for k in LABEL.values():
            ours[('Bitstring', k)] = r[k]
        rn = NB.assess(raw, w)
        for k in NB.NAMES:
            ours[('Literal', k)] = rn[k]
        h_bit = min(float(v) for k, v in r.items() if k in LABEL.values() and v is not None)
        h_orig = min(float(v) for k, v in rn.items() if k in NB.NAMES and v is not None)
    rows = []
    for key, ref in e['est'].items():
        v = ours.get(key)
        rows.append((' '.join(key), None if v is None else float(v), ref))
    missing = [' '.join(k) for k, v in ours.items() if v is not None and k not in e['est']]
    if w > 1:
        rows.append(('H_bitstring', h_bit, e['H_bitstring']))
        rows.append(('H_original', h_orig, e['H_original']))
        rows.append(('assessed = min(H_original, %d H_bitstring)' % w, min(h_orig, w * h_bit), e['assessed']))
    else:
        rows.append(('H_original', h_orig, e['H_original']))
        rows.append(('assessed', h_orig, e['assessed']))
    return name, w, e['k'], e['n'], rows, missing, time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('bin_dir')
    ap.add_argument('refdata_dir')
    ap.add_argument('--json')
    ap.add_argument('--jobs', type=int, default=2)
    a = ap.parse_args()
    from multiprocessing import Pool
    jobs = [(os.path.join(a.bin_dir, f), os.path.join(a.refdata_dir, f[:-4] + '.res'))
            for f in sorted(os.listdir(a.bin_dir)) if f.endswith('.bin')]
    with Pool(a.jobs) as p:
        res = p.map(one, jobs)
    n = bad = 0
    worst = 0.0
    rep = {}
    for name, w, k, ns, rows, missing, sec in res:
        print('%s   %d-bit samples, %d distinct, %d samples%s  (%.0f s)' % (
            name, w, k, ns, '' if w == 1 else ', bit string of %d bits' % (w * ns), sec))
        rr = []
        for key, ours, ref in rows:
            n += 1
            d = abs(ours - ref) / max(abs(ref), 1e-300)
            ok = d < TOL
            bad += not ok
            worst = max(worst, d)
            rr.append({'value': key, 'ours': ours, 'nist': ref, 'rel': d})
            print('   %-46s ours %.17g   NIST %.17g   rel %.1e%s' % (key, ours, ref, d, '' if ok else '   DIFFERS'))
        if missing:
            print('   not in refdata: %s' % ', '.join(missing))
        print()
        rep[name] = {'word_size': w, 'symbols': k, 'samples': ns, 'seconds': round(sec, 1), 'rows': rr}
    print('RESULT: %d values; %s; largest relative difference %.1e (NIST selftest tolerance %.0e)'
          % (n, 'all within tolerance' if bad == 0 else '%d OUTSIDE tolerance' % bad, worst, TOL))
    if a.json:
        json.dump(rep, open(a.json, 'w'), indent=1)
    return 0 if bad == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
