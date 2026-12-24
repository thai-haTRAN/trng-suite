#!/usr/bin/env python3
"""Conditioning calculation against ea_conditioning v1.1.8 (Table 3).

    python verification/conditioning_crosscheck.py EA_CONDITIONING \
        [--bin-dir data/nist_90b --refdata-json verification/results/nist_refdata_crosscheck.json] [--json OUT]

Part A runs ea_conditioning -v (vetted, Sec. 3.1.5.1.2 of SP 800-90B) and -n
with h' given (non-vetted, Sec. 3.1.5.2) on a grid of (n_in, n_out, n_w,
h_in, h') and compares every printed long double (Output_Entropy,
0.999 n_out, h' n_out, h_out, 22 significant digits, rounded toward zero as
the tool prints them) and the MPFR precision that the tool selects.

Part B (optional) runs ea_conditioning -n ... -i FILE on the NIST sample
files, on the non-IID track and with -c iid, and compares the h' that the
tool derives from the file with sp80090b_conditioning.h_prime_from_file.
ea_conditioning calls fesetround(FE_TOWARDZERO) at the start of main(), and
under this rounding mode numpy's log2, log, and exp do not round as the C
library does. Some h' therefore differ in the last bits and are accepted
within 1e-12, the criterion of every non-IID comparison.

Expected: Part A, 12,120 cases with 55,752 printed values, all identical
(results/conditioning_crosscheck.txt).
"""
import argparse
import itertools
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.path.join(HERE, '..', 'suite'), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import sp80090b_conditioning as K   # noqa: E402

N_IN = [16, 64, 128, 256, 320, 440, 512, 1024, 2048]
N_OUT = [64, 128, 160, 256, 384, 512]
NW = [64, 128, 256, 384, 512, 1600]
H_PRIME = ['0.5', '0.9', '0.995', '1']
TOL_B = 1e-12        # as for every non-IID comparison (see nist_bin_crosscheck.py)


def h_values(n_in, n_out):
    v = {n_in * f for f in (0.01, 0.25, 0.5, 0.9, 0.99, 1.0)}
    v |= {x for x in (n_out - 0.5, n_out, n_out + 64) if 0 < x <= n_in}
    return sorted(repr(float(x)) for x in v)


def run_c(exe, args):
    out = subprocess.run([exe] + args, capture_output=True, text=True).stdout
    g = lambda pat: (lambda m: m.group(1) if m else None)(re.search(pat, out))
    return {'prec': [int(x) for x in re.findall(r'compute entropy with (\d+) bits', out)],
            'output_entropy': g(r'Output_Entropy\(\*\) = ([-+0-9.eE]+)'),
            'bound': g(r'0\.999 \* n_out = ([-+0-9.eE]+)'),
            'stat': g(r"h' \* n_out = ([-+0-9.eE]+)"),
            'h_prime': g(r"(?m)^h' = ([-+0-9.eE]+)"),
            'h_out': g(r'h_out = ([-+0-9.eE]+)'), 'text': out}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('exe')
    ap.add_argument('--bin-dir')
    ap.add_argument('--refdata-json')
    ap.add_argument('--json')
    a = ap.parse_args()
    n = same = 0
    bad = []
    cases = 0
    for n_in, n_out, nw in itertools.product(N_IN, N_OUT, NW):
        for h in h_values(n_in, n_out):
            for hp in [None] + H_PRIME:
                cases += 1
                args = (['-v'] if hp is None else ['-n']) + [str(n_in), str(n_out), str(nw), h] + ([] if hp is None else [hp])
                c = run_c(a.exe, args)
                r = K.assess(n_in, n_out, nw, h, hp, hp is None)
                pairs = [('Output_Entropy', K.fmt(r['output_entropy']), c['output_entropy']),
                         ('h_out', K.fmt(r['h_out']), c['h_out']),
                         ('precision', str(r['precision']), str(c['prec'][-1]) if c['prec'] else None)]
                if hp is not None:
                    pairs += [('0.999 n_out', K.fmt(r['bound_0.999n_out']), c['bound']),
                              ("h' n_out", K.fmt(r["h'_n_out"]), c['stat'])]
                for k, ours, ref in pairs:
                    n += 1
                    if ours == ref:
                        same += 1
                    else:
                        bad.append((args, k, ours, ref))
    print('PART A: %d cases (%d vetted, %d non-vetted), %d printed values; %d identical'
          % (cases, cases // (1 + len(H_PRIME)), cases - cases // (1 + len(H_PRIME)), n, same))
    for b in bad[:20]:
        print('   DIFFERS', ' '.join(b[0]), b[1], 'ours', b[2], 'ea', b[3])
    rep = {'A': {'cases': cases, 'values': n, 'identical': same, 'differ': len(bad)}}
    okB = True
    if a.bin_dir and a.refdata_json:
        ref = json.load(open(a.refdata_json))
        rowsB = []
        near = []
        for f in sorted(os.listdir(a.bin_dir)):
            if not f.endswith('.bin'):
                continue
            name = f[:-4]
            path = os.path.join(a.bin_dir, f)
            # h' as ea_conditioning -i computes it: the whole bit string, round toward zero
            hp_n = K.h_prime_from_file(path, False)
            hp_i = K.h_prime_from_file(path, True)
            # the same with round to nearest: the bit-string estimates of nist_refdata_crosscheck.py
            ests = [row['ours'] for row in ref[name]['rows']
                    if row['value'].startswith('Bitstring ' if ref[name]['word_size'] > 1 else 'Literal ')]
            near_n = min([1.0] + ests)
            near.append((name, abs(hp_n - near_n) / near_n))
            for mode, ours, extra in (('non-IID', hp_n, []), ('IID', hp_i, ['-c', 'iid'])):
                c = run_c(a.exe, ['-n'] + extra + ['-i', path, '512', '256', '256', '300'])
                theirs = c['h_prime']
                # the tool prints the double h' widened to long double, 22 digits toward zero
                ident = theirs is not None and K.fmt(K.ld(ours, K.RN)) == theirs
                rel = abs(ours - float(theirs)) / float(theirs)
                ok = ident or rel <= TOL_B
                rowsB.append((name, mode, ours, theirs, ok, ident, rel))
                okB &= ok
        print("PART B: h' from %d files x 2 modes: %d identical, all within %.0e: %s; largest relative difference %.1e"
              % (len(rowsB) // 2, sum(x[5] for x in rowsB), TOL_B, 'yes' if okB else 'NO', max(x[6] for x in rowsB)))
        for name, mode, ours, theirs, ok, ident, rel in rowsB:
            print('   %-20s %-8s ours %.17g   ea %s   %s%s' % (name, mode, ours, theirs,
                  'identical' if ident else 'rel %.1e' % rel, '' if ok else '   DIFFERS'))
        print("   round-to-nearest h' (as ea_non_iid) differs from the tool's by up to %.1e relative (%s)"
              % max((d, n) for n, d in near))
        rep['B_nearest_vs_towardzero'] = dict(near)
        rep['B'] = [{'file': x[0], 'mode': x[1], 'ours': x[2], 'ea': x[3], 'ok': x[4], 'identical': x[5], 'rel': x[6]}
                    for x in rowsB]
    if a.json:
        json.dump(rep, open(a.json, 'w'), indent=1)
    return 0 if (not bad and okB) else 1


if __name__ == '__main__':
    sys.exit(main())
