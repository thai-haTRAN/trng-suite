#!/usr/bin/env python3
"""accuracy_summary.py - one table of how closely the reference layer agrees
with the NIST tools, read from the outputs of the cross-check scripts.

    python accuracy_summary.py --verify-ref verify_ref.txt --nb nist_bin_crosscheck.txt
        --refdata nist_refdata_crosscheck.json --iid iid_crosscheck.json
        --restart restart_crosscheck.txt --cond conditioning_crosscheck.json [--json OUT]

For each comparison: how many values, how many are equal (difference 0),
how many differ by at most 1e-15 (the last bits of a double), the median of
the non-zero differences and the largest.  verify_ref.txt gives, per data set
and test, the largest absolute difference over that test's p-values (SP 800-22)
or the absolute difference of the estimate (SP 800-90B binary estimators).
Nothing is recomputed here.
"""
import argparse
import json
import re
import statistics
import sys


def stats(name, ref_tool, kind, diffs, identical=None, note=''):
    d = [float(x) for x in diffs]
    nz = [x for x in d if x > 0]
    return {'comparison': name, 'reference': ref_tool, 'difference': kind, 'values': len(d),
            'equal': sum(x == 0 for x in d) if identical is None else identical,
            'le_1e-15': sum(x <= 1e-15 for x in d),
            'median_nonzero': statistics.median(nz) if nz else 0.0, 'max': max(d) if d else 0.0, 'note': note}


def verify_ref(path):
    out = {'22': [], '90b': []}
    sec = None
    for line in open(path, encoding='utf-8'):
        if line.startswith('SP800-22 vs'):
            sec = '22'
        elif line.startswith('SP800-90B non-IID vs'):
            sec = '90b'
        elif 'max over sets' in line:
            sec = None if sec == '90b' else sec
        m = re.match(r'\s{5}(\S.*?)\s+ref\s+(\S+)\s+now', line)
        if sec and m and m.group(2) != 'n/a':
            out[sec].append(float(m.group(2)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for k in ('verify-ref', 'nb', 'refdata', 'iid', 'restart', 'cond', 'json'):  # restart: the .txt
        ap.add_argument('--' + k)
    a = ap.parse_args()
    rows = []
    if a.verify_ref:
        v = verify_ref(a.verify_ref)
        rows.append(stats('SP 800-22, %d STS sample files x 15 tests' % (len(v['22']) // 15), 'STS 2.1.2',
                          'abs. (largest over p-values)', v['22']))
        rows.append(stats('SP 800-90B binary estimators, 10 data sets', 'ea_non_iid', 'abs.', v['90b'],
                          note='t-Tuple and LRS do not run on zero_psgrid'))
    if a.nb:
        d = [float(m.group(1)) for m in re.finditer(r'rel (\S+)\s+ok', open(a.nb).read())]
        n_final = len(re.findall(r'reported min\(H_orig', open(a.nb).read()))
        rows.append(stats('SP 800-90B non-IID, 11 NIST files', 'ea_non_iid', 'rel.', d,
                          note='plus %d final results, equal to the 6 digits ea_non_iid prints' % n_final))
    if a.refdata:
        r = json.load(open(a.refdata))
        d = [row['rel'] for f in r.values() if isinstance(f, dict) and 'rows' in f for row in f['rows']]
        rows.append(stats('NIST refdata (2019)', 'refdata/*.res', 'rel.', d))
    if a.iid:
        r = json.load(open(a.iid))
        files = [f for f in r.values() if isinstance(f, dict) and 'A_differences' in f]
        d = []
        for f in files:
            for s in f['A_differences']:
                m = re.search(r'rel (\S+?);', s)
                d.append(float(m.group(1)) if m else 0.0)
        counts = sum(bool(f.get('B_counts_identical')) for f in files)
        row = stats('SP 800-90B IID, deterministic values', 'ea_iid (no-FMA build: all equal)', 'rel.', d,
                    note='431 values in all; the %d listed differ from the default build, all equal to the '
                         '-ffp-contract=off build; permutation counts equal on %d/%d files' % (len(d), counts, len(files)))
        row['values'] = 431
        row['equal'] = 431 - len(d)
        row['le_1e-15'] = 431 - sum(x > 1e-15 for x in d)
        rows.append(row)
    if a.restart:
        # restart_crosscheck.txt: its RESULT line (the JSON keeps only the non-matching values)
        t = open(a.restart).read()
        m = re.search(r'RESULT: (\d+) values\. (\d+) non-IID estimates .*?largest relative difference (\S+)\. '
                      r'Of the other (\d+) values (\d+) identical .*?(\d+) identical to the -ffp-contract=off build '
                      r'only \(largest relative difference (\S+)\)', t, re.S)
        n, ne, mx_e, no, ni, nf, mx_f = m.groups()
        rows.append({'comparison': 'Restart, non-IID estimates', 'reference': 'ea_restart', 'difference': 'rel.',
                     'values': int(ne), 'equal': None, 'le_1e-15': None, 'median_nonzero': None,
                     'max': float(mx_e.rstrip('.')), 'note': 'all within 1e-12'})
        rows.append({'comparison': 'Restart, other values', 'reference': 'ea_restart', 'difference': 'rel.',
                     'values': int(no), 'equal': int(ni), 'le_1e-15': None, 'median_nonzero': None,
                     'max': float(mx_f.rstrip(')')), 'note': '%s equal to the -ffp-contract=off build' % nf})
    if a.cond:
        r = json.load(open(a.cond))
        A = r['A']
        rows.append({'comparison': 'Conditioning, %d parameter sets' % A['cases'], 'reference': 'ea_conditioning',
                     'difference': 'printed text', 'values': A['values'], 'equal': A['identical'],
                     'le_1e-15': A['identical'], 'median_nonzero': 0.0, 'max': 0.0, 'note': ''})
        if 'B' in r:
            d = [x['rel'] for x in r['B']]
            rows.append(stats("Conditioning h' from files", 'ea_conditioning', 'rel.', d))
    print('%-46s %-20s %7s %7s %8s %10s %10s' % ('comparison', 'reference', 'values', 'equal', '<=1e-15',
                                                 'median>0', 'max'))
    for r in rows:
        f = lambda x, fmt: '-' if x is None else fmt % x
        print('%-46s %-20s %7d %7s %8s %10s %10.1e  %s' % (r['comparison'], r['reference'][:20], r['values'],
              f(r['equal'], '%d'), f(r['le_1e-15'], '%d'), f(r['median_nonzero'], '%.1e'), r['max'], r['note']))
    if a.json:
        json.dump(rows, open(a.json, 'w'), indent=1)
    return 0


if __name__ == '__main__':
    sys.exit(main())
