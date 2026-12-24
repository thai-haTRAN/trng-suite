#!/usr/bin/env python3
"""Time one SP 800-22 port test by test and record its p-values.
usage: run_port22.py PORT DATAFILE FORMAT NSEQ OUT.json   (FORMAT: bin|ascii)
Each call to a test function is timed with perf_counter; bit loading and the
conversion to the port's own input type are timed separately (t_load)."""
import sys, os, json, time, io, contextlib, importlib
import numpy as np
PORTS = os.environ.get('PORTS', os.path.expanduser('~/bench26/tools'))
port, f, fmt, nseq, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
N = 1000000
t0 = time.perf_counter()
if fmt == 'bin':
    allbits = np.unpackbits(np.fromfile(f, dtype=np.uint8))
else:
    t = open(f).read()
    allbits = np.frombuffer(''.join(c for c in t if c in '01').encode(), dtype=np.uint8) - 48
seqs = [allbits[i*N:(i+1)*N] for i in range(nseq)]
t_read = time.perf_counter() - t0
quiet = lambda: contextlib.redirect_stdout(io.StringIO())

def fl(x):
    try: return [float(v) for v in x]
    except TypeError: return [float(x)]

if port == 'dj':
    sys.path.insert(0, os.path.join(PORTS, 'sp800_22_tests'))
    names = ['monobit_test','frequency_within_block_test','runs_test','longest_run_ones_in_a_block_test',
             'binary_matrix_rank_test','dft_test','non_overlapping_template_matching_test',
             'overlapping_template_matching_test','maurers_universal_test','linear_complexity_test',
             'serial_test','approximate_entropy_test','cumulative_sums_test','random_excursion_test',
             'random_excursion_variant_test']
    stsname = ['Frequency','BlockFrequency','Runs','LongestRun','Rank','FFT','NonOverlappingTemplate',
               'OverlappingTemplate','Universal','LinearComplexity','Serial','ApproximateEntropy',
               'CumulativeSums','RandomExcursions','RandomExcursionsVariant']
    fns = [getattr(importlib.import_module('sp800_22_' + n), n) for n in names]
    conv = lambda b: [int(x) for x in b]
    def call(fn, x):
        ok, p, plist = fn(x)
        return fl(plist) if plist is not None else fl(p)
elif port == 'nistrng':
    sys.path.insert(0, os.path.join(PORTS, 'NistRng'))
    import nistrng
    B = nistrng.SP800_22R1A_BATTERY
    m = {'monobit':'Frequency','frequency_within_block':'BlockFrequency','runs':'Runs',
         'longest_run_ones_in_a_block':'LongestRun','binary_matrix_rank':'Rank','dft':'FFT',
         'non_overlapping_template_matching':'NonOverlappingTemplate','overlapping_template_matching':'OverlappingTemplate',
         'maurers_universal':'Universal','linear_complexity':'LinearComplexity','serial':'Serial',
         'approximate_entropy':'ApproximateEntropy','cumulative_sums':'CumulativeSums',
         'random_excursion':'RandomExcursions','random_excursion_variant':'RandomExcursionsVariant','cumulative sums':'CumulativeSums'}
    names = [k for k in B]; stsname = [m.get(k, k) for k in names]
    fns = [B[k] for k in names]
    conv = lambda b: b.astype(np.int8)
    def call(test, x):
        r, _ = test.run(x)
        return fl(r._score_list)
elif port == 'stevenang':
    sys.path.insert(0, os.path.join(PORTS, 'randomness_testsuite'))
    from FrequencyTest import FrequencyTest as F; from RunTest import RunTest as R; from Matrix import Matrix
    from Spectral import SpectralTest; from TemplateMatching import TemplateMatching as T
    from Universal import Universal; from Complexity import ComplexityTest; from Serial import Serial
    from ApproximateEntropy import ApproximateEntropy; from CumulativeSum import CumulativeSums
    from RandomExcursions import RandomExcursions as RE
    p0 = lambda r: [float(r[0])]
    tests = [('Frequency', lambda s: p0(F.monobit_test(s))), ('BlockFrequency', lambda s: p0(F.block_frequency(s))),
             ('Runs', lambda s: p0(R.run_test(s))), ('LongestRun', lambda s: p0(R.longest_one_block_test(s))),
             ('Rank', lambda s: p0(Matrix.binary_matrix_rank_text(s))), ('FFT', lambda s: p0(SpectralTest.spectral_test(s))),
             ('NonOverlappingTemplate', lambda s: p0(T.non_overlapping_test(s))),
             ('OverlappingTemplate', lambda s: p0(T.overlapping_patterns(s))),
             ('Universal', lambda s: p0(Universal.statistical_test(s))),
             ('LinearComplexity', lambda s: p0(ComplexityTest.linear_complexity_test(s))),
             ('Serial', lambda s: [float(v[0]) for v in Serial.serial_test(s)]),
             ('ApproximateEntropy', lambda s: p0(ApproximateEntropy.approximate_entropy_test(s))),
             ('CumulativeSums', lambda s: p0(CumulativeSums.cumulative_sums_test(s, 0)) + p0(CumulativeSums.cumulative_sums_test(s, 1))),
             ('RandomExcursions', lambda s: [float(v[3]) for v in RE.random_excursions_test(s)]),
             ('RandomExcursionsVariant', lambda s: [float(v[3]) for v in RE.variant_test(s)])]
    names = stsname = [t[0] for t in tests]; fns = [t[1] for t in tests]
    conv = lambda b: (b + 48).tobytes().decode()
    call = lambda fn, x: fn(x)
res = dict(port=port, file=f, nseq=nseq, t_read=t_read, t_conv=0.0, tests={})
for k, b in enumerate(seqs):
    t0 = time.perf_counter(); x = conv(b); res['t_conv'] += time.perf_counter() - t0
    for nm, fn in zip(stsname, fns):
        d = res['tests'].setdefault(nm, dict(t=0.0, p=[], err=None))
        t0 = time.perf_counter()
        try:
            with quiet():
                p = call(fn, x)
        except Exception as e:
            p = None; d['err'] = repr(e)[:200]
        d['t'] += time.perf_counter() - t0
        d['p'].append(p)
    json.dump(res, open(out, 'w'), indent=1)
    print('seq', k, 'done', round(sum(v['t'] for v in res['tests'].values()), 1), 's', flush=True)
