#!/usr/bin/env python3
"""trng_suite_gui_check.py - checks the parts of trng_suite_gui that need no display.

    python trng_suite_gui_check.py DATA_DIR [OUT_DIR]

1. trng_suite.py and trng_suite_view.py import neither tkinter nor
   matplotlib.pyplot (if they did, this check and the command line would fail
   without a display).
2. For each NIST sample file in DATA_DIR: run run_suite, compare the result with
   the command line (same JSON except date and run time), build the summary
   table, draw the plots into OUT_DIR and print the time of
   each part.
"""
import json
import os
import re
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use('Agg')
from matplotlib.figure import Figure  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import trng_suite as TS  # noqa: E402
import trng_suite_view as V  # noqa: E402

CASES = [  # (file, options)
    ('truerand_1bit.bin', dict(sample_bits=1, parts='22,90b,online')),
    ('truerand_8bit.bin', dict(parts='22,90b,ais31,online')),
    ('truerand_8bit.bin', dict(sample_bits=8, parts='90b,online', cond='512,256,256')),
]


def no_gui_imports():
    bad = []
    for m in ('trng_suite.py', 'trng_suite_view.py'):
        src = open(os.path.join(HERE, m), encoding='utf-8').read()
        if re.search(r'^\s*(import|from)\s+(tkinter|matplotlib\.pyplot)|^\s*from\s+matplotlib\s+import\s+pyplot',
                     src, re.M):
            bad.append(m)
    return bad


def cli_json(path, opt):
    args = [sys.executable, os.path.join(HERE, 'trng_suite.py'), path]
    for k, v in opt.items():
        args += ['--' + k.replace('_', '-'), str(v)]
    with tempfile.TemporaryDirectory() as d:
        j = os.path.join(d, 'r.json')
        subprocess.run(args + ['--json', j], check=True, capture_output=True)
        return json.load(open(j))


def strip(rep):
    rep = json.loads(json.dumps(rep, default=float))
    rep['meta'].pop('date', None)
    rep.pop('timing', None)
    return rep


def main():
    data = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else '.'
    os.makedirs(out, exist_ok=True)
    bad = no_gui_imports()
    print('no tkinter / pyplot in model modules:', 'OK' if not bad else 'FAIL ' + ', '.join(bad))
    ok = not bad
    for i, (f, opt) in enumerate(CASES):
        path = os.path.join(data, f)
        rep = TS.run_suite(path, log=lambda s: None, **opt)
        same = strip(rep) == strip(cli_json(path, opt))
        ok &= same
        rows = V.summary_rows(rep)
        assert all(len(r) == 5 for r in rows)
        fig = Figure(figsize=(12.0, 6.8), dpi=110)
        V.draw(fig, rep)
        fig.savefig(os.path.join(out, 'gui_case%d.png' % (i + 1)))
        n_fail = sum(r[4].startswith('Fail') for r in V.summary_rows(rep))
        print('case %d %s %s: GUI = command line: %s; %d rows, %d fail; time %s' % (
            i + 1, f, opt, 'yes' if same else 'NO', len(rows), n_fail,
            ', '.join('%s %.1f s' % kv for kv in rep['timing'].items())))
    print('ALL OK' if ok else 'SOMETHING FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
