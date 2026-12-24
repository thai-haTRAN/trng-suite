#!/usr/bin/env python3
"""bench_suite.py - run time of trng_suite against the NIST reference tools,
on the same machine and the same data.

    python bench_suite.py --bin-dir NIST_BIN --sts STS_DIR --ea EA_CPP \
        [--ea-seed SEEDED_EA_CPP] [--restart-dir ROWS] [--reps N] [--json OUT]

Every timing is the wall time of a fresh process (time.perf_counter around
subprocess.run), so Python start-up, imports and numba compilation count
against this suite, and process start-up counts against the C tools.  The C
tools run with OMP_NUM_THREADS=1 unless stated; this suite is single-threaded.
For each part the suite's own time of the part alone (rep['timing']) is
reported as well.

  SP 800-22   STS 2.1.2 assess, 8 sequences of 10^6 bits from truerand_8bit.bin
              (binary, MSB first) against --parts 22 --max-seq 8 (ref and
              fix columns both computed).
  90B non-IID ea_non_iid -i -t on truerand_1bit (W = 1) and truerand_8bit
              (W = 8) against --parts 90b --sample-bits W.
  90B IID     ea_iid -i -t, seeded build (EA_SEED), one thread, against
              --parts iid with the same seed: both stop after the same number
              of shuffles, so the times compare like with like.
  restart     ea_restart -n on the 1000 x 1000 rows of truerand_8bit (seeded)
              against --restart with --h-i, same seed.
  conditioning  ea_conditioning -v 512 256 256 H against
              sp80090b_conditioning.assess, per call (mean of --reps calls).
  AIS 31, online   no reference tool; this suite only.
"""
import argparse
import json
import os
import platform
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
SEED_IID = '20261119,1,2,3'
SEED_RESTART = '20261121,1,2,3'


def wall(args, stdin=None, env=None, cwd=None, ok_codes=(0,)):
    e = dict(os.environ, OMP_NUM_THREADS='1')
    e.update(env or {})
    t0 = time.perf_counter()
    r = subprocess.run(args, input=stdin, env=e, cwd=cwd, capture_output=True, text=True)
    dt = time.perf_counter() - t0
    if r.returncode not in ok_codes:
        raise RuntimeError('%s failed (%d): %s' % (args[0], r.returncode, r.stderr[-500:]))
    return dt, r.stdout


def clear_numba_cache():
    """Remove numba's cached machine code, so that compilation counts in every run."""
    import glob
    for f in glob.glob(os.path.join(HERE, '__pycache__', '*.nb[ic]')):
        os.remove(f)


def suite(path, *opts):
    """(process wall time, rep['timing']) of trng_suite.py on path."""
    clear_numba_cache()
    with tempfile.TemporaryDirectory() as d:
        j = os.path.join(d, 'r.json')
        dt, _ = wall([PY, os.path.join(HERE, 'trng_suite.py'), path, '--json', j] + list(opts))
        rep = json.load(open(j))
    return dt, rep['timing'], rep


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--bin-dir', required=True)
    ap.add_argument('--sts', required=True, help='STS 2.1.2 directory with assess')
    ap.add_argument('--ea', required=True, help='SP800-90B_EntropyAssessment cpp directory (as built)')
    ap.add_argument('--ea-seed', help='seeded one-thread build (EA_SEED patch) for ea_iid and ea_restart')
    ap.add_argument('--restart-dir', help='folder with <name>.bin row datasets (1000 x 1000)')
    ap.add_argument('--reps', type=int, default=20)
    ap.add_argument('--only', help='comma list of 22,90b,iid,restart,cond,ais31,online (default all)')
    ap.add_argument('--json')
    ap.add_argument('--iid-files', default='truerand_1bit:1,truerand_8bit:8,normal:8')
    a = ap.parse_args()
    want = lambda k: not a.only or k in a.only.split(',')
    B = lambda f: os.path.join(a.bin_dir, f)
    rows = []

    def row(part, data, ref_tool, t_ref, t_suite, t_part, note=''):
        rows.append(dict(part=part, data=data, ref_tool=ref_tool, t_ref=t_ref, t_suite=t_suite,
                         t_part=t_part, note=note))
        print('%-14s %-28s %-22s ref %8s  suite %7.1f s (part %7.1f s)  %s' % (
            part, data, ref_tool, '-' if t_ref is None else '%.1f s' % t_ref, t_suite, t_part, note), flush=True)

    # SP 800-22: STS asks interactively; answers: file input, path, all tests,
    # no parameter change, 8 bit streams, binary format
    f = B('truerand_8bit.bin')
    if want('22'):
        t_sts, _ = wall([os.path.join(a.sts, 'assess'), '1000000'],
                        stdin='0\n%s\n1\n0\n8\n1\n' % f, cwd=a.sts, ok_codes=(0, 1))   # assess exits with 1
        fr = os.path.join(a.sts, 'experiments', 'AlgorithmTesting', 'finalAnalysisReport.txt')
        fresh = time.time() - os.path.getmtime(fr) < t_sts + 60
        rep_txt = open(fr).read()
        n_seq = '8' if fresh and ('8/8' in rep_txt or '7/8' in rep_txt) else '?'
        dt, tm, _ = suite(f, '--parts', '22', '--max-seq', '8')
        row('SP 800-22', 'truerand_8bit, 8 x 10^6 bits', 'STS 2.1.2', t_sts, dt, tm['22'],
            'STS report: %s sequences; suite computes ref and fix' % n_seq)

    # SP 800-90B non-IID
    for name, w in (('truerand_1bit', 1), ('truerand_8bit', 8)) if want('90b') else ():
        t_c, _ = wall([os.path.join(a.ea, 'ea_non_iid'), '-i', '-t', B(name + '.bin'), str(w)])
        dt, tm, _ = suite(B(name + '.bin'), '--parts', '90b', '--sample-bits', str(w))
        row('90B non-IID', '%s, 10^6 samples, W = %d' % (name, w), 'ea_non_iid', t_c, dt, tm['90b'])

    # SP 800-90B IID, same seed
    if a.ea_seed and want('iid'):
        for name, w in [(x.split(':')[0], int(x.split(':')[1])) for x in a.iid_files.split(',')]:
            t_c, out = wall([os.path.join(a.ea_seed, 'ea_iid'), '-i', '-t', '-v', B(name + '.bin'), str(w)],
                            env={'EA_SEED': SEED_IID})
            dt, tm, rep = suite(B(name + '.bin'), '--parts', 'iid', '--sample-bits', str(w), '--seed', SEED_IID)
            row('90B IID', '%s, W = %d' % (name, w), 'ea_iid (1 thread)', t_c, dt, tm['iid'],
                '%d shuffles' % rep['iid']['permutation']['shuffles'])

    # restart, same seed
    if a.ea_seed and a.restart_dir and want('restart'):
        name, w, H = 'truerand_8bit', 8, '7.233861455178495'
        p = os.path.join(a.restart_dir, name + '.bin')
        t_c, _ = wall([os.path.join(a.ea_seed, 'ea_restart'), '-n', '-v', p, str(w), H],
                      env={'EA_SEED': SEED_RESTART})
        dt, tm, _ = suite(p, '--parts', '', '--sample-bits', str(w), '--restart', p, '--h-i', H,
                          '--seed', SEED_RESTART)
        row('Restart', '%s rows, 1000 x 1000, W = %d' % (name, w), 'ea_restart (1 thread)', t_c, dt, tm['restart'])

    # conditioning, per call
    if want('cond'):
        sys.path.insert(0, HERE)
        import sp80090b_conditioning as K
        args = ['-v', '512', '256', '256', '464.05']
        t0 = time.perf_counter()
        for _ in range(a.reps):
            wall([os.path.join(a.ea, 'ea_conditioning')] + args)
        t_c = (time.perf_counter() - t0) / a.reps
        t0 = time.perf_counter()
        for _ in range(a.reps):
            K.assess(512, 256, 256, '464.05', None, True)
        t_p = (time.perf_counter() - t0) / a.reps
        row('Conditioning', 'vetted, 512/256/256, per call', 'ea_conditioning', t_c, t_p, t_p,
            'suite time is in-process, mean of %d calls' % a.reps)

    # no reference tool
    if want('ais31'):
        dt, tm, _ = suite(f, '--parts', 'ais31')
        row('AIS 31 T_irn', 'truerand_8bit, 2,040,000 bits', '(none)', None, dt, tm['ais31'])
    if want('online'):
        dt, tm, _ = suite(f, '--parts', 'online', '--claim-h', '0.9')
        row('Online tests', 'truerand_8bit, 8 x 10^6 bits', '(none)', None, dt, tm['online'])

    meta = {'date': time.strftime('%Y-%m-%d %H:%M'), 'machine': platform.processor() or platform.machine(),
            'cpus': os.cpu_count(), 'python': platform.python_version(), 'threads_c': 1}
    try:
        meta['cpu'] = [l.split(':', 1)[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][0]
    except OSError:
        pass
    print(meta)
    if a.json:
        json.dump({'meta': meta, 'rows': rows}, open(a.json, 'w'), indent=1)
    return 0


if __name__ == '__main__':
    sys.exit(main())
