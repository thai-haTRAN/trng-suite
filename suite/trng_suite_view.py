#!/usr/bin/env python3
"""trng_suite_view.py - what the test-suite window shows, without the window.

Summary table, run-time table and plots of one trng_suite report.  This module
imports neither tkinter nor matplotlib.pyplot: draw() draws on a Figure that is
passed in, so it runs without a display (trng_suite_gui_check.py).  The window
is trng_suite_gui.py.

    rows  = summary_rows(rep)     # [(part, item, value, threshold, verdict)]
    times = run_times(rep)        # [(part, seconds)]
    draw(fig, rep)                # up to 4 panels on fig
"""
import math

# ------------------------------------------------------------------ labels
TEXT = {
    'en': {
        'title': 'Unified TRNG test suite: SP 800-22, SP 800-90B, AIS 31',
        'pass': 'Pass', 'fail': 'Fail', 'info': '—', 'skipped': 'Skipped',
        'part.22': 'SP 800-22', 'part.90b': 'SP 800-90B non-IID', 'part.iid': 'SP 800-90B IID',
        'part.ais31': 'AIS 31 T_irn', 'part.online': 'Online tests', 'part.restart': 'Restart',
        'part.conditioning': 'Conditioning', 'part.load': 'Load file',
        'below': '%d/%d p-values < α (expected %.2f)', 'bound': '%d/%d below the proportion bound (expected %.2f)', 'prop': 'proportion bound 4.2.1, P_T ≥ 1e-4', 'hmin': 'H_min', 'per_sample': 'bit/sample',
        'per_bit': 'bit/bit', 'alarms': '%d alarms (expected %.2g)', 'cutoff': 'cutoff %d',
        'ax.22': 'SP 800-22: smallest p-value per test', 'ax.22.y': 'Smallest p-value',
        'ax.90b': 'SP 800-90B: estimators', 'ax.90b.y': 'Entropy (bit/bit)',
        'ax.online': 'Online tests: alarms', 'ax.online.y': 'Alarms',
        'ax.time': 'Run time', 'ax.time.x': 'Seconds',
        'observed': 'Observed', 'expected': 'Expected (iid source)', 'worst': 'Expected at claimed H', 'obs_n': 'obs. %d', 'ax.online.ylog': 'Alarms (log scale)', 'bitstring': 'Bit string',
        'original': 'Symbols (÷W)', 'ref': 'ref (STS 2.1.2)', 'fix': 'fix (exact constants)',
        'iid.yes': 'no evidence against IID', 'iid.no': 'evidence against IID',
        'perm.failed': '%d/19 permutation statistics failed', 'empty': 'No result yet',
    },
}

ALPHA = 0.01
PART_ORDER = ('22', '90b', 'iid', 'ais31', 'online', 'restart', 'conditioning')

# Named option sets for the window (same names as trng_suite.run_suite)
PRESETS = {
    'Default': dict(parts='22,90b,ais31,online'),
    'Quick: 90B + online': dict(parts='90b,online'),
    'SP 800-22, 100 sequences': dict(parts='22', max_seq=100),
    'Full + IID': dict(parts='22,90b,iid,ais31,online'),
}


def _t():
    return TEXT['en']


def _ok(t, v):
    return t['info'] if v is None else (t['pass'] if v else t['fail'])


def _g(x, nd=4):
    if x is None:
        return '—'
    if isinstance(x, str):
        return x
    if isinstance(x, int) or (isinstance(x, float) and x.is_integer() and abs(x) < 1e7):
        return '%d' % x
    if x != 0 and (abs(x) < 1e-3 or abs(x) >= 1e5):
        return '%.2e' % x
    return ('%.' + str(nd) + 'f') % x


# ------------------------------------------------------------------ tables
def summary_rows(rep):
    """Rows (part, item, value, rule, verdict) in the order of THU_TU."""
    t = _t()
    rows = []
    add = lambda p, i, v, r, k: rows.append((t['part.' + p], i, v, r, k))
    if '22' in rep:
        r = rep['22']
        if 'skipped' in r:
            add('22', '', '', '', t['skipped'] + ': ' + r['skipped'])
        else:
            for name, x in r['tests'].items():
                if 'skipped' in x:
                    add('22', name, '', '', t['skipped'])
                    continue
                k = x['ref']
                n_p = x['p_values_per_sequence']
                if r['sequences'] == 1:
                    val = 'min p = %s' % _g(k['min_p'])
                else:
                    val = 'min prop. = %s' % _g(k['worst_proportion'])
                if k['pass'] is not None:
                    rule = 'p ≥ 0.01' if r['sequences'] == 1 else t['prop']
                    verdict = _ok(t, k['pass'])
                elif 'below_bound' in k:
                    # several sub-tests: count against the number expected (sec. 5.7)
                    rule = t['bound'] % (k['below_bound'], n_p, x['expected_below_bound'])
                    verdict = t['info']
                else:
                    rule = t['below'] % (k['below_alpha'], n_p, x['expected_below_alpha'])
                    verdict = t['info']
                if x.get('ref_fix_differ'):
                    verdict += ' (ref ≠ fix)'
                add('22', name, val, rule, verdict)
    if '90b' in rep:
        r = rep['90b']
        if 'h_min' not in r:
            add('90b', '', '', '', t['skipped'])
        else:
            unit = t['per_bit'] if 'estimators' in r else t['per_sample']
            ests = r.get('estimators') or r.get('estimators_original', {})
            for k, v in ests.items():
                add('90b', k, _g(v), unit, t['info'])
            if 'estimators_bitstring' in r:
                for k, v in r['estimators_bitstring'].items():
                    add('90b', t['bitstring'] + ': ' + k, _g(v), t['per_bit'], t['info'])
            add('90b', t['hmin'], _g(r['h_min']), unit, r['binding'])
    if 'iid' in rep:
        r = rep['iid']
        add('iid', 'MCV', _g(r['h_assessed']), t['per_sample'], t['info'])
        add('iid', 'χ²', '', '', _ok(t, r['chi_square'].get('pass')))
        add('iid', 'LRS', _g(r['LRS']['Pr']), 'P ≥ 0.001', _ok(t, r['LRS']['pass']))
        p = r['permutation']
        add('iid', 'Permutation', '%d shuffles' % p['shuffles'], t['perm.failed'] % len(p['failed']),
            _ok(t, p['pass']))
        add('iid', 'IID', '', t['iid.yes'] if r['iid'] else t['iid.no'], _ok(t, r['iid']))
    if 'ais31' in rep:
        r = rep['ais31']
        if 'tests' not in r:
            add('ais31', '', '', '', t['skipped'] + ': ' + str(r.get('skipped', '')))
        else:
            for k, x in r['tests'].items():
                add('ais31', k, _g(x['value']), x['rule'], _ok(t, x['pass']))
    if 'online' in rep:
        r = rep['online']
        for k in ('RCT', 'APT'):
            x = r[k]
            add('online', k, t['alarms'] % (x['observed_alarms'], x['expected_iid_measured_p']),
                t['cutoff'] % x['cutoff'], t['pass'] if x['observed_alarms'] == 0 else t['fail'])
        s = r['AIS31_scenario_I']
        for k, v in s['observed_alarms'].items():
            add('online', 'AIS 31 ' + k, str(v), '%d suites' % s['suites_run'], t['pass'] if v == 0 else t['fail'])
    if 'restart' in rep:
        r = rep['restart']
        s = r['sanity']
        add('restart', 'X_max', str(s['X_max']), 'code %d / exact %d / text %d' % (
            s['cutoff_code'], s['cutoff_exact'], s['cutoff_text']), _ok(t, s['pass_code']))
        for k in ('H_r', 'H_c', 'H'):
            if k in r:
                add('restart', k, _g(r[k]), 'H_I = %s' % _g(r['H_I']), t['info'])
        add('restart', 'min(H_r, H_c) ≥ H_I/2', '', '', _ok(t, r['pass']))
    if 'conditioning' in rep:
        r = rep['conditioning']
        add('conditioning', 'h_out', r['h_out'], 'n_out = %d' % r['n_out'], t['info'])
    return rows


def run_times(rep):
    t = _t()
    return [(t.get('part.' + k, k), v) for k, v in rep.get('timing', {}).items()]


# ------------------------------------------------------------------ figure
def draw(fig, rep):
    """Draw up to four panels of rep on fig (a matplotlib Figure)."""
    t = _t()
    fig.clear()
    panels = [k for k in ('22', '90b', 'online') if k in rep and _drawable(rep, k)]
    if rep.get('timing'):
        panels.append('time')
    if not panels:
        ax = fig.add_subplot(111)
        ax.text(0.5, 0.5, t['empty'], ha='center', va='center')
        ax.set_axis_off()
        return
    ncol = 2 if len(panels) > 1 else 1
    nrow = math.ceil(len(panels) / ncol)
    for i, k in enumerate(panels):
        ax = fig.add_subplot(nrow, ncol, i + 1)
        {'22': _draw22, '90b': _draw90b, 'online': _draw_online, 'time': _draw_time}[k](ax, rep, t)
    fig.tight_layout()


def _drawable(rep, k):
    r = rep[k]
    if k == '22':
        return 'tests' in r
    if k == '90b':
        return 'h_min' in r
    return True


def _draw22(ax, rep, t):
    tests = [(k, x) for k, x in rep['22']['tests'].items() if 'ref' in x]
    y = range(len(tests))
    ref = [max(x['ref']['min_p'], 1e-12) for _, x in tests]
    fix = [max(x['fix']['min_p'], 1e-12) for _, x in tests]
    ax.scatter(ref, y, marker='o', s=22, label=t['ref'], zorder=3)
    ax.scatter(fix, y, marker='x', s=22, label=t['fix'], zorder=3)
    ax.axvline(ALPHA, ls='--', lw=1, color='0.3')
    ax.set_xscale('log')
    ax.set_xlim(1e-6, 1.5)
    ax.set_yticks(list(y))
    ax.set_yticklabels([k for k, _ in tests], fontsize='small')
    ax.invert_yaxis()
    ax.set_xlabel(t['ax.22.y'])
    ax.set_title(t['ax.22'], fontsize='medium')
    ax.legend(fontsize='x-small', loc='lower left')
    ax.grid(True, axis='x', alpha=0.3)


def _draw90b(ax, rep, t):
    r = rep['90b']
    w = r.get('sample_bits', 1) if 'estimators_original' in r else 1
    groups = []
    if 'estimators' in r:
        groups.append((t['bitstring'], r['estimators'], 1.0))
    else:
        groups.append((t['bitstring'], r['estimators_bitstring'], 1.0))
        groups.append((t['original'], r['estimators_original'], 1.0 / w))
    names = list(groups[0][1].keys())
    for g in groups[1:]:
        names += [k for k in g[1] if k not in names]
    x = range(len(names))
    width = 0.8 / len(groups)
    hatch = ['', '//']
    for j, (lab, est, sc) in enumerate(groups):
        vals = [est[k] * sc if est.get(k) is not None else float('nan') for k in names]
        ax.bar([i + (j - (len(groups) - 1) / 2) * width for i in x], vals, width, label=lab,
               hatch=hatch[j % 2], edgecolor='0.2', linewidth=0.5)
    hmin = r.get('h_min_per_bit', r['h_min'])
    ax.axhline(hmin, ls='--', lw=1, color='0.2', label='%s = %.4f' % (t['hmin'], hmin))
    ax.set_xticks(list(x))
    ax.set_xticklabels([k.split(' (')[0] for k in names], rotation=45, ha='right', fontsize='small')
    lo = min(v * sc for _, est, sc in groups for v in est.values() if v is not None)
    ax.set_ylim(max(0.0, lo - 0.1), 1.02)
    ax.set_ylabel(t['ax.90b.y'])
    ax.set_title(t['ax.90b'], fontsize='medium')
    ax.legend(fontsize='x-small', loc='lower right')
    ax.grid(True, axis='y', alpha=0.3)


def _draw_online(ax, rep, t):
    r = rep['online']
    s = r['AIS31_scenario_I']
    oa = s['observed_alarms']
    n_suite = s.get('suites_run', 0)
    p12 = s.get('P_alarm_ER12_per_suite_iid_measured_p')
    names = ['RCT', 'APT', 'AIS\nER1, ER2', 'AIS\nER3']
    obs = [r['RCT']['observed_alarms'], r['APT']['observed_alarms'],
           oa.get('ER1a', 0) + oa.get('ER1b', 0) + oa.get('ER2', 0), oa.get('ER3', 0)]
    iid = [r['RCT']['expected_iid_measured_p'], r['APT']['expected_iid_measured_p'],
           p12 * n_suite if p12 is not None else None, None]
    worst = [r['RCT'].get('expected_worst_case_claim'), r['APT'].get('expected_worst_case_claim'), None, None]
    floor = 1e-9
    x = list(range(len(names)))
    ax.bar([i - 0.2 for i in x], [max(float(v), floor) if v else 0 for v in iid], 0.4,
           label=t['expected'], hatch='//', color='white', edgecolor='0.2', linewidth=0.5)
    ax.bar([i + 0.2 for i in x], [max(float(v), floor) if v else 0 for v in worst], 0.4,
           label=t['worst'], color='0.6', edgecolor='0.2', linewidth=0.5)
    ax.set_yscale('log')
    ax.set_ylim(floor, 1e6)
    ax.set_xticks(x)
    ax.set_xticklabels(['%s\n(%s)' % (nm, t['obs_n'] % n) for nm, n in zip(names, obs)], fontsize='x-small')
    ax.set_ylabel(t['ax.online.ylog'])
    ax.set_title(t['ax.online'], fontsize='medium')
    ax.legend(fontsize='x-small', loc='upper right')
    ax.grid(True, axis='y', alpha=0.3)


def _draw_time(ax, rep, t):
    rows = [(n, v) for n, v in run_times(rep) if v >= 0.05]
    y = range(len(rows))
    ax.barh(list(y), [v for _, v in rows], edgecolor='0.2', linewidth=0.5)
    for i, (_, v) in enumerate(rows):
        ax.text(v, i, ' %.1f' % v, va='center', fontsize='small')
    ax.set_yticks(list(y))
    ax.set_yticklabels([n for n, _ in rows], fontsize='small')
    ax.invert_yaxis()
    ax.set_xlabel(t['ax.time.x'])
    ax.set_title(t['ax.time'], fontsize='medium')
    ax.margins(x=0.2)
    ax.grid(True, axis='x', alpha=0.3)
