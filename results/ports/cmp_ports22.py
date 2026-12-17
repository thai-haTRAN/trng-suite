import json, glob, os, sys, numpy as np
T = ['Frequency','BlockFrequency','Runs','LongestRun','Rank','FFT','NonOverlappingTemplate','OverlappingTemplate',
     'Universal','LinearComplexity','Serial','ApproximateEntropy','CumulativeSums','RandomExcursions','RandomExcursionsVariant']
FILES = ['pi','e','sqrt2','sqrt3','sha1']
def sts(d, t):
    return [float(x) for x in open(f'/home/claude/stsout/{d}/{t}/results.txt').read().split()]
out = {}
for port in sys.argv[1:]:
    tot = dict(sts=0, within1e6=0, within1e15=0, missing=0)
    per = {}
    for t in T:
        row = dict(n_sts=0, n_port=0, maxd=0.0, ok6=0, ok15=0, note=set())
        for d in FILES:
            fn = f'acc_{port}_{d}.json'
            if not os.path.exists(fn): row['note'].add('no run'); continue
            r = json.load(open(fn))['tests'].get(t)
            s = sts(d, t)
            if t.startswith('RandomExcursions') and all(x == 0.0 for x in s):
                row['note'].add('%s not eligible in STS' % d); continue
            row['n_sts'] += len(s)
            p = r['p'][0] if r else None
            if r and r['err']: row['note'].add('error')
            if p is None: continue
            p = [x for x in p]
            row['n_port'] += len(p)
            if len(p) != len(s):
                row['note'].add('count %d vs %d' % (len(p), len(s)))
                k = min(len(p), len(s))   # compare leading values only
            else: k = len(s)
            if k:
                dd = np.abs(np.array(p[:k]) - np.array(s[:k]))
                dd = np.where(np.isnan(dd), 1.0, dd)
                row['maxd'] = max(row['maxd'], float(dd.max()))
                row['ok6'] += int((dd <= 1e-6).sum()); row['ok15'] += int((dd <= 1e-15).sum())
        row['note'] = '; '.join(sorted(row['note']))
        per[t] = row
        tot['sts'] += row['n_sts']; tot['within1e6'] += row['ok6']; tot['within1e15'] += row['ok15']
    out[port] = dict(total=tot, tests=per)
    print('==', port, tot)
    for t, r in per.items():
        print('  %-24s sts %4d port %4d  <=1e-6 %4d  <=1e-15 %4d  max %.1e  %s' % (t, r['n_sts'], r['n_port'], r['ok6'], r['ok15'], r['maxd'], r['note']))
json.dump(out, open('cmp_ports22.json', 'w'), indent=1)
