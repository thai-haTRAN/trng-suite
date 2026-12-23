"""Effect of the STS class probabilities on the SP 800-22 verdicts for an ideal source.

The class counts of an ideal source are Multinomial(N, pi_exact), since the
blocks are disjoint.  For each table (STS and exact) the script estimates by
Monte Carlo
  r   = P(p < 0.01) for one sequence of 10^6 bits,
  q_k = P(p in bin k), k = 0..9 (second-level histogram),
and evaluates the two second-level rules of SP 800-22 at m = 1000 sequences:
the proportion rule (exact binomial) and the uniformity rule (chi-square on
10 bins, fail if P_T < 1e-4, Monte Carlo).
"""
import sys, json, math, numpy as np
from scipy.special import gammaincc
from scipy.stats import binom
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'suite'))
import sp80022_fix as F, sp80022_ref as R

LR_STS = [0.0882, 0.2092, 0.2483, 0.1933, 0.1208, 0.0675, 0.0727]
M, m = 1032, 9
eta = (M - m + 1) / 2.0 ** m / 2.0
OT_STS = [R._Pr(i, eta) for i in range(5)]; OT_STS.append(1 - sum(OT_STS))
CASES = {'longest_run': (100, 6, np.array(F.PI_LONGEST), np.array(LR_STS)),
         'overlapping_template': (968, 5, np.array(F.PI_OVERLAP), np.array(OT_STS))}
rng = np.random.default_rng(20261203)
REPS, CH = 10_000_000, 1_000_000
mseq = 1000
res = {}
for name, (N, K, pex, psts) in CASES.items():
    out = {}
    hist = {'sts': np.zeros(10), 'exact': np.zeros(10)}
    rej = {'sts': 0, 'exact': 0}
    for _ in range(REPS // CH):
        v = rng.multinomial(N, pex, size=CH)
        for tag, pt in (('sts', psts), ('exact', pex)):
            chi = (((v - N * pt) ** 2) / (N * pt)).sum(axis=1)
            p = gammaincc(K / 2.0, chi / 2.0)
            rej[tag] += int((p < 0.01).sum())
            hist[tag] += np.bincount(np.minimum((p * 10).astype(int), 9), minlength=10)
    for tag in ('sts', 'exact'):
        r = rej[tag] / REPS
        q = hist[tag] / REPS
        lo = 0.99 - 3 * math.sqrt(0.99 * 0.01 / mseq); hi = 0.99 + 3 * math.sqrt(0.99 * 0.01 / mseq)
        kpass = np.arange(mseq + 1)
        ok = (kpass / mseq >= lo) & (kpass / mseq <= hi)
        prop_fail = float(1 - binom.pmf(kpass[ok], mseq, 1 - r).sum())
        c = rng.multinomial(mseq, q, size=200_000)
        T = ((c - mseq / 10) ** 2 / (mseq / 10)).sum(axis=1)
        PT = gammaincc(9 / 2.0, T / 2.0)
        unif_fail = float((PT < 1e-4).mean())
        out[tag] = {'reject_rate_alpha_0.01': r, 'se': math.sqrt(r * (1 - r) / REPS),
                    'bins': q.round(6).tolist(), 'proportion_fail_m1000': prop_fail,
                    'uniformity_fail_m1000': unif_fail}
    out['pi_sts'] = psts.tolist(); out['pi_exact'] = pex.tolist()
    res[name] = out
    print(name, json.dumps({t: {k: out[t][k] for k in ('reject_rate_alpha_0.01', 'proportion_fail_m1000', 'uniformity_fail_m1000')} for t in ('sts', 'exact')}), flush=True)
json.dump(res, open('sts_tables.json', 'w'), indent=1)
