#!/usr/bin/env python3
"""ais31_online.py - effectiveness of an online test scheme, AIS 31 v3.0 sec. 5.5.

WHY

AIS 31 par. 1301: "If the developer cannot (at least approximately) determine
the failure probabilities for the relevant parameters in A_real and A_bad,
there is a lack of evidence whether Requirement PTG.2.4 (resp. PTG.3.7) is
indeed fulfilled ... Then, the PTRNG cannot be certified."  This module
computes those failure probabilities for the online test scheme of
sec. 5.5.2, with the chi^2 test on 4-bit words (poker test) as basic test and
an iid B(1, p) model of the raw random bits.

WHAT IS COMPUTED, AND HOW

    poker_pmf(m, p)        EXACT distribution of the basic test value C for a
                           sample of m bits.  The 16 word counts are
                           multinomial; they are expanded one cell at a time
                           as conditional binomials, keeping the running sum
                           of squared counts (dynamic programming).  AIS 31
                           estimates the same distribution by simulation with
                           Ns = 10^6 samples (par. 1305, Tables 10 and 11).
    poker_moments(m, p)    EXACT E(C) and sd(C) from multinomial factorial
                           moments in rational arithmetic; any m, incl. 2^20.
    poker_sample(m, p, Ns) the simulation AIS 31 describes, for comparison.
    e_k(q, k)              expected number of basic tests until k consecutive
                           failures, linear equations (5.185)-(5.187).
    suite_alarm(...)       probability of a noise alarm by (ER 1a), (ER 1b) or
                           (ER 2) within one online test suite of N basic tests:
                           the homogeneous Markov chain of par. 1332 with an
                           absorbing alarm state, iterated N times.  Exact,
                           given the pmf of C.
    er3_alarm(...)         probability of a noise alarm by (ER 3), the basic
                           test on all N*m bits of a suite.  Simulated (the
                           exact pmf is out of reach for 2^18 words).

ROUNDING OF THE HISTORY VALUES

par. 1317 says the history values are "rounded to t binary digits after the
binary point" but does not state the tie rule.  suite_alarm() therefore takes
the rounding mode as the parameter ROUNDING (default 'half_even').

The decision rules follow par. 1323 literally:
    (ER 1a) c_j > x_a                         -> alarm
    (ER 1b) c_(j-k+1) .. c_j all > x_b        -> alarm
    (ER 2)  h_j = (1-beta) h_(j-1) + beta c_j outside [u, v] -> alarm
    (ER 3)  after N basic tests without alarm: C_total > x_total -> alarm
h_0 = E(C) of an ideal RNG = 15 exactly for every m (poker test).
"""
from fractions import Fraction
from math import comb

import numpy as np
from scipy.stats import binom

WORDS = 16


def _cell_probs(p):
    """P(4-bit word = w) for iid B(1, p) bits; w in 0..15."""
    p = float(p)
    return np.array([p ** bin(w).count('1') * (1 - p) ** (4 - bin(w).count('1'))
                     for w in range(WORDS)])


# ------------------------------------------------------------ exact pmf of C
def poker_pmf(m, p, c_max=None):
    """Exact pmf of the poker test value C on m bits under iid B(1, p).

    Returns (c, prob, tail): c the attainable values of C up to c_max, prob
    their probabilities, tail = P(C > c_max).  With c_max None the whole
    distribution is returned (tail 0).
    C = 16/n * S - n with n = m/4 words and S the sum of squared counts.
    """
    n = m // 4
    pi = _cell_probs(p)
    s_cap = n * n + 1 if c_max is None else int(np.floor((c_max + n) * n / 16.0)) + 1
    # A[r, s]: probability that r words are still to be placed and the squared
    # counts so far sum to s; s == s_cap collects everything beyond the cap.
    A = np.zeros((n + 1, s_cap + 1))
    A[n, 0] = 1.0
    rest = 1.0
    for i in range(WORDS):
        q = pi[i] / rest if rest > 0 else 0.0
        q = min(max(q, 0.0), 1.0)
        B = np.zeros_like(A)
        for r in range(n + 1):
            row = A[r]
            if not row.any():
                continue
            if i == WORDS - 1:                        # the last cell takes the rest
                f = r
                pf = np.zeros(r + 1)
                pf[r] = 1.0
                fs = [f]
            else:
                pf = binom.pmf(np.arange(r + 1), r, q)
                fs = np.flatnonzero(pf > 0)
            for f in fs:
                w = pf[f]
                sh = f * f
                dst = B[r - f]
                if sh < s_cap:
                    dst[sh:s_cap] += w * row[:s_cap - sh]
                    dst[s_cap] += w * (row[s_cap - sh:s_cap].sum() + row[s_cap])
                else:
                    dst[s_cap] += w * row.sum()
        A = B
        rest -= pi[i]
    dist = A[0]
    s = np.arange(s_cap)
    keep = dist[:s_cap] > 0
    c = 16.0 * s[keep] / n - n
    return c, dist[:s_cap][keep], float(dist[s_cap])


def poker_tail(m, p, x):
    """Exact P(C > x)."""
    c, pr, tail = poker_pmf(m, p, c_max=x)
    return tail + float(pr[c > x].sum())


# ------------------------------------------------- exact moments, any m
def _ff(n, k):
    out = 1
    for j in range(k):
        out *= (n - j)
    return out


def poker_moments(m, p):
    """Exact E(C), sd(C) for the poker test on m bits, iid B(1, p)."""
    n = m // 4
    p = Fraction(p)
    pi = [p ** bin(w).count('1') * (1 - p) ** (4 - bin(w).count('1')) for w in range(WORDS)]
    ES = sum(_ff(n, 2) * a * a + n * a for a in pi)
    # E X^4 = n(4) a^4 + 6 n(3) a^3 + 7 n(2) a^2 + n a
    E4 = sum(_ff(n, 4) * a ** 4 + 6 * _ff(n, 3) * a ** 3 + 7 * _ff(n, 2) * a ** 2 + n * a for a in pi)
    cross = 0
    for i, a in enumerate(pi):
        for j, b in enumerate(pi):
            if i != j:
                cross += (_ff(n, 4) * a * a * b * b + _ff(n, 3) * (a * a * b + a * b * b)
                          + _ff(n, 2) * a * b)
    VS = E4 + cross - ES * ES
    EC = Fraction(16, n) * ES - n
    VC = Fraction(256, n * n) * VS
    return float(EC), float(VC) ** 0.5


# ------------------------------------------------------------- simulation
def poker_sample(m, p, Ns, rng):
    """Ns simulated poker test values, as AIS 31 par. 1307 does it."""
    n = m // 4
    f = rng.multinomial(n, _cell_probs(p), size=Ns).astype(np.float64)
    return 16.0 / n * (f * f).sum(axis=1) - n


# --------------------------------------------- expected time to k failures
def e_k(q, k):
    """(5.185)-(5.187): expected number of basic tests until k consecutive
    failures, each with probability q.  Solved as written, as a linear system."""
    A = np.zeros((k + 1, k + 1))
    rhs = np.ones(k + 1)
    A[0, 0], A[0, 1] = q, -q
    for j in range(1, k):
        A[j, 0], A[j, j], A[j, j + 1] = q - 1, 1.0, -q
    A[k, k] = 1.0
    rhs[k] = 0.0
    return float(np.linalg.solve(A, rhs)[0])


def e_k_closed(q, k):
    """Closed form of e_k(0): sum_{j=1..k} q^-j  (= (q^(k-1)+...+1)/q^k)."""
    return sum(q ** -j for j in range(1, k + 1))


# --------------------------------------------- Markov chain, ER 1a/1b/2
ROUNDING = ('half_even', 'half_down', 'half_up', 'floor')


def _round(x, t, mode):
    """Round to t binary digits after the point.  AIS 31 par. 1317 does not
    say how; the four readings are kept so that their effect can be shown.
    Ties are frequent: h is a multiple of 2^-t and beta*c of 2^-t/(n/16)."""
    g = np.asarray(x, dtype=np.float64) * (1 << t)
    if mode == 'half_even':
        g = np.round(g)
    elif mode == 'half_down':
        g = np.ceil(g - 0.5)
    elif mode == 'half_up':
        g = np.floor(g + 0.5)
    elif mode == 'floor':
        g = np.floor(g)
    else:
        raise ValueError(mode)
    return g / (1 << t)


def suite_alarm(c, prob, tail_above_xa, N, k, beta, t, xa, xb, u, v, h0=15.0,
                rounding='half_even', curve=False):
    """P(noise alarm by ER 1a, 1b or 2 within N basic tests), exact for the
    given pmf of C.  tail_above_xa = P(C > max(c)) mass not in (c, prob),
    counted as ER 1a alarms (the pmf passed in should reach at least xa).
    With curve=True the cumulative alarm probability after each step is
    returned as well."""
    c = np.asarray(c, dtype=np.float64)
    prob = np.asarray(prob, dtype=np.float64)
    a_alarm = tail_above_xa + prob[c > xa].sum()          # ER 1a
    ok = c <= xa
    c, prob = c[ok], prob[ok]
    over = c > xb
    G = int(round((v - u) * (1 << t))) + 1                 # history grid u..v
    S = G * k
    ALARM = S
    P = np.zeros((S + 1, S + 1))
    P[ALARM, ALARM] = 1.0
    hs = u + np.arange(G) / (1 << t)
    for gi, h in enumerate(hs):
        hn = _round((1 - beta) * h + beta * c, t, rounding)
        inside = (hn >= u - 1e-12) & (hn <= v + 1e-12)
        gn = np.rint((hn - u) * (1 << t)).astype(int)
        for i in range(k):
            src = gi * k + i
            P[src, ALARM] += a_alarm
            inew = np.where(over, i + 1, 0)
            dead = (~inside) | (inew >= k)                 # ER 2 or ER 1b
            P[src, ALARM] += prob[dead].sum()
            live = ~dead
            np.add.at(P[src], gn[live] * k + inew[live], prob[live])
    x = np.zeros(S + 1)
    g0 = int(round((_round(np.array([h0]), t, rounding)[0] - u) * (1 << t)))
    x[g0 * k + 0] = 1.0
    hist = []
    for _ in range(N):
        x = x @ P
        if curve:
            hist.append(x[ALARM])
    return (float(x[ALARM]), np.array(hist)) if curve else float(x[ALARM])


def er3_alarm(m, N, p, x_total, Ns, rng):
    """P(C_total > x_total) for the basic test on N*m bits (simulated)."""
    return float((poker_sample(m * N, p, Ns, rng) > x_total).mean())


# --------------------------------------------- par. 1298, exact for p = 1/2
def tail_exact_uniform(m, x):
    """Exact P(C > x) for an ideal RNG, poker test on m bits, as a Fraction.

    Independent of poker_pmf(): integer arithmetic over the multinomial
    coefficients (sum of n!/prod f_i! over all count vectors), with the sum of
    squares capped just above the threshold.  Used for par. 1298."""
    n = m // 4
    s_lim = (x + n) * n / 16.0                     # C > x  <=>  S > s_lim
    cap = int(np.floor(s_lim)) + 1                 # index cap = "S > s_lim"
    D = [[0] * (cap + 1) for _ in range(n + 1)]    # D[r][s], r words placed
    D[0][0] = 1
    for _ in range(WORDS):
        E = [[0] * (cap + 1) for _ in range(n + 1)]
        for r in range(n + 1):
            row = D[r]
            if not any(row):
                continue
            for f in range(n - r + 1):
                cf = comb(n - r, f)
                sh = f * f
                dst = E[r + f]
                if sh <= cap - 1:
                    for s_ in range(cap - sh):
                        w = row[s_]
                        if w:
                            dst[s_ + sh] += w * cf
                    over = sum(row[cap - sh:cap]) + row[cap]
                else:
                    over = sum(row)
                if over:
                    dst[cap] += over * cf
        D = E
    return Fraction(D[n][cap], WORDS ** n)


# ------------------------------------------------- the scheme run on data
# AIS 31 v3.0 sec. 5.5.2, Scenario I: poker basic tests of m bits, N tests per
# suite, rules ER1a (C > xa), ER1b (k consecutive C > xb), ER2 (smoothed value
# outside [u, v]) and ER3 (poker over the whole suite > xt).
SCENARIO_I = dict(m=1024, N=1024, k=5, beta=1 / 32, t=5, xa=75.0, xb=34.0,
                  u=11.0, v=20.5, xt=150.0)


def run_scheme(bits, S=SCENARIO_I, rounding="half_even"):
    """Run the online scheme on a 0/1 array.

    A suite stops at its first ER1 or ER2 alarm, and the next suite starts
    after the failing basic test.  Returns (alarms, suites started, basic
    tests run).
    """
    b = np.asarray(bits, dtype=np.int64)
    m, N = S["m"], S["N"]
    nb = b.size // m
    alarms = {"ER1a": 0, "ER1b": 0, "ER2": 0, "ER3": 0}
    suites = tests = j = 0
    while j + N <= nb:
        h, run, alarm = 15.0, 0, None
        tot = np.zeros(16, dtype=np.int64)
        for i in range(N):
            blk = b[(j + i) * m:(j + i + 1) * m]
            w = 8 * blk[0::4] + 4 * blk[1::4] + 2 * blk[2::4] + blk[3::4]
            f = np.bincount(w, minlength=16)
            tests += 1
            tot += f
            n = m // 4
            c = 16.0 / n * float((f * f).sum()) - n
            if c > S["xa"]:
                alarm = "ER1a"
                break
            run = run + 1 if c > S["xb"] else 0
            if run >= S["k"]:
                alarm = "ER1b"
                break
            h = float(_round((1 - S["beta"]) * h + S["beta"] * c, S["t"], rounding))
            if not (S["u"] <= h <= S["v"]):
                alarm = "ER2"
                break
        if alarm is None:
            nt = N * (m // 4)
            if 16.0 / nt * float((tot * tot).sum()) - nt > S["xt"]:
                alarm = "ER3"
        if alarm:
            alarms[alarm] += 1
            j += i + 1 if alarm != "ER3" else N
        else:
            j += N
        suites += 1
    return alarms, suites, tests
