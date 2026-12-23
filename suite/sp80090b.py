#!/usr/bin/env python3
"""SP 800-90B min-entropy estimators of the non-IID track, on a byte stream.

Implemented from section 6.3 of SP 800-90B:

  6.3.1  Most Common Value           bytes and bits
  6.3.2  Collision                   bits
  6.3.3  Markov                      bits
  6.3.5  t-Tuple                     bytes
  6.3.6  Longest Repeated Substring  bytes

t_tuple() and lrs() pack each tuple into an int64, which limits the tuple
length to 63 symbols.  That is enough for bytes, but not for binary data,
where ea_non_iid can find t in the hundreds.  Use suffix_est.py for binary
data.  The complete set of ten estimators, bit-exact with ea_non_iid, is in
sp80090b_ref.py, which reuses the functions of this module.

The chi-square tests of the IID track (5.2.1, 5.2.2) are also included.  Run
as a script, the module tests itself on os.urandom, which must give close to
8 bits per byte.
"""
import numpy as np
from scipy.stats import chi2 as chi2dist

Z = 2.576                       # 99 % one-sided


def _upper(p, n):
    return min(1.0, p + Z * np.sqrt(p * (1.0 - p) / (n - 1)))


# ------------------------------------------------------------------ 6.3.1 MCV
def mcv(x, alphabet):
    n = len(x)
    c = np.bincount(x, minlength=alphabet)
    return -np.log2(_upper(c.max() / n, n))


# ------------------------------------------------------------- 6.3.2 collision
def collision_bits(b):
    """For binary data the collision time is 2 or 3, and E[t] = 2 + 2pq."""
    t = []
    i = 0
    n = len(b)
    while i + 1 < n:
        if b[i] == b[i + 1]:
            t.append(2)
            i += 2
        else:
            if i + 2 >= n:
                break
            t.append(3)
            i += 3
    t = np.asarray(t, dtype=np.float64)
    v = len(t)
    xbar = t.mean()
    sigma = t.std(ddof=1)
    xprime = xbar - Z * sigma / np.sqrt(v)
    disc = 5.0 - 2.0 * xprime
    if disc < 0:
        return 1.0
    p = 0.5 * (1.0 + np.sqrt(disc))
    p = min(max(p, 0.5), 1.0)
    return -np.log2(p)


# ---------------------------------------------------------------- 6.3.3 Markov
def markov_bits(b, chain=128):
    n = len(b)
    c = np.zeros((2, 2))
    idx = b[:-1].astype(np.int64) * 2 + b[1:].astype(np.int64)
    cnt = np.bincount(idx, minlength=4).reshape(2, 2)
    p0 = (b == 0).sum() / n
    p = np.zeros((2, 2))
    for i in (0, 1):
        tot = cnt[i].sum()
        if tot == 0:
            p[i] = [0.5, 0.5]
        else:
            p[i, 0] = min(1.0, cnt[i, 0] / tot + Z * np.sqrt(
                (cnt[i, 0] / tot) * (1 - cnt[i, 0] / tot) / tot))
            p[i, 1] = min(1.0, cnt[i, 1] / tot + Z * np.sqrt(
                (cnt[i, 1] / tot) * (1 - cnt[i, 1] / tot) / tot))
    p0u = min(1.0, p0 + Z * np.sqrt(p0 * (1 - p0) / n))
    best = np.array([p0u, 1.0 - p0 + Z * np.sqrt(p0 * (1 - p0) / n)])
    best = np.minimum(best, 1.0)
    for _ in range(chain - 1):
        nxt = np.array([max(best[0] * p[0, 0], best[1] * p[1, 0]),
                        max(best[0] * p[0, 1], best[1] * p[1, 1])])
        best = nxt
    pmax = best.max()
    return min(1.0, -np.log2(pmax) / chain)


# --------------------------------------------------------------- 6.3.5 t-tuple
def _tuple_codes(x, t, alphabet):
    n = len(x) - t + 1
    v = np.zeros(n, dtype=np.int64)
    for i in range(t):
        v = v * alphabet + x[i:i + n]
    return v


def t_tuple(x, alphabet, tmax=None, thresh=35):
    """6.3.5.  Returns (h, t), or (None, t) if the search did not converge.

    The search must reach a length t at which the most common tuple occurs fewer
    than `thresh` times.  A search stopped earlier returns the estimate for a
    shorter tuple, which is too high.  Tuples are packed into an int64, so for
    binary data t cannot exceed 63.  If the search has not converged by then,
    the result is None.
    """
    n = len(x)
    if tmax is None:
        tmax = int(np.floor(63.0 / np.log2(alphabet)))
    best = 0.0
    t = 0
    converged = False
    for tt in range(1, tmax + 1):
        v = _tuple_codes(x, tt, alphabet)
        _, cnt = np.unique(v, return_counts=True)
        q = cnt.max()
        if q < thresh:
            converged = True
            break
        t = tt
        p = (q / (n - tt + 1)) ** (1.0 / tt)
        best = max(best, p)
    if t == 0:
        return None, 0
    if not converged:
        return None, t
    return -np.log2(_upper(best, n)), t


# -------------------------------------------------------------------- 6.3.6 LRS
def lrs(x, alphabet, u_start, vmax=None):
    """6.3.6.  Returns (h, v), or (None, v) if the search did not converge.

    As in t_tuple, the search must end because no tuple of length v repeats,
    not because a length limit was reached.
    """
    n = len(x)
    if vmax is None:
        vmax = int(np.floor(63.0 / np.log2(alphabet)))
    if u_start > vmax:
        return None, 0
    best = 0.0
    used = 0
    converged = False
    for i in range(u_start, vmax + 1):
        v = _tuple_codes(x, i, alphabet)
        _, cnt = np.unique(v, return_counts=True)
        rep = cnt[cnt > 1]
        if len(rep) == 0:
            converged = True
            break
        used = i
        m = len(v)
        num = (rep * (rep - 1) / 2.0).sum()
        den = m * (m - 1) / 2.0
        pi = (num / den) ** (1.0 / i)
        best = max(best, pi)
    if used == 0:
        return None, 0
    if not converged:
        return None, used
    return -np.log2(_upper(best, n)), used


# ----------------------------------------------------------------- the IID track
def iid_chi2(x, alphabet=256):
    n = len(x)
    c = np.bincount(x, minlength=alphabet).astype(np.float64)
    keep = c >= 5
    exp = n / alphabet
    stat = (((c[keep] - exp) ** 2) / exp).sum()
    df = keep.sum() - 1
    gof = float(chi2dist.sf(stat, df))

    pairs = x[:len(x) // 2 * 2].reshape(-1, 2)
    idx = pairs[:, 0].astype(np.int64) * alphabet + pairs[:, 1]
    obs = np.bincount(idx, minlength=alphabet * alphabet).astype(np.float64)
    p = c / n
    expp = (np.outer(p, p) * len(pairs)).ravel()
    keep = expp >= 5
    if keep.sum() > 1:
        stat2 = (((obs[keep] - expp[keep]) ** 2) / expp[keep]).sum()
        ind = float(chi2dist.sf(stat2, keep.sum() - alphabet))
    else:
        ind = float("nan")
    return ind, gof


# ---------------------------------------------------------------------- driver
def assess(name, data, nbytes=1000000, quiet=False):
    x = np.frombuffer(data, dtype=np.uint8)[:nbytes]
    b = np.unpackbits(x)

    res = {}
    res["MCV (bytes)"] = float(mcv(x, 256))
    res["MCV (bits) x8"] = float(mcv(b, 2) * 8)
    res["Collision (bits) x8"] = float(collision_bits(b) * 8)
    res["Markov (bits) x8"] = float(markov_bits(b) * 8)
    h, t = t_tuple(x, 256)
    res["t-Tuple (bytes)"] = float(h) if h is not None else None
    h2, u = lrs(x, 256, max(t + 1, 2))
    res["LRS (bytes)"] = float(h2) if h2 is not None else None

    vals = [v for v in res.values() if v is not None]
    hmin = min(vals)
    ind, gof = iid_chi2(x)

    if not quiet:
        for k, v in res.items():
            print("    %-24s %s" % (k, "n/a" if v is None else "%.4f" % v))
        # Five of the ten estimators of 6.3, so the minimum is an upper bound.
        print("    %-24s %.4f bits per byte" % ("min over 5 of 10", hmin))
        print("    Upper bound from five of the ten estimators of 6.3.")
        print("    sp80090b_ref.assess() runs all ten.")
        print("    %-24s independence p = %.3g, goodness of fit p = %.3g"
              % ("IID chi-square", ind, gof))
    return hmin, res


if __name__ == "__main__":
    import os
    print("SP800-90B self-test on os.urandom (1 MB)")
    assess("control", os.urandom(1000000))
