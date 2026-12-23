#!/usr/bin/env python3
"""cephes_ref.py - incomplete gamma function of NIST STS 2.1.2, ported line by line.

Every chi-square test in STS 2.1.2 ends in cephes_igamc() from src/cephes.c.
scipy.special.gammaincc() returns a slightly different double, so
sp80022_ref.py uses this port to reproduce the p-values of STS exactly.

cephes_igamc() is the less accurate of the two.  Its prefactor
ax = a*log(x) - x - lgam(a) subtracts terms of order a*log(a) to obtain a
result of order one, so the relative error of exp(ax) grows with a.  For
Block frequency with n = 10^6 and M = 128 (a = 3906), the error against a
50-digit reference is 1.6e-12 to 5.8e-12, against at most 1.5e-16 for scipy.
The tests with a large first argument are affected: Block frequency
(a = N/2), Serial (a = 2^(m-2)) and Approximate entropy (a = 2^(m-1)).
Tests with a <= 5 agree with scipy to 1e-16.

The 'ref' branch calls igamc() below and the 'fix' branch (sp80022_fix.py)
keeps scipy.

Every operation follows the C code in the same order.  math.log, math.exp and
math.sin come from the C library of the platform, the same as STS uses on
glibc.  With another C library the last bit of log() may differ.
"""
import math
import struct

MACHEP = 1.11022302462515654042E-16
MAXLOG = 7.09782712893383996732224E2
MAXNUM = 1.7976931348623158E308
PI = 3.14159265358979323846
MAXLGM = 2.556348e305
_BIG = 4.503599627370496e15
_BIGINV = 2.22044604925031308085e-16


def _tbl(shorts):
    """cephes stores its coefficients as IEEE doubles in 16-bit words, low word first."""
    out = []
    for i in range(0, len(shorts), 4):
        out.append(struct.unpack('<d', struct.pack('<4H', *shorts[i:i + 4]))[0])
    return out


# cephes.c lines 120-139
_A = _tbl([0x6661, 0x2733, 0x9850, 0x3f4a, 0xe943, 0xb580, 0x7fbd, 0xbf43,
           0x5ebb, 0x20dc, 0x019f, 0x3f4a, 0xa5a1, 0x16b0, 0xc16c, 0xbf66,
           0x554b, 0x5555, 0x5555, 0x3fb5])
_B = _tbl([0x6761, 0x8ff3, 0x8901, 0xc095, 0xb93e, 0x355b, 0xf234, 0xc0e2,
           0x89e5, 0xf890, 0x3d73, 0xc114, 0xdb51, 0xf994, 0xbc82, 0xc131,
           0xf20b, 0x0219, 0x4589, 0xc13a, 0x055e, 0x5418, 0x0c67, 0xc12a])
_C = _tbl([0x12b2, 0x1cf3, 0xfd0d, 0xc075, 0xd757, 0x7b89, 0xaa0d, 0xc0d0,
           0x4c9b, 0xb974, 0xeb84, 0xc10a, 0x0043, 0x7195, 0x6286, 0xc131,
           0xf34c, 0x892f, 0x5255, 0xc143, 0xe14a, 0x6a11, 0xce4b, 0xc13e])


def polevl(x, coef, N):
    ans = coef[0]
    for c in coef[1:N + 1]:
        ans = ans * x + c
    return ans


def p1evl(x, coef, N):
    ans = x + coef[0]
    for c in coef[1:N]:
        ans = ans * x + c
    return ans


def lgam(x):
    """cephes_lgam, cephes.c lines 142-227 (the sign, sgngam, is not needed here)."""
    if x < -34.0:
        q = -x
        w = lgam(q)
        p = math.floor(q)
        if p == q:
            return MAXNUM
        z = q - p
        if z > 0.5:
            p += 1.0
            z = p - q
        z = q * math.sin(PI * z)
        if z == 0.0:
            return MAXNUM
        return math.log(PI) - math.log(z) - w
    if x < 13.0:
        z = 1.0
        p = 0.0
        u = x
        while u >= 3.0:
            p -= 1.0
            u = x + p
            z *= u
        while u < 2.0:
            if u == 0.0:
                return MAXNUM
            z /= u
            p += 1.0
            u = x + p
        if z < 0.0:
            z = -z
        if u == 2.0:
            return math.log(z)
        p -= 2.0
        x = x + p
        p = x * polevl(x, _B, 5) / p1evl(x, _C, 6)
        return math.log(z) + p
    if x > MAXLGM:
        return MAXNUM
    q = (x - 0.5) * math.log(x) - x + math.log(math.sqrt(2 * PI))
    if x > 1.0e8:
        return q
    p = 1.0 / (x * x)
    if x >= 1000.0:
        q += ((7.9365079365079365079365e-4 * p
               - 2.7777777777777777777778e-3) * p
              + 0.0833333333333333333333) / x
    else:
        q += polevl(p, _A, 4) / x
    return q


def igam(a, x):
    """cephes_igam, cephes.c lines 76-111."""
    if x <= 0 or a <= 0:
        return 0.0
    if x > 1.0 and x > a:
        return 1.0 - igamc(a, x)
    ax = a * math.log(x) - x - lgam(a)
    if ax < -MAXLOG:
        return 0.0
    ax = math.exp(ax)
    r = a
    c = 1.0
    ans = 1.0
    while True:
        r += 1.0
        c *= x / r
        ans += c
        if not (c / ans > MACHEP):
            break
    return ans * ax / a


def igamc(a, x):
    """cephes_igamc, cephes.c lines 17-73."""
    a = float(a)
    x = float(x)
    if x <= 0 or a <= 0:
        return 1.0
    if x < 1.0 or x < a:
        return 1.0 - igam(a, x)
    ax = a * math.log(x) - x - lgam(a)
    if ax < -MAXLOG:
        return 0.0
    ax = math.exp(ax)
    y = 1.0 - a
    z = x + y + 1.0
    c = 0.0
    pkm2 = 1.0
    qkm2 = x
    pkm1 = x + 1.0
    qkm1 = z * x
    ans = pkm1 / qkm1
    while True:
        c += 1.0
        y += 1.0
        z += 2.0
        yc = y * c
        pk = pkm1 * z - pkm2 * yc
        qk = qkm1 * z - qkm2 * yc
        if qk != 0:
            r = pk / qk
            t = abs((ans - r) / r)
            ans = r
        else:
            t = 1.0
        pkm2 = pkm1
        pkm1 = pk
        qkm2 = qkm1
        qkm1 = qk
        if abs(pk) > _BIG:
            pkm2 *= _BIGINV
            pkm1 *= _BIGINV
            qkm2 *= _BIGINV
            qkm1 *= _BIGINV
        if not (t > MACHEP):
            break
    return ans * ax
