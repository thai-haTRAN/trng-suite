#!/usr/bin/env python3
"""verify_health.py - SP 800-90B RCT and APT: published numbers first, then
the false-alarm and detection probabilities the standard does not state.

    python verify_health.py           about 10 s

A  Reproduces SP 800-90B sec. 4.4: the RCT example (H = 2 -> C = 11), the
   8-bit example (C = 6, false positive about once per 10^12 samples, and
   about 10^6 samples to notice a fall to 4 bits) and the ten APT cutoffs of
   Table 2.  Note: the 8-bit example gives C = 6, which needs alpha = 2^-40;
   with the alpha = 2^-20 assumed for "all the calculations in the rest of
   this section" the formula gives C = 4.
B  True false-alarm rate of each Table 2 cutoff on the worst-case source of
   that min-entropy (one symbol with P = 2^-H): per APT window, and mean
   samples between RCT alarms, against the nominal alpha = 2^-20.
C  Sec. 4.5 criterion (b) applied to RCT and APT themselves: the most likely
   symbol rises from 2^-H to 2^-(H/2); probability of detection within
   50 000 samples (required of a replacement test: >= 50 %).
D  AIS 31 par. 829 example, binary Markov chain P(1|0) = P(0|1) = 0.1:
   balanced bits, conditional Shannon entropy 0.469.  RCT and APT set up for
   a claimed H = 1 and H = 0.5.
E  Two published configurations from Refs: QPP-RNG (Vrana et al. 2025,
   8-bit samples, H = 7.86, APT cutoffs 13 to 16) and the FPGA tests of
   Fabrello et al. 2025 (4-bit symbols, H = 4, RCT cutoff C = 6).

FINDINGS ON 2026-11-10 (verify_health_2026-11-10.txt)

* Every published number of 4.4 is reproduced (the 8-bit example at
  alpha = 2^-40, see A).
* APT: the cutoff is computed from Binom(W, 2^-H) but the test counts the
  first sample plus Binom(W-1).  For non-binary H = 8 (C = 13) the design
  probability is 1.9e-7 while the test fails an 8-bit ideal source with
  probability 1.22e-6 per window, 1.28 x 2^-20, above the nominal alpha.
  Binary H = 1 gives 1.01 x 2^-20, also just above alpha; the other eight stay below (0.08 to 0.77 x 2^-20).
* RCT: the true false-alarm rate is 2^21 to 2^24 samples between alarms,
  2 to 16 times rarer than the nominal 2^-20 per sample (the formula is a
  bound).
* 4.5(b) applied to the approved tests: APT detects within 50 000 samples
  with probability >= 0.998 in all ten rows; RCT alone reaches only 0.512 at
  non-binary H = 8 and 0.953 at binary H = 0.2.
* AIS 31 par. 829 Markov chain (P(1|0) = P(0|1) = 0.1, balanced bits): APT
  with a claimed H = 0.5 alarms with probability 1.1e-9 per window, i.e. it
  does not see the dependence; RCT alarms every 73 (H = 1) or 668 (H = 0.5)
  samples.  An online test must be chosen for the stochastic model.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import sp90b_health as S  # noqa: E402

TABLE2 = {'binary': (1024, 2, [(0.2, 941), (0.4, 840), (0.6, 748), (0.8, 664), (1.0, 589)]),
          'non-binary': (512, 256, [(0.5, 410), (1.0, 311), (2.0, 177), (4.0, 62), (8.0, 13)])}


def part_a():
    print('A  SP 800-90B sec. 4.4, published numbers')
    ok = True
    c = S.rct_cutoff(2.0)
    ok &= c == 11
    print('   RCT, H = 2, alpha = 2^-20:  C = %d   (4.4.1: 11)' % c)
    c20, c40 = S.rct_cutoff(8.0, 20), S.rct_cutoff(8.0, 40)
    t = S.rct_mean_time([(1 / 256, 256)], c40)
    print('   RCT, H = 8:  C = %d at alpha 2^-20, C = %d at 2^-40   (4.4.1 example: 6)' % (c20, c40))
    print('      mean samples to a false alarm, ideal 8-bit source, C = 6: %.2e   (text: about 10^12)' % t)
    t4 = S.rct_mean_time([(1 / 16, 16)], c40)
    print('      same test, source degraded to 4 bits: %.2e samples   (text: about one million)' % t4)
    ok &= c40 == 6 and 0.5e12 < t < 2e12 and 0.5e6 < t4 < 2e6
    print('   APT Table 2 (alpha = 2^-20)')
    for name, (W, K, rows) in TABLE2.items():
        got = [S.apt_cutoff(H, W) for H, _ in rows]
        ref = [c for _, c in rows]
        ok &= got == ref
        print('      %-10s W = %4d  ref %s   here %s   %s' % (name, W, ref, got, 'ok' if got == ref else 'DIFFERS'))
    print()
    return ok


def part_b():
    print('B  True false-alarm rates of the Table 2 cutoffs (worst-case source, P = 2^-H)')
    print('   %-10s %5s %6s %22s %26s' % ('', 'H', 'C_APT', 'P(APT alarm)/window', 'RCT: C, mean samples/alarm'))
    for name, (W, K, rows) in TABLE2.items():
        for H, C in rows:
            cl = S.iid_classes(H, K)
            pw = S.apt_window_alarm(cl, C, W)
            cr = S.rct_cutoff(H)
            tr = S.rct_mean_time(cl, cr)
            print('   %-10s %5.1f %6d %12.2e (%.2f x 2^-20) %6d %14.2e (2^%.1f)' % (
                name, H, C, pw, pw / 2 ** -20, cr, tr, __import__('math').log2(tr)))
    print()


def part_c():
    print('C  Sec. 4.5 criterion (b) for RCT and APT themselves:')
    print('   most likely symbol 2^-H -> 2^-(H/2); P(detect within 50 000 samples), required >= 0.50')
    print('   %-10s %5s %10s %10s %10s' % ('', 'H', 'P*', 'APT', 'RCT'))
    for name, (W, K, rows) in TABLE2.items():
        for H, C in rows:
            Pst = 2.0 ** -(H / 2)
            cl = S.iid_classes(H, K, degraded_to=Pst)
            pa = S.apt_alarm_within(S.apt_window_alarm(cl, C, W), W, 50000)
            pr = S.rct_alarm_within(cl, S.rct_cutoff(H), 50000)
            print('   %-10s %5.1f %10.4f %10.4f %10.4f' % (name, H, Pst, pa, pr))
    print()


def part_d():
    a = b = 0.1
    pi1, Hs, Hmin = S.markov2_entropy(a, b)
    print('D  AIS 31 par. 829: binary Markov chain, P(1|0) = P(0|1) = 0.1')
    print('   stationary P(1) = %.2f, Shannon entropy rate %.3f, min-entropy rate %.3f per bit' % (pi1, Hs, Hmin))
    for H in (1.0, 0.5):
        C_r, C_a = S.rct_cutoff(H), S.apt_cutoff(H, 1024)
        tr = S.rct_mean_time_markov2(a, b, C_r)
        pw = S.apt_window_alarm_markov2(a, b, C_a, 1024)
        print('   claimed H = %.1f: RCT C = %d -> alarm every %.3g samples on average;'
              ' APT C = %d -> P(alarm)/window %.2e' % (H, C_r, tr, C_a, pw))
    print('   (an iid source with H = 1 would give an RCT alarm every %.3g samples)\n'
          % S.rct_mean_time([(0.5, 1), (0.5, 1)], S.rct_cutoff(1.0)))


def part_e():
    print('E  Published configurations')
    H, W = 7.86, 512
    print('   QPP-RNG: 8-bit samples, H = %.2f, W = %d; 4.4.2 cutoff = %d' % (H, W, S.apt_cutoff(H, W)))
    for C in (13, 14, 15, 16):
        good = S.apt_window_alarm(S.iid_classes(H, 256), C, W)
        bad = S.apt_alarm_within(S.apt_window_alarm(S.iid_classes(H, 256, 2.0 ** -(H / 2)), C, W), W, 50000)
        print('      C = %d: false alarm/window (worst case) %.2e,  4.5(b) detection in 50 000 samples %.3f' % (C, good, bad))
    cl = S.iid_classes(4.0, 16)
    t = S.rct_mean_time(cl, 6)
    print('   Fabrello et al.: 4-bit symbols, H = 4, RCT C = 6: mean %.3g samples between false alarms'
          ' (= 2^%.1f; nominal alpha 2^-20 per sample)' % (t, __import__('math').log2(t)))
    print()


def main():
    ok = part_a()
    part_b()
    part_c()
    part_d()
    part_e()
    print('RESULT: %s' % ('published numbers reproduced' if ok else 'a published number DIFFERS'))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
