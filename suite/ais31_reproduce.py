"""Reproduce the AIS 31 numbers of the paper from the files in data/nist_90b and data/fpga.

NIST SP 800-90B sample files (Sec. 6.1, Table 6):
    truerand_4bit, truerand_8bit   T_irn passes
    biased-random-bytes, normal    T_irn fails, normal with chi2 = 3335.4 (T2)
                                   and 0.689 bit per bit (T3)
Raw bits of a ring-oscillator TRNG on an Arty A7 board (Sec. 6.2):
    P(1) = 0.5006, lag-one correlation -0.56, T1 passes, T2 to T4 fail,
    ER1a alarm in all 1086 basic poker tests of the AIS 31 scheme.
Checks of the AIS 31 part (Sec. 4.1):
    exact poker distribution sums to one and matches the closed-form moments,
    exact P(alarm by ER1a, ER1b or ER2) per suite of Scenario I is 0.0592 and
    0.8594 for P(1) = 0.525 and 0.530 (Table 12 of AIS 31: 0.0586, 0.8560).

Usage:  python suite/ais31_reproduce.py      (about 3 min)
"""
import hashlib
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ais31_online as O  # noqa: E402
import ais31_v3 as T  # noqa: E402

DATA = os.path.join(HERE, "..", "data")


def _path(name):
    """NIST sample files are in data/nist_90b, the FPGA file in data/fpga."""
    sub = "fpga" if name.startswith("fpga") else "nist_90b"
    return os.path.join(DATA, sub, name)

# file, bits per sample, sha256, expected T_irn values (T1, T2, T3, T4), verdict
TIRN = [
    ("truerand_4bit.bin", 4,
     "489bc841bb364ba86da70b1617138aef76b25dd9196ad669eef40c1441b6cb88",
     (10013, 15.8912, 0.99766, 0.99839), True),
    ("truerand_8bit.bin", 8,
     "c7e56911d2657fa9b6e86c03d4477474d6ec698691c5f32d3918ec513713e3c3",
     (9928, 11.3152, 0.99699, 0.99373), True),
    ("biased-random-bytes.bin", 8,
     "146bd7497d8e2d61a6e8559c9342ee79f6005a390ee4d776ba43500d00eb508d",
     (1888, 48168.0960, 0.05666, 0.06854), False),
    ("normal.bin", 8,
     "a70ce92a71b9b0c6dee80335ef570dea618631ee64cc735b033e9f402f14bc7d",
     (9896, 3335.4304, 0.68893, 0.99190), False),
    ("fpga_ro_arty_a7.bin", 8,
     "985cfd77b584c5efbb4e4629f7bf274904cbc39d6421d8658baa23461c5234ff",
     (10008, 5439.0656, 0.03514, 0.35619), False),
]


def load(name, w):
    raw = np.fromfile(_path(name), dtype=np.uint8)
    sh = np.arange(w - 1, -1, -1)
    return ((raw[:, None] >> sh) & 1).astype(np.int8).ravel()


def sha256(name):
    with open(_path(name), "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main():
    good = []
    print("%-24s %-7s %9s %11s %8s %8s  %s"
          % ("file", "T_irn", "T1", "T2", "T3", "T4", "match"))
    for name, w, h, exp, verdict in TIRN:
        if sha256(name) != h:
            print("%-24s wrong file (sha256 differs)" % name)
            good.append(False)
            continue
        ok, v = T.run_tirn(name, load(name, w), quiet=True)
        got = (v["t1"], v["t2"], v["t3"], v["t4"])
        same = (ok == verdict and got[0] == exp[0] and abs(got[1] - exp[1]) < 5e-5
                and abs(got[2] - exp[2]) < 5e-6 and abs(got[3] - exp[3]) < 5e-6)
        good.append(same)
        print("%-24s %-7s %9d %11.4f %8.5f %8.5f  %s"
              % (name, "pass" if ok else "fail", got[0], got[1], got[2], got[3],
                 "yes" if same else "NO"))

    b = load("fpga_ro_arty_a7.bin", 8).astype(float)
    p1 = b.mean()
    r1 = np.corrcoef(b[:-1], b[1:])[0, 1]
    al, suites, tests = O.run_scheme(b.astype(np.int64))
    same = (round(p1, 4) == 0.5006 and round(r1, 2) == -0.56
            and al == {"ER1a": 1086, "ER1b": 0, "ER2": 0, "ER3": 0} and tests == 1086)
    good.append(same)
    print("\nfpga_ro_arty_a7.bin: %d bits, P(1) = %.4f, lag-one correlation %.2f"
          % (b.size, p1, r1))
    print("AIS 31 Scenario I: %d suites, %d basic tests, alarms %s  match %s"
          % (suites, tests, al, "yes" if same else "NO"))
    c, pr, tail = O.poker_pmf(1024, 0.5)
    mean, sd = O.poker_moments(1024, 0.5)
    m2 = (pr * c).sum()
    s2 = np.sqrt((pr * (c - m2) ** 2).sum())
    same = abs(pr.sum() + tail - 1) < 1e-12 and abs(mean - m2) < 1e-9 and abs(sd - s2) < 1e-9
    good.append(same)
    print("\npoker pmf: sum %.15f, mean %.6f, sd %.6f  match %s"
          % (pr.sum() + tail, m2, s2, "yes" if same else "NO"))
    S = O.SCENARIO_I
    for p, exp, bsi in ((0.525, 0.0592, 0.05856), (0.530, 0.8594, 0.85597)):
        c, pr, tail = O.poker_pmf(S["m"], p)
        pa = O.suite_alarm(c, pr, tail, S["N"], S["k"], S["beta"], S["t"],
                           S["xa"], S["xb"], S["u"], S["v"])
        same = round(pa, 4) == exp
        good.append(same)
        print("Scenario I, P(1) = %.3f: P(alarm by ER1/ER2 per suite) = %.4f "
              "(Table 12 of AIS 31: %.5f)  match %s"
              % (p, pa, bsi, "yes" if same else "NO"))
    print("\n---- %s" % ("all numbers agree with the paper" if all(good)
                         else "SOME NUMBERS DIFFER"))
    sys.exit(0 if all(good) else 1)


if __name__ == "__main__":
    main()
