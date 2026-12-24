"""Compare T1 and T2 with the Java test suite of BSI (AIS 31, 2004), Sec. 4.1 of the paper.

The BSI code is not redistributed here. Download AIS_31_testsuit.zip from
https://www.bsi.bund.de/SharedDocs/Downloads/DE/BSI/Zertifizierung/Interpretationen/AIS_31_testsuit_zip.zip
(a copy is kept at https://github.com/mjosaarinen/ais31-testsuite-v1.0) and
unpack Evaluator.java. The script copies the methods test1() and test2() from
that file without change, compiles them with javac, and runs them on every
block of 20,000 bits of the five files in data/nist_90b and data/fpga.

Usage:  python verification/compare_bsi_java.py PATH/TO/Evaluator.java
Expected: 1508 blocks, T1 counts and all verdicts identical,
          largest difference of the T2 values 7.3e-12.
"""
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "suite"))
import ais31_v3 as T  # noqa: E402

DATA = os.path.join(HERE, "..", "data")


def _path(name):
    """NIST sample files are in data/nist_90b, the FPGA file in data/fpga."""
    sub = "fpga" if name.startswith("fpga") else "nist_90b"
    return os.path.join(DATA, sub, name)


FILES = [("truerand_4bit.bin", 4), ("truerand_8bit.bin", 8),
         ("biased-random-bytes.bin", 8), ("normal.bin", 8),
         ("fpga_ro_arty_a7.bin", 8)]

HARNESS = """import java.io.*;
public class BsiT12 {
    static class Stub { void kommentar(String s, boolean b, int l) { System.out.println(s); } }
    Stub evaluator = new Stub();
    static boolean geschwaetzig = true;
    byte[] BitFeldB = new byte[20000];
%s
%s
    public static void main(String[] a) throws IOException {
        byte[] all = java.nio.file.Files.readAllBytes(new File(a[0]).toPath());
        BsiT12 t = new BsiT12();
        for (int o = 0; o + 20000 <= all.length; o += 20000) {
            System.arraycopy(all, o, t.BitFeldB, 0, 20000);
            boolean ok1 = t.test1();
            boolean ok2 = t.test2();
            System.out.println("BLOCK " + ok1 + " " + ok2);
        }
    }
}
"""


def method(src, name):
    i = src.index("    boolean %s(){" % name)
    k, d = src.index("{", i), 0
    while True:
        d += {"{": 1, "}": -1}.get(src[k], 0)
        if d == 0:
            return src[i:k + 1]
        k += 1


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    src = open(sys.argv[1], encoding="latin-1").read()
    tmp = tempfile.mkdtemp()
    with open(os.path.join(tmp, "BsiT12.java"), "w", encoding="utf-8") as f:
        f.write(HARNESS % (method(src, "test1"), method(src, "test2")))
    subprocess.run(["javac", "-encoding", "UTF-8", "BsiT12.java"], cwd=tmp, check=True)
    n = same = 0
    maxd = 0.0
    for name, w in FILES:
        raw = np.fromfile(_path(name), dtype=np.uint8)
        b = ((raw[:, None] >> np.arange(w - 1, -1, -1)) & 1).astype(np.uint8).ravel()
        b.tofile(os.path.join(tmp, "bits.bin"))
        out = subprocess.run(["java", "-cp", tmp, "BsiT12", os.path.join(tmp, "bits.bin")],
                             capture_output=True, text=True, check=True).stdout
        ones = [int(x) for x in re.findall(r"Anzahl Einsen: (\d+)", out)]
        tg = [float(x) for x in re.findall(r"Testgroesse = ([-0-9.Ee]+)", out)]
        blk = re.findall(r"BLOCK (\w+) (\w+)", out)
        for k, (v1, v2) in enumerate(blk):
            x = b[k * 20000:(k + 1) * 20000].astype(np.int8)
            ok1, c1 = T.t1_monobit(x)
            ok2, c2 = T.t2_poker(x)
            same += (c1 == ones[k] and ok1 == (v1 == "true") and ok2 == (v2 == "true"))
            maxd = max(maxd, abs(c2 - tg[k]))
        n += len(blk)
        print("  %-24s %4d blocks" % (name, len(blk)))
    ok = same == n and maxd < 1e-10
    print("%d blocks, T1 counts and verdicts identical in %d, largest T2 difference %.2g"
          % (n, same, maxd))
    print("---- %s" % ("agrees with the BSI Java code" if ok else "DIFFERS FROM THE BSI JAVA CODE"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
